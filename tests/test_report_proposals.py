"""Proof-carrying suggestions must be replayable, selective and separate from author approval."""

import json
from hashlib import sha256
from pathlib import Path

import pytest

from biomount import open_review
from biomount import report_review as rr
from biomount.brief_cli import main

DATA = "gene,condition,log2FC,FDR,padj\ng1,A,1.6,.05,.03141\ng1,B,-1.2,.002,.2001\ng2,A,0,.06,NA\n"
FIRST = "gene:g1 [condition=A] was downregulated (FDR < 0.05)."
FIXED = "gene:g1 [condition=A] was upregulated (FDR >= 0.05)."
NEXT = "gene:g1 [condition=B] 上调，FDR 大于等于 0.05。"
UPDATED = "gene:g1 [condition=B] 下调，FDR 小于 0.05。"
LAST = "gene:g1 [condition=A] padj = 0.0314."


def create(tmp_path, text, data=DATA):
    report = tmp_path / "draft.qmd"
    report.write_bytes(text if isinstance(text, bytes) else text.encode())
    source = tmp_path / "evidence.csv"
    source.write_bytes(data.encode())
    return rr.create(report, [source], out=tmp_path / "first")


def test_selective_recheck_preserves_all_other_bytes_and_loses_only_edited_approvals(tmp_path):
    before = b"\xef\xbb\xbf" + ("# Study\r\n\r\n  " + FIRST + "  " + NEXT + "  \r\n" + LAST + "\r\n").encode()
    _, pin = create(tmp_path, before)
    active, pin = rr.update(tmp_path / "first", expect=pin, confirm_all=True, out=tmp_path / "active")
    assert active["summary"]["proposals"] == 2
    first, second, other = active["statements"]
    assert [c["proposal"]["replacement"] for c in (first, second)] == [FIXED, UPDATED]
    assert other["proposal"] is None and other["admissible"]
    assert [e["before"] for e in first["proposal"]["edits"]] == ["downregulated", "<"]
    for claim, text in ((first, FIRST), (second, NEXT)):
        for edit in claim["proposal"]["edits"]:
            assert text[edit["start"] : edit["end"]] == edit["before"]
            assert edit["check_id"] in claim["check_ids"]
    child, new = rr.update(tmp_path / "active", expect=pin, apply=["S0001"], out=tmp_path / "selected")
    assert (tmp_path / "first/report.md").read_bytes() == before == (tmp_path / "active/report.md").read_bytes()
    assert (tmp_path / "selected/report.md").read_bytes() == before.replace(FIRST.encode(), FIXED.encode())
    assert child["report"]["name"] == "draft.qmd" and child["parent_sha256"] == pin
    assert child["summary"]["recheck"] == {"resolved": 1, "remaining": 1, "unchanged": 1}
    assert child["summary"]["revision"]["pending"] == 2
    assert [c["admissible"] for c in child["statements"]] == [False, False, True]
    assert [r["status"] for r in child["checks"]] == ["proposed", "proposed", "accepted", "accepted", "accepted"]
    assert child["revision"]["applied"][0]["proposal_sha256"] == first["proposal"]["proposal_sha256"]
    assert child["statements"][0]["recheck"]["previous"]["span_sha256"] == first["span_sha256"]
    assert child["statements"][0]["span_sha256"] == sha256(FIXED.encode()).hexdigest()
    assert rr.verify(tmp_path / "selected", expect=new, parent=tmp_path / "active") == child
    with pytest.raises(ValueError, match="eligible"):
        rr.update(tmp_path / "selected", expect=new, confirm_all=True, out=tmp_path / "bulk")
    decisions = {
        "review_sha256": new,
        "decisions": [{"id": k, "choice": "accept", "reason": "Read the replacement"} for k in first["check_ids"]],
    }
    verified, approved = rr.update(tmp_path / "selected", decisions=decisions, out=tmp_path / "approved")
    assert verified["statements"][0]["admissible"]
    assert rr.verify(tmp_path / "approved", expect=approved, parent=tmp_path / "active") == verified
    agent = open_review(tmp_path / "approved", expect=approved)
    with pytest.raises(ValueError, match="pin"):
        agent.accept_evidence("S0001", approved, first["span_sha256"])
    assert agent.accept_evidence("S0001", approved, verified["statements"][0]["span_sha256"])["accepted"]


def test_checking_again_after_new_data_does_not_assume_the_replacement_still_holds(tmp_path):
    _, pin = create(tmp_path, FIRST)
    corrected, pin = rr.update(tmp_path / "first", expect=pin, apply=["S0001"], out=tmp_path / "changed")
    fresh = tmp_path / "fresh.csv"
    fresh.write_text(DATA.replace("1.6,.05", "-1.6,.01"))
    latest, now = rr.update(tmp_path / "changed", [fresh], expect=pin, out=tmp_path / "fresh")
    assert corrected["statements"][0]["state"] == "supported"
    result = latest["statements"][0]
    assert result["state"] == "falsified" and result["event"] == "now_false" and not result["admissible"]
    assert result["recheck"]["outcome"] == "remaining" and result["proposal"]["replacement"] == FIRST
    assert rr.verify(tmp_path / "fresh", expect=now, parent=tmp_path / "first") == latest


def test_normal_manuscript_revision_counts_regressions_and_does_not_cross_conditions(tmp_path):
    _, pin = create(tmp_path, FIXED + "\n" + NEXT)
    new = tmp_path / "new.md"
    new.write_text(UPDATED + "\n" + FIRST)
    v, revised = rr.update(tmp_path / "first", expect=pin, revise=new, out=tmp_path / "revised")
    assert v["summary"]["recheck"] == {"resolved": 1, "introduced": 1}
    assert [s["recheck"]["previous"]["id"] for s in v["statements"]] == ["S0002", "S0001"]
    assert all(r["requires_review"] and r["revision_status"] == "edited" for r in v["checks"])
    assert rr.verify(tmp_path / "revised", expect=revised, parent=tmp_path / "first") == v


@pytest.mark.parametrize("revision", ["# New cohort\n" + FIXED, "# First cohort\ngene:g1 [condition=A] ↑."])
def test_moving_an_edit_across_sections_or_dropping_a_check_does_not_resolve_the_error(tmp_path, revision):
    _, pin = create(tmp_path, "# First cohort\n" + FIRST)
    new = tmp_path / "revision.md"
    new.write_text(revision, encoding="utf-8")
    view, revised = rr.update(tmp_path / "first", expect=pin, revise=new, out=tmp_path / "revised")
    assert view["statements"][0]["verification"] == "supported"
    assert view["summary"]["recheck"] == {"unmatched": 1}
    assert view["revision"]["removed"]
    assert rr.verify(tmp_path / "revised", expect=revised, parent=tmp_path / "first") == view


def test_a_true_disjunction_with_a_conflicted_operand_cannot_be_counted_as_a_repair(tmp_path):
    prev = "AlleleID 44 is P/LP OR stars >= 2."
    data = "AlleleID,ClinicalSignificance,stars\n44,Benign,1\n"
    original, pin = create(tmp_path, prev, data)
    assert original["statements"][0]["verification"] == "falsified"
    source = tmp_path / "new.csv"
    source.write_text(data.replace("Benign", "Conflicting classifications of pathogenicity"))
    new = tmp_path / "revision.md"
    new.write_text(prev.replace(">= 2", ">= 1"))
    view, revised = rr.update(tmp_path / "first", [source], expect=pin, revise=new, out=tmp_path / "revised")
    claim = view["statements"][0]
    assert claim["state"] == "supported" and claim["verification"] == "conflicted"
    assert view["summary"]["recheck"] == {"unresolved": 1}
    assert rr.verify(tmp_path / "revised", expect=revised, parent=tmp_path / "first") == view


def test_exact_integer_edits_do_not_silently_gain_a_rounding_tolerance(tmp_path):
    text = "gene:g1 [condition=A] log2FC = 2.\ngene:g1 [condition=A] padj = 3%."
    v, pin = create(tmp_path, text)
    assert [c["proposal"]["replacement"] for c in v["statements"]] == [
        "gene:g1 [condition=A] log2FC == 1.6.",
        "gene:g1 [condition=A] padj == 3.141%.",
    ]
    child, now = rr.update(tmp_path / "first", expect=pin, apply=["S0001", "S0002"], out=tmp_path / "next")
    assert all(r["rule"]["op"] == "==" for r in child["checks"])
    fresh = tmp_path / "fresh.csv"
    fresh.write_text(DATA.replace("1.6,.05,.03141", "1.61,.05,.031411"))
    refreshed, _ = rr.update(tmp_path / "next", [fresh], expect=now, out=tmp_path / "updated")
    assert [s["state"] for s in refreshed["statements"]] == ["falsified", "falsified"]


def test_precision_direction_tables_and_threshold_complements(tmp_path):
    text = (
        "gene:g1 [condition=A] padj = 0.0315.\n"
        "gene:g1 [condition=A] padj == 3.15%.\n"
        "gene:g1 [condition=B] FDR ≥ .05.\n"
        "gene:g1 [condition=A] **↓**.\n"
        "gene:g1 [condition=A] was downregulated (log2FC > -2).\n"
        "| Gene | Condition | Direction | FDR |\n| --- | --- | --- | --- |\n"
        "| g1 | A | Down | <.05 |\n| g1 | B | Up | 0.005 |\n"
    )
    view, pin = create(tmp_path, text)
    items = view["statements"]
    assert [s["proposal"]["replacement"] for s in items] == [
        "gene:g1 [condition=A] padj = 0.0314.",
        "gene:g1 [condition=A] padj == 3.141%.",
        "gene:g1 [condition=B] FDR < .05.",
        "gene:g1 [condition=A] **↑**.",
        "gene:g1 [condition=A] was upregulated (log2FC > -2).",
        "| g1 | A | Up | >=.05 |",
        "| g1 | B | Down | 0.002 |",
    ]
    updated, now = rr.update(
        tmp_path / "first", expect=pin, apply=[s["id"] for s in reversed(items)], out=tmp_path / "after"
    )
    assert updated["summary"]["verification"] == {"supported": len(items)}
    assert updated["summary"]["recheck"] == {"resolved": len(items)}
    assert rr.verify(tmp_path / "after", expect=now, parent=tmp_path / "first") == updated
    assert not any(r["admissible"] for r in updated["statements"])


def test_no_suggestions_for_scope_gaps_partial_unsupported_or_ambiguous_edits(tmp_path):
    lines = [
        "gene:g1 [condition=C] was downregulated.",
        "gene:g1 [condition=B] was upregulated therefore cures a disease.",
        "gene:g2 [condition=A] was upregulated.",
        "gene:g2 [condition=A] padj < .05.",
        "gene:g1 [condition=A] was significantly upregulated (FDR < .05).",
        "gene:g1 [condition=A] was not upregulated.",
        "gene:g1 [condition=A] log2FC = 1.0 ± .1.",
        "gene:g1 [condition=A] log2FC < 0 AND log2FC > 0.",
        "gene:g1 was upregulated.",
        "gene:g1 [condition=A] had padj = .02, suggesting better survival.",
        "gene:g1 [condition=A] had padj = 0.0.",
        "gene:g1 [condition=A] log2FC < 0 or FDR < .05.",
    ]
    v, pin = create(tmp_path, "\n".join(lines))
    assert len(v["statements"]) == len(lines)
    assert not any(s["proposal"] for s in v["statements"])
    assert any(s["state"] == "falsified" for s in v["statements"])
    for selection in (["S0001"], ["S0003"]):
        with pytest.raises(ValueError, match="proposal"):
            rr.update(tmp_path / "first", expect=pin, apply=selection, out=tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_no_implicit_clinical_edits_or_boolean_rewrites(tmp_path):
    v, _ = create(
        tmp_path,
        "AlleleID 44 is Pathogenic.\nAlleleID 44 stars > 2.",
        "AlleleID,ClinicalSignificance,stars\n44,Benign,1\n",
    )
    assert v["summary"]["verification"] == {"falsified": 2} and v["summary"]["proposals"] == 0
    more = tmp_path / "more"
    more.mkdir()
    v, _ = create(more, "gene:X NOT (log2FC > 0).\ngene:X log2FC < 0 OR padj > .05.", "gene,log2FC,padj\nX,1,.01\n")
    assert v["summary"]["verification"] == {"falsified": 2} and v["summary"]["proposals"] == 0


def test_revise_and_apply_are_disjoint_and_inputs_remain_pinned(tmp_path):
    _, pin = create(tmp_path, FIRST)
    source = tmp_path / "evidence.csv"
    for opts in [
        {"apply": []},
        {"apply": "S0001"},
        {"apply": ["S0001", "S0001"]},
        {"apply": ["D0001"]},
        {"apply": ["R0001"]},
        {"expect": None},
        {"expect": "0" * 64},
        {"revise": tmp_path / "draft.qmd"},
        {"confirm_all": True},
        {"replacements": {"s1": source}},
        {"decisions": {"review_sha256": pin, "decisions": []}},
    ]:
        args = dict({"apply": ["S0001"], "expect": pin}, **opts)
        with pytest.raises(ValueError):
            rr.update(tmp_path / "first", out=tmp_path / "bad", **args)
        assert not (tmp_path / "bad").exists()
    (tmp_path / "first/review.json").write_text("{}")
    with pytest.raises(ValueError, match="replay"):
        rr.update(tmp_path / "first", expect=pin, apply=["S0001"], out=tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_cli_html_and_draft_previews_have_consistent_selections(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    v, pin = create(tmp_path, FIRST + "\n" + NEXT + "\n<script>secret()</script>")
    page = Path("first/review.html").read_text(encoding="utf8")
    assert page.count('data-proposal="S') == 2 and "<script>secret()" not in page
    assert 'id="apply-command"' in page and 'data-filter="edits"' in page
    api = open_review("first", expect=pin, share_excerpts=True, allow_drafts=True)
    assert api.verify_claim("S0001")["statement"]["proposal"] == v["statements"][0]["proposal"]
    draft = api.verify_claim(text=FIRST)
    assert draft["statement"]["proposal"]["replacement"] == FIXED
    assert draft["statement"]["proposal"]["claim_id"] == "D0001"
    assert (
        main(
            [
                "review",
                "--update",
                "first",
                "--expect",
                pin,
                "--apply",
                "S0001",
                "--apply",
                "S0002",
                "--out",
                "next",
                "--json",
            ]
        )
        == 0
    )
    result = json.loads(capsys.readouterr().out)
    assert result["summary"]["recheck"]["resolved"] == 2
    assert Path("next/report.md").read_text(encoding="utf-8") == FIXED + "\n" + UPDATED + "\n<script>secret()</script>"
    assert (
        main(
            [
                "review",
                "--verify",
                "next",
                "--parent",
                "first",
                "--expect",
                result["review_sha256"],
                "--fail-on",
                "revision",
            ]
        )
        == 1
    )
