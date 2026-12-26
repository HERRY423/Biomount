"""Evidence continuity must never depend on a sentence's line number or current R number."""

import json
from hashlib import sha256
from pathlib import Path

import pytest

from biomount import report_review
from biomount.brief_cli import main


def write(path, text):
    path.write_text(text, encoding="utf-8")
    return path


def active(root, paper):
    source = write(root / "results.csv", "gene,padj,log2FC,species\nA,0.03,1,human\nB,0.07,2,human\n")
    report = write(root / "paper.md", paper)
    _, pin = report_review.create(report, [source], out=root / "draft")
    result, confirmed = report_review.update(root / "draft", out=root / "active", expect=pin, confirm_all=True)
    return result, confirmed


def revise(root, pin, paper, **kwargs):
    return report_review.update(
        root / "active", out=root / "changed", expect=pin, revise=write(root / "new.md", paper), **kwargs
    )


def test_reorder_insert_delete_and_refresh_preserve_only_exact_approvals(tmp_path):
    old, pin = active(tmp_path, "gene:A padj < .05.\ngene:B log2FC > 1.\ngene:A log2FC < 5.")
    fresh = write(tmp_path / "fresh.csv", "gene,padj,log2FC,species\nA,0.08,1,human\nB,0.07,2,human\n")
    view, new_pin = revise(
        tmp_path, pin, "An introduction.\ngene:A padj < .05.\n\ngene:B log2FC > 1.", replacements={"s1": fresh}
    )
    assert view["parent_sha256"] == pin
    new, same, moved = view["checks"]
    assert new["status"] == "unlinked"
    assert same["status"] == moved["status"] == "accepted"
    assert same["event"] == "now_false" and moved["event"] == "unchanged"
    assert same["decision_pin"] == old["checks"][0]["decision_pin"]
    assert same["link_sha256"] != old["checks"][0]["link_sha256"]
    revision = view["revision"]
    assert [m["status"] for m in revision["matches"]] == ["added", "moved", "moved"]
    assert [m.get("previous_id") for m in revision["matches"]] == [None, "R0001", "R0002"]
    assert [m["id"] for m in revision["removed"]] == ["R0003"]
    assert "log2FC < 5" not in json.dumps(revision)
    assert view == report_review.verify(tmp_path / "changed", expect=new_pin, parent=tmp_path / "active")
    assert report_review.verify(tmp_path / "active", expect=pin) == old
    with pytest.raises(ValueError, match="pin"):
        report_review.verify(tmp_path / "changed", expect=new_pin, parent=tmp_path / "draft")


def test_edits_keep_hints_require_explicit_review_and_do_not_leak_approvals(tmp_path):
    _, pin = active(tmp_path, "gene:A upregulated (log2FC > 0).\ngene:B padj < .05.")
    view, next_pin = revise(tmp_path, pin, "gene:A downregulated (log2FC > 0).\ngene:B padj > .05.")
    assert view["summary"]["accepted"] == 0
    assert view["statements"][0]["state"] == "falsified"
    assert all(r["requires_review"] for r in view["checks"])
    assert [(m["status"], m["previous_id"], m["previous_source"]) for m in view["revision"]["matches"]] == [
        ("edited", "R0001", "s1"),
        ("edited", "R0002", "s1"),
    ]
    with pytest.raises(ValueError, match="no eligible proposals"):
        report_review.update(tmp_path / "changed", out=tmp_path / "bulk", expect=next_pin, confirm_all=True)
    with pytest.raises(ValueError, match="exact review pin"):
        report_review.update(
            tmp_path / "changed", out=tmp_path / "stale", decisions={"review_sha256": pin, "decisions": []}
        )
    view, last = report_review.update(
        tmp_path / "changed",
        out=tmp_path / "individual",
        decisions={
            "review_sha256": next_pin,
            "decisions": [{"id": "R0002", "choice": "accept", "reason": "checked wording"}],
        },
    )
    assert [r["requires_review"] for r in view["checks"]] == [True, False]
    assert [r["status"] for r in view["checks"]] == ["proposed", "accepted"]
    view, _ = report_review.update(
        tmp_path / "individual",
        expect=last,
        out=tmp_path / "again",
        revise=write(tmp_path / "again.md", "\n" + (tmp_path / "new.md").read_text()),
    )
    assert [r["requires_review"] for r in view["checks"]] == [True, False]


@pytest.mark.parametrize(
    "before,after,status",
    [
        ("{a}\n{a}", "{a}", "ambiguous"),
        ("{a}", "{a}\n{a}", "ambiguous"),
        ("# Adults\n{a}", "# Children\n{a}", "context_changed"),
        ("# Primary\n## Study\n{a}", "# Replication\n## Study\n{a}", "context_changed"),
        ("Gene | padj\n---|---\nA | < .05", "Gene | FDR\n---|---\nA | < .05", "context_changed"),
    ],
)
def test_duplicate_and_context_changes_are_never_rebound_by_ordinal(tmp_path, before, after, status):
    _, pin = active(tmp_path, before.format(a="gene:A padj < .05."))
    view, _ = revise(tmp_path, pin, after.format(a="gene:A padj < .05."))
    assert all(r["requires_review"] and r["status"] != "accepted" for r in view["checks"])
    assert {m["status"] for m in view["revision"]["matches"]} == {status}


def test_approved_custom_rule_and_followup_move_together(tmp_path):
    source = write(tmp_path / "x.csv", "gene,padj\nA,0.08\nB,0.2\n")
    report = write(tmp_path / "p.md", "gene:A padj < .05.\ngene:B padj < .05.")
    view, pin = report_review.create(report, [source], out=tmp_path / "draft")
    rule = dict(view["checks"][0]["rule"], value=0.07)
    decisions = {
        "review_sha256": pin,
        "decisions": [{"id": "R0001", "rule": rule, "choice": "accept", "reason": "protocol"}],
    }
    _, pin = report_review.update(tmp_path / "draft", out=tmp_path / "active", decisions=decisions)
    view, _ = revise(
        tmp_path,
        pin,
        "gene:B padj < .05.\n\ngene:A padj < .05.",
        decisions={"review_sha256": pin, "decisions": [{"id": "R0001", "choice": "acknowledge", "reason": "read"}]},
    )
    assert view["checks"][0]["status"] == "proposed" and view["checks"][0]["followup"] is None
    row = view["checks"][1]
    assert row["status"] == "accepted" and row["rule"] == rule and row["reason"] == "protocol"
    assert row["followup"]["reason"] == "read"
    assert "rule_differs_from_text" in view["statements"][1]["issues"]
    assert not view["statements"][1]["admissible"]


def test_cli_revise_requires_trusted_parent_and_verify_can_recheck_it(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    _, pin = active(tmp_path, "gene:A padj < .05.")
    write(Path("new.md"), "gene:B padj < .05.")
    args = ["review", "--update", "active", "--revise", "new.md", "--out", "next"]
    assert main(args) == 2
    assert main(args + ["--expect", "0" * 64]) == 2
    assert not Path("next").exists()
    assert main(args + ["--expect", pin]) == 0
    check = sha256(Path("next/review.lock").read_bytes()).hexdigest()
    assert main(["review", "--verify", "next", "--expect", check, "--parent", "active"]) == 0
    assert "Traceback" not in capsys.readouterr().err


def test_mixed_revision_summary_is_canonical_before_and_after_serialization(tmp_path):
    _, pin = active(tmp_path, "gene:A padj < .05.\ngene:B log2FC > 1.")
    view, current = revise(tmp_path, pin, "gene:B log2FC > 1.\ngene:A padj < .01.\nA newly added sentence.")
    assert view["revision"]["summary"] == {"moved": 1, "edited": 1, "added": 1, "removed": 0}
    assert report_review.verify(tmp_path / "changed", expect=current, parent=tmp_path / "active") == view
    assert report_review.verify(tmp_path / "changed", expect=current) == view


def test_replay_v1_golden_and_upgrade_without_approving_a_new_interpretation(tmp_path):
    """The reference pin comes from the previous 0.5.0 wheel with the first review format."""
    import biomount as bm
    from biomount import review_bundle

    paper = tmp_path / "paper.md"
    paper.write_bytes(
        "患者组相对对照组的 TP53 显著下调（log2FC 大于 1，padj 小于 0.05）。\nTP53 padj = 0.0314.\n".encode()
    )
    data = tmp_path / "measure.csv"
    data.write_bytes(b"gene,padj,log2FoldChange,contrast\nTP53,0.03141,1.5,cases vs controls\n")
    plan, raw, files = review_bundle.inputs(paper, [data], [], None)
    plan["format"] = "report-review/1"
    draft, pin = review_bundle.write(tmp_path / "legacy", plan, raw, files)
    assert pin == "20dd56eade4f76a58bddf83bc512f887cac3be99c4a53a6d5672c3f292ecc71f"
    assert report_review.verify(tmp_path / "legacy", expect=pin) == draft
    with pytest.raises(ValueError, match="upgrade"):
        bm.open_review(tmp_path / "legacy", expect=pin)
    assert main(["review", "--verify", str(tmp_path / "legacy"), "--expect", pin, "--fail-on", "semantic"]) == 1
    migrated, new_pin = report_review.update(
        tmp_path / "legacy", expect=pin, confirm_all=True, out=tmp_path / "upgraded"
    )
    assert [s["state"] for s in migrated["statements"]] == ["falsified", "undetermined"]
    assert [r["status"] for r in migrated["checks"]] == ["accepted", "accepted", "unlinked"]
    assert "unspecified_contrast" in migrated["statements"][-1]["issues"]
    assert migrated["checks"][-1]["requires_review"] and not migrated["checks"][-1]["confirmable"]
    assert report_review.verify(tmp_path / "upgraded", expect=new_pin, parent=tmp_path / "legacy") == migrated


@pytest.mark.parametrize(
    "scope",
    [
        "{label}\n======\n\n",
        "{label}:\n",
        "---\npopulation: {label}\n---\n",
        "# Study\n## {label}\n",
    ],
)
def test_reuse_requires_same_section_and_local_scope_lead(tmp_path, scope):
    body = "gene:A padj < .05."
    _, pin = active(tmp_path, scope.format(label="Adults") + body)
    result, new = revise(tmp_path, pin, scope.format(label="Children") + body)
    row = result["checks"][-1]
    assert row["status"] == "proposed" and row["requires_review"] and row["revision_status"] == "context_changed"
    assert report_review.verify(tmp_path / "changed", expect=new, parent=tmp_path / "active") == result


def test_fenced_headings_and_out_of_scope_code_do_not_change_section(tmp_path):
    body = "\n```text\n# Internal marker\n```\n\ngene:A padj < .05."
    _, pin = active(tmp_path, "# Adults" + body)
    result, _ = revise(tmp_path, pin, "# Adults" + body.replace("Internal marker", "Other"))
    assert result["checks"][0]["status"] == "accepted"


def test_legacy_rounding_still_needs_review_when_no_comparison_is_declared(tmp_path):
    from biomount import review_bundle

    paper = tmp_path / "paper.md"
    paper.write_bytes(b"TP53 padj = 0.0314.\n")
    table = tmp_path / "measure.csv"
    table.write_bytes(b"gene,padj,log2FoldChange\nTP53,0.03141,1.5\n")
    plan, raw, files = review_bundle.inputs(paper, [table], [], None)
    plan["format"] = "report-review/1"
    _, pin = review_bundle.write(tmp_path / "legacy", plan, raw, files)
    result, current = report_review.update(tmp_path / "legacy", expect=pin, out=tmp_path / "current")
    check = result["checks"][0]
    assert check["requires_review"] and check["status"] == "proposed" and check["rule"]["op"] == "between"
    assert result["statements"][0]["state"] == "supported" and not result["statements"][0]["admissible"]
    assert report_review.verify(tmp_path / "current", expect=current, parent=tmp_path / "legacy") == result
