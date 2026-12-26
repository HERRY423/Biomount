"""Replay and conservative-language regressions for private existing-report reviews."""

import json
import os

import pytest

from biomount import report_review
from biomount.brief_cli import main


def write(path, value):
    path.write_bytes(value.encode())
    return path


@pytest.fixture
def potential(tmp_path):
    note = write(tmp_path / "note.md", "AlleleID 44 is Pathogenic. gene:B padj < 5%.")
    data = write(tmp_path / "a.tsv", "AlleleID\tClinicalSignificance\n44\tPathogenic\n")
    draft = tmp_path / "draft"
    _, pin = report_review.create(note, [data], out=draft)
    return draft, pin


@pytest.mark.parametrize(
    "path",
    [
        "review.lock",
        "review.json",
        "review.html",
        "decisions.json",
        "report.md",
        "inputs",
        "bindings.json",
        ".biomount/objects",
        ".biomount/session.ledger",
        "biomount.lock",
    ],
)
def test_modified_inputs_decisions_outputs_or_session_refuse_replay_and_update(potential, tmp_path, path):
    draft, pin = potential
    folder = tmp_path / "active"
    _, pin = report_review.update(draft, out=folder, expect=pin, confirm_all=True)
    target = folder / path
    if target.is_dir():
        target = next(target.iterdir())
    target.write_bytes(target.read_bytes() + b" ")
    with pytest.raises(ValueError):
        report_review.verify(folder, expect=pin)
    with pytest.raises(ValueError):
        report_review.update(
            folder, out=tmp_path / "bad", expect=pin, decisions={"review_sha256": pin, "decisions": []}
        )
    assert not (tmp_path / "bad").exists()


def test_invalid_or_stale_author_decisions_and_paths(potential, tmp_path):
    draft, pin = potential
    template = json.loads((draft / "decisions.json").read_text())
    suggested, missing = template["decisions"]
    decision = {**suggested, "choice": "accept"}
    invalid = [
        {**template, "review_sha256": "f" * 64},
        {**template, "unexpected": True},
        {"review_sha256": pin, "decisions": [decision, decision]},
        {"review_sha256": pin, "decisions": [{**decision, "id": "R9000"}]},
        {"review_sha256": pin, "decisions": [{**missing, "choice": "accept"}]},
        {"review_sha256": pin, "decisions": [{**suggested, "choice": "acknowledge", "reason": "checked"}]},
        {"review_sha256": pin, "decisions": [{**decision, "choice": "reject"}]},
        {"review_sha256": pin, "decisions": [{**decision, "rule": {**decision["rule"], "op": "!="}}]},
    ]
    for change in [
        {"source": "../../file"},
        {"key": "unknown"},
        {"row": "45"},
        {"column": "padj"},
        {"op": "labels", "value": [["A"], ["A"], []]},
        {"op": "eval", "value": "x"},
        {"op": "between", "value": [1, 0]},
    ]:
        invalid.append(
            {
                "review_sha256": pin,
                "decisions": [{**decision, "rule": {**decision["rule"], **change}, "reason": "attempted edit"}],
            }
        )
    for value in invalid:
        with pytest.raises(ValueError):
            report_review.update(draft, out=tmp_path / "edited", decisions=value)
        assert not (tmp_path / "edited").exists()
    changes = write(tmp_path / "choices.json", '{"decisions": [], "decisions": []}')
    assert main(["review", "--update", str(draft), "--decisions", str(changes)]) == 2
    assert not (tmp_path / "draft-next").exists()
    assert report_review.verify(draft, expect=pin)["summary"]["proposed"] == 1


@pytest.mark.skipif(os.name == "nt", reason="symlink permissions vary on Windows")
def test_links_are_not_followed(potential, tmp_path):
    draft, pin = potential
    dest = tmp_path / "link"
    dest.symlink_to(draft, target_is_directory=True)
    with pytest.raises(ValueError):
        report_review.verify(dest, expect=pin)
    with pytest.raises(ValueError):
        report_review.create(tmp_path / "note.md", out=dest / "bad")
    source = tmp_path / "redirect.tsv"
    source.symlink_to(tmp_path / "a.tsv")
    with pytest.raises(ValueError):
        report_review.create(tmp_path / "note.md", [source], out=tmp_path / "bad")
    inputs = draft / "inputs"
    inputs.rename(tmp_path / "objects")
    inputs.symlink_to(tmp_path / "objects", target_is_directory=True)
    with pytest.raises(ValueError):
        report_review.verify(draft, expect=pin)
    assert not (draft / "bad").exists()


def test_report_text_is_data_and_rendering_is_deterministic(tmp_path):
    payload = '</script><script>fetch("https://example.invalid")</script>'
    title = "report & 'note'.md"
    note = write(tmp_path / title, "gene:A padj < 0.05. " + payload + "\n@@rows@@ & @@data@@\n")
    table = write(tmp_path / "data.tsv", "gene_id\tpadj\nA\t0.03\n")
    _, pin = report_review.create(note, [table], out=tmp_path / "a")
    _, pin2 = report_review.create(note, [table], out=tmp_path / "b")
    assert pin == pin2
    for f in ("review.html", "review.json", "decisions.json", "review.lock"):
        assert (tmp_path / "a" / f).read_bytes() == (tmp_path / "b" / f).read_bytes()
    html = (tmp_path / "a/review.html").read_text(encoding="utf-8")
    assert payload not in html and "&lt;/script&gt;" in html
    assert "@@rows@@ &amp; @@data@@" in html and "connect-src 'none'" in html
    assert html.count("<script>") == 1 and html.count("</script>") == 2
    assert str(tmp_path) not in html and str(tmp_path) not in (tmp_path / "a/review.json").read_text(encoding="utf-8")


def test_closed_sets_and_open_groups_and_markdown_scope(tmp_path):
    lead = "# Heading\n<!-- gene:Foo padj < .05 -->\n```python\ngene:Foo padj < .05\n```\n"
    note = write(
        tmp_path / "note.md",
        lead + "AlleleID 44 is P/LP. AlleleID 44: ClinicalSignificance in {Pathogenic, Likely pathogenic}.\n"
        "AlleleID 44 is VUS. AlleleID 44: ClinicalSignificance != Pathogenic.\n"
        "VCV000000101 has a 2-star rating. VCV000000101 has fewer than three stars.\n"
        "VCV000000101 的复核星级至少为 2。VCV000000101 低于两星。\n"
        "基因 BRCA1 的 padj 小于 5 % 且 log2FC 大于 -1.2e-2。\n"
        "[VCV000000101](https://example.invalid/VCV000000102) is Uncertain significance.\n",
    )
    table = write(
        tmp_path / "variants.tsv",
        "AlleleID\tVariationID\tClinicalSignificance\tstars\n44\t101\tUncertain significance\t2\n",
    )
    results = write(tmp_path / "results.tsv", "gene_id\tpadj\tlog2FoldChange\nBRCA1\t0.04\t1.5\n")
    draft, _ = report_review.create(note, [results, table], out=tmp_path / "draft")
    rows = draft["checks"]
    assert rows[0]["span"]["line"] == 6
    assert [r["rule"]["op"] for r in rows] == ["labels", "in", "==", "!=", "==", "<", ">=", "<", "<", ">", "=="]
    assert [r["current"]["state"] for r in rows] == [
        "undetermined",
        "falsified",
        "supported",
        "supported",
        "supported",
        "supported",
        "supported",
        "falsified",
        "supported",
        "supported",
        "supported",
    ]
    for row in rows:
        span = row["span"]
        start = span["column"] - 1
        assert (
            note.read_text(encoding="utf-8").splitlines()[span["line"] - 1][start : start + len(span["text"])]
            == span["text"]
        )


def test_negation_ambiguity_invalid_thresholds_and_no_partial_id(tmp_path):
    phrases = [
        "VCV000000101 is not Pathogenic.",
        "If AlleleID 44 is Pathogenic, recheck.",
        "AlleleID 44 or AlleleID 45 is Pathogenic.",
        "AlleleID 44 and AlleleID 45 are Pathogenic.",
        "VCV000000101.3 is Pathogenic.",
        "VCV0000001010 is Pathogenic.",
        "AlleleID 440 is Pathogenic.",
        "AlleleID 44 is Pathogenic?",
        "VCV000000101 不是致病。",
        "gene:A padj < 1.1.",
        "gene:A padj < 4e-999.",
        "gene:A padj < 1/2.",
        "gene:A padj < 1%abc.",
        "gene:A padj < 1,200.",
        "gene:A padj < .05 or padj > .9.",
        "AlleleID 44: ClinicalSignificance == P/LP.",
        "AlleleID 44: ClinicalSignificance in {Pathogenic, Bogus}.",
        "gene:A padj < 1e-3x.",
    ]
    note = write(tmp_path / "note.md", "\n".join(phrases))
    table = write(
        tmp_path / "data.tsv",
        "AlleleID\tVariationID\tClinicalSignificance\tgene_id\tpadj\n44\t101\tPathogenic\tA\t0.02\n",
    )
    view, _ = report_review.create(note, [table], out=tmp_path / "draft")
    assert len(view["checks"]) == len(phrases)
    assert all(row["status"] == "unlinked" and row["issue"] for row in view["checks"])
    assert view["summary"]["linked"] == 0


def test_advisories_are_separate_from_predicate_states(tmp_path):
    note = write(tmp_path / "note.md", "Reference https://doi.org/10.1002/jcp.22146\n")
    result, pin = report_review.create(note, out=tmp_path / "draft")
    assert result["advisories"]["counts"] == {"retraction": 1}
    assert result["advisories"]["findings"][0]["line"] == 1
    assert result["summary"]["unlinked"] == 1
    assert result["summary"]["preview"]["changed"] == result["summary"]["monitored"]["changed"] == 0
    assert result == report_review.verify(tmp_path / "draft", expect=pin)


@pytest.mark.parametrize(
    "data",
    [
        "",
        "id\tid\nA\t2\n",
        "id\t#AlleleID\tAlleleID\nA\t1\t2\n",
        "id\tstars\nA\n",
        "id\tstars\nA\t2\textra\n",
        'id\tstars\n"oops\t2\n',
    ],
)
def test_malformed_records_leave_no_half_written_review(tmp_path, data):
    note = write(tmp_path / "note.md", "id:A stars < 2.")
    path = write(tmp_path / "data.tsv", data)
    with pytest.raises(ValueError):
        report_review.create(note, [path], out=tmp_path / "failed")
    assert not (tmp_path / "failed").exists()


def test_many_candidate_slots_keep_numeric_order_during_replay(tmp_path):
    paper = write(tmp_path / "paper.qmd", "gene:X padj < .05.")
    path = write(tmp_path / "repeated.tsv", "gene_id\tpadj\nX\t0.02\n")
    result, pin = report_review.create(paper, [path] * 16, out=tmp_path / "full")
    assert result["checks"][0]["issue"] == "ambiguous_source"
    assert result["checks"][0]["candidates"] == [f"s{i}" for i in range(1, 17)]
    assert result == report_review.verify(tmp_path / "full", expect=pin)
    assert len(list((tmp_path / "full/inputs").iterdir())) == 1
    with pytest.raises(ValueError, match="16"):
        report_review.create(paper, [path] * 17, out=tmp_path / "too-many")


def test_explicit_attributions_and_qualified_sentences(tmp_path):
    phrases = [
        "ClinVar classifies VCV000000101 as Pathogenic.",
        "The archive listed AlleleID 44 as Pathogenic.",
        "基因：X 的 padj 小于 5%。",
        "VCV000000101分类为致病。",
        "No evidence that VCV000000101 is Pathogenic.",
        "gene:X didn't meet padj < 0.05.",
        "We cannot conclude VCV000000101 is Pathogenic.",
        "~~gene:X padj < 5%~~",
        "假设 VCV000000101 为致病。",
        "基因：X 不满足 padj 小于 5%。",
    ]
    note = write(tmp_path / "study.txt", "\n".join(phrases))
    source = write(
        tmp_path / "sheet.tsv",
        "AlleleID\tVariationID\tGene\tpadj\tClinicalSignificance\n44\t101\tX\t0.03\tPathogenic\n",
    )
    result, _ = report_review.create(note, [source], out=tmp_path / "draft")
    rows = result["checks"]
    assert len(rows) == len(phrases)
    assert all(r["confirmable"] and r["current"]["state"] == "supported" for r in rows[:4])
    assert all(r["issue"] == "check_context" and not r["rule"] for r in rows[4:])


@pytest.mark.parametrize("data", [b"\x1f\x8b", b"\x1f\x8bbroken", b"\xff\xff", b"gene_id\tpadj\nA\t\x00"])
def test_unreadable_or_truncated_evidence_never_publishes(tmp_path, data):
    report = write(tmp_path / "study.md", "gene:A padj < .05.")
    path = tmp_path / "data.tsv.gz"
    path.write_bytes(data)
    with pytest.raises(ValueError):
        report_review.create(report, [path], out=tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_ambiguous_cells_do_not_borrow_neighboring_measurements(tmp_path):
    note = write(
        tmp_path / "study.md",
        "| Gene | padj |\n| --- | --- |\n"
        "| A | 0.04 (rounded) |\n| A | ~0.04 |\n| A | 0.04 | extra |\n| A | 2 |\n| A/B | 0.04 |\n"
        "| A | < 5% |\n\n"
        "Gene | Gene ID | padj\n---|---|---\nA | B | 0.04\n\n"
        "Gene | padj | padj\n---|---|---\nA | .01 | .02\n\n"
        "~~~\n| Gene | padj |\n| --- | --- |\n| A | 0.04 |\n~~~\n"
        "gene:A padj < 5%.\n",
    )
    table = write(tmp_path / "data.tsv", "Gene\tpadj\nA\t0.04\n")
    result, _ = report_review.create(note, [table], out=tmp_path / "draft")
    assert [r["issue"] for r in result["checks"]] == [
        "unclear_table_value",
        "unclear_table_value",
        "malformed_table_row",
        "invalid_threshold",
        "no_identifier",
        None,
        "multiple_identifiers",
        "ambiguous_table_header",
        None,
    ]
    assert result["summary"]["proposed"] == 2
    assert "table" not in result["checks"][-1]["span"]


@pytest.mark.parametrize(
    "args",
    [
        [],
        ["--verify", "draft"],
        ["--verify", "draft", "unexpected.tsv"],
        ["--demo", "--assembly", "GRCh37"],
        ["--demo", "other.md"],
        ["--confirm-all", "note.md"],
        ["--update", "dir", "--replace", "s1=file", "--replace", "s1=other"],
        ["--update", "dir", "--replace", "s1"],
        ["--expect", "0" * 64, "file.md"],
    ],
)
def test_review_cli_rejects_ambiguous_modes(tmp_path, capsys, monkeypatch, args):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as end:
        main(["review", *args])
    assert end.value.code == 2
    error = capsys.readouterr().err
    assert "error:" in error and "Traceback" not in error
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "raw",
    [
        "",
        "\ufeff",
        "Only comments\x00",
        "# Only heading\n",
        "~~~\nlog2FC > 1\n~~~\n",
        "---\ntitle: no prose\n---\n",
        "A" * 4097,
        "A" * ((1 << 20) + 1),
        "X.\n" * 8193,
    ],
)
def test_unreviewable_reports_leave_no_outputs(tmp_path, raw):
    path = write(tmp_path / "study.md", raw)
    with pytest.raises(ValueError):
        report_review.create(path, out=tmp_path / "bad")
    assert not (tmp_path / "bad").exists() and not list(tmp_path.glob(".bm-review-*"))


def test_revised_data_cannot_authorize_a_previously_missing_record(potential, tmp_path):
    draft, pin = potential
    later = write(tmp_path / "later.tsv", "AlleleID\tClinicalSignificance\n44\tBenign\n45\tPathogenic\n")
    changes = json.loads((draft / "decisions.json").read_bytes())
    decision = changes["decisions"][0]
    decision.update(choice="accept", reason="Check the intended record instead")
    decision["rule"]["row"] = "45"
    with pytest.raises(ValueError, match="cannot confirm"):
        report_review.update(draft, [later], out=tmp_path / "bad", expect=pin, decisions=changes)
    assert not (tmp_path / "bad").exists()
    assert report_review.verify(draft, expect=pin)["checks"][0]["rule"]["row"] == "44"
