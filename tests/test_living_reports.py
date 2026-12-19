"""A prose draft is always an author's judgment. Bound facts have executable provenance."""

from hashlib import sha256
import json

import pytest

import biomount as bm
from biomount import methodology, native_graph
from biomount.__main__ import main
from examples.planning.rna import PIN, SOURCE


def _make(tmp_path):
    source = tmp_path / "a.tsv"
    source.write_text("id\tn\tlabel\tassembly\nKRAS\t1\tA\t38\n")
    with bm.session("story", root=tmp_path / "old", public=True) as s:
        table = s.bind_table(source, key="id", identity=["assembly"])
        s.claim("below_two", table["KRAS"].n < 2)
        s.claim("tag", table["KRAS"].label == "A")
        s.claim("both", (table["KRAS"].n < 2) & (table["KRAS"].label == "A"))
    view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    source.write_text("id\tn\tlabel\tassembly\nKRAS\t3\t<b>|*malicious* @status:tag\t38\n")
    return view, view.advance(tmp_path / "updated", {"@e1": {"path": source}})


def test_local_invalidation_and_unchanged_bytes(tmp_path):
    a, b = _make(tmp_path)
    parts = [f"Paragraph {n}." for n in range(1, 19)]
    parts[3] = parts[10] = "The finding remains @status:below_two."
    parts[6] = "Figure 1, DESeq2 does not mask this value @val:count."
    parts[15] = "@table:top_de"
    template = "\n\n".join(parts)
    bindings = {"values": {"count": {"claim": "both", "column": "n"}},
                "tables": {"top_de": [{"Label": "@val:tag", "Count": "@val:count", "Decision": "@status:both"}]}}
    old = a.report(template, bindings)
    new = old.advance(b)
    assert [e["paragraph"] for e in new.narrative_invalidation_diff] == [4, 11]
    assert new.narrative_invalidation_diff[0]["changes"] == [
        dict(claim="below_two", before="supported", after="falsified", event="now_false")]
    assert new.manifest["rendered"] == [4, 7, 11, 16]
    assert new.markdown == b.report(template, bindings).markdown
    assert "| 3.0 | falsified |" in new.markdown
    assert "&lt;b&gt;&#124;" in new.markdown and "@status:" not in new.markdown
    assert new.advance(b).manifest["rendered"] == []
    assert new.advance(a).narrative_invalidation_diff[1]["changes"][0]["event"] == "now_supported"
    assert not new.manifest["narrative_verified"] and not new.manifest["advisory"]
    with pytest.raises(ValueError, match="exactly one"):
        a.report("@val:both")
    for typo in ("@val:", "@status:unknown", "@table:unknown", "@val:tag", "@status:below_two"):
        with pytest.raises(ValueError):
            a.report(typo, {"values": {"extra": "below_two"}})
    with pytest.raises(ValueError):
        a.report("@val:")
    a.config["roots"]["below_two"] = "modified"
    source = tmp_path / "a.tsv"
    source.write_text("id\tn\tlabel\tassembly\nKRAS\t7\tA\t37\n")
    with bm.session("story", root=tmp_path / "swapped", public=True) as s:
        table = s.bind_table(source, key="id", identity=["assembly"])
        s.claim("below_two", table["KRAS"].n < 2)
    other = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    with pytest.raises(ValueError, match="identity"):
        a.report("@status:below_two").advance(other)


def test_prose_ast_and_advisory(tmp_path):
    a, b = _make(tmp_path)
    drafts = ["Figure 1", "2026", "1. Results", "does not", "without", "不是", "没有", "DESeq2",
              "NCBI, FDA, KEGG, TPM", "[link](https://example.com)", "KRAS and KRAS", "A subset", "RNA-seq"]
    for text in drafts:
        report = a.report(text + " @status:below_two")
        assert report.markdown == text + " supported" and not report.manifest["narrative_verified"]
    text = ("Therefore this mutation causes aggressive breast cancer and patients should immediately start "
            "olaparib therapy.\nFDR=0.77 supported @status:below_two @val:below_two")
    ast = {"paragraphs": [{"id": "intro", "text": "A hypothesis", "depends": ["below_two"]},
                          {"id": "body", "text": text}]}
    report = a.report(ast).advance(b)
    assert report.markdown.startswith("A hypothesis\n\nTherefore")
    notes = {n["phrase"]: n for n in report.manifest["advisory"]}
    assert {"causes", "should immediately start", "therapy", "FDR=0.77", "supported"} <= notes.keys()
    assert notes["FDR=0.77"]["line"] == 4 and notes["FDR=0.77"]["candidates"] == ["@val:below_two"]
    assert [r["id"] for r in report.narrative_invalidation_diff] == ["intro", "body"]
    assert report.manifest["rendered"] == [2]


def test_cli_rebuild_pinned_report(tmp_path, capsys):
    a, b = _make(tmp_path)
    template, out = tmp_path / "paper.md", tmp_path / "published"
    template.write_text("Count @val:below_two. Decision @status:below_two\n")
    args = ["report", "compile", "--locked", str(b.path), "--expect-lock", b.pin,
            "--previous-lock", str(a.path), "--previous-pin", a.pin, "--template", str(template)]
    assert main(args + ["--out", str(out)]) == 0
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["narrative_invalidation_diff"][0]["paragraph"] == 1
    assert main(args + ["--verify", str(out)]) == 0
    (out / "report.md").write_text("Unbound change")
    assert main(args + ["--verify", str(out)]) == 2


def test_real_nfcore_bh_and_missing_reasons(tmp_path):
    assert sha256(SOURCE.read_bytes()).hexdigest() == PIN
    with bm.session("nf", root=tmp_path / "run", public=True) as s:
        t = s.bind_table(SOURCE, key="gene_id", check_bh=True)
        s.claim("tested", t["ENSMUSG00000023978"].padj < .05)
    view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    rows = view.sources.parsed["@e1"]["current"][1]
    assert methodology.summary(rows, check_bh=True) == {
        "total": 982, "tested": 960, "bh_valid": True, "precision": [7, 7],
        "missing": {"raw_and_adjusted_missing": 22}}
    assert view.rows["tested"]["current"] == "undetermined"
    assert native_graph.proof(view)["statistics"] == "1.1.0"
    next(row for _, row in rows.values() if row["padj"] != "NA" and float(row["padj"]) < .95)["padj"] = ".99"
    with pytest.raises(ValueError, match="BH"):
        methodology.bh_family(rows)
    assert methodology.missing_reason({"cook_outlier": "TRUE"}, None, None) == "cook_outlier_reported"
    assert methodology.missing_reason({"baseMean": "0"}, None, None) == "zero_mean"
    assert methodology.missing_reason({"independent_filter": "1"}, .9, None) == "independent_filter_reported"
    for row, p, q in [({"cook_outlier": "yes"}, .2, .2), ({"cook_outlier": "yes"}, .2, None), ({}, None, .1)]:
        with pytest.raises(ValueError):
            methodology.missing_reason(row, p, q)
    with pytest.raises(ValueError, match="filtering"):
        methodology.bh_family({"A": (1, {"pvalue": ".001", "padj": "NA"})})


def test_quantitative_disagreement(tmp_path):
    path = tmp_path / "raw.tsv"
    path.write_text("id\te\tse\tbf\nA\t-3\t.1\t10\nB\t3\t.1\t.1\nC\t3\t.1\t.2\n")
    with bm.session("test", root=tmp_path / "study", public=True) as s:
        f = s.bind_table(path, key="id")
        a, b, c = f["A"], f["B"], f["C"]
        s.claim("heterogeneous", s.meta((a.e, a.se), (b.e, b.se), minimum=1, max_i2=50))
        s.claim("homogeneous", s.meta((b.e, b.se), (c.e, c.se), minimum=1, max_i2=0))
        s.claim("opposed", s.posterior(a.bf, b.bf, prior=.5, minimum=.5))
        s.claim("moderate", s.posterior(a.bf, c.bf, prior=.5, minimum=.5))
    v = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    assert v.rows["heterogeneous"]["current"] == v.rows["opposed"]["current"] == "conflicted"
    assert v.rows["moderate"]["current"] == v.rows["homogeneous"]["current"] == "supported"
    assert {r["current"].get("conflict_reason") for r in v.facts.values()} == {
        "heterogeneity_above_limit", "opposing_bayes_factors", None}


def test_pinned_methodology_blocks_false_replication_and_opposing_engines(tmp_path):
    units = tmp_path / "units.tsv"
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    units.write_text("id\tdonor\tarm\n1\tA\tX\n2\tB\tX\n3\tC\tY\n4\tD\tY\n")
    a.write_text("id\tlog2FoldChange\tpadj\nK\t1\t.01\n")
    b.write_text("id\tlogFC\tFDR\nK\t.82\t.02\n")
    def run(folder):
        with bm.session("gates", root=tmp_path / folder) as s:
            t, r, d = [s.bind_table(p, key="id") for p in (a, b, units)]
            s.require_replication(d, donor="donor", condition="arm", model="independent")
            s.require_concordance(t, r, right_effect="logFC", right_adjusted="FDR")
            s.claim("up", t["K"].log2FoldChange > 0)
        return bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    ok = run("ok")
    assert ok.methodology["current"][0]["units"] == 4
    assert ok.methodology["current"][1]["compared"] == 1
    b.write_text("id\tlogFC\tFDR\nK\t-.82\t.02\n")
    with pytest.raises(ValueError, match="opposing_effects"):
        ok.advance(tmp_path / "fail", {"@e2": {"path": b}})
    units.write_text(units.read_text() + "5\tB\tX\n")
    with pytest.raises(ValueError, match="pseudoreplication"):
        run("repeat")


def test_public_clinvar_editions_update_only_the_relevant_narrative(tmp_path):
    from examples.discovery import living
    base = tmp_path / "story"
    details = living.prepare(base)
    assert details["versions"] == ["VCV000598618.1", "VCV000598618.10"]
    report = json.loads((base / "revised" / "report.json").read_text())
    assert report["rendered"] == [3, 4, 6, 7, 11]
    assert details["invalidated"] == [4, 11]
    assert report["bindings"]["@val:stars"]["value"] == 2
    assert report["bindings"]["@val:submitters"]["value"] == 3
    assert report["bindings"]["@val:adjusted"]["value"] == 1.769978e-15


def test_free_draft_is_unverified_and_modified_receipt_fails(tmp_path):
    a, _ = _make(tmp_path)
    unbound = a.report("Figure 1. This causes an effect. This does not establish clinical benefit.")
    assert unbound.manifest["assurance"] == "no_bound_slots"
    assert unbound.manifest["advisory"][0]["phrase"] == "causes"
    assert unbound.manifest["advisory"][0]["candidates"]
    old = a.report("@val:below_two")
    a.facts[a.rows["below_two"]["root"]]["current"]["observations"][0]["actual"] = 17
    with pytest.raises(ValueError, match="changed after"):
        old.advance(a)


@pytest.mark.parametrize("other", ["0", "nonsense"])
def test_contradictory_exclusion_columns_cannot_hide_behind_an_alias(other):
    with pytest.raises(ValueError, match="filtering"):
        methodology.missing_reason({"cook_outlier": "TRUE", "cooksOutlier": other}, None, None)
    with pytest.raises(ValueError, match="filtering"):
        methodology.missing_reason({"independent_filter": "1", "independentFilteringExcluded": other}, .5, None)


def test_advice_uses_readout_precision_and_does_not_invert_negations(tmp_path):
    first, last = _make(tmp_path)
    sentence = "This is not supported (@status:below_two). n=1, readout @val:below_two."
    old = first.report(sentence)
    note, = old.manifest["advisory"][:1]
    assert note["reason"] == "unbound_measurement"
    assert any(r["phrase"] == "not supported" for r in old.manifest["advisory"])
    changed = old.advance(last)
    mismatch, = changed.manifest["advisory"]
    assert mismatch["reason"] == "measurement_mismatch" and mismatch["bound_value"] == 3
    assert mismatch["candidates"] == ["@val:below_two"] and mismatch["phrase"] == "n=1"
    assert "n=1" in changed.markdown
    again = changed.advance(last)
    assert not again.narrative_invalidation_diff and again.manifest["pending_review"] == [1]
    assert again.advance(first).manifest["pending_review"] == [1]
    assert last.report("n=@val:below_two, @status:below_two").manifest["pending_review"] == []


def test_numeric_advice_requires_one_local_named_readout(tmp_path):
    a = tmp_path / "a.tsv"
    a.write_text("id\tpadj\tAF\nK\t.01236\t.1\nL\t.5\tNA\n")
    with bm.session("readout", root=tmp_path / "report", public=True) as s:
        table = s.bind_table(a, key="id")
        s.claim("k", table["K"].padj < .05)
        s.claim("l", table["L"].padj < .05)
        s.claim("af", table["K"].AF < .5)
        s.claim("absent", table["L"].AF < .5)
    v = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    notes = v.report("padj=0.012 @val:k, AF=10% @val:af\n\npadj=0.8 @val:k @val:l\n\n"
                     "AF=0.6 @val:absent\n\npadj=0.08 @val:k").manifest["advisory"]
    assert [n["reason"] for n in notes] == ["unbound_measurement"]*3 + ["measurement_missing", "measurement_mismatch"]
    assert notes[-1]["bound_value"] == .01236


def test_tampered_in_memory_status_cannot_be_rendered(tmp_path):
    a, b = _make(tmp_path)
    old = a.report("@status:below_two")
    b.rows["below_two"]["current"] = "supported"
    with pytest.raises(ValueError, match="decision changed"):
        old.advance(b)


def test_donor_fixed_effects_need_a_connected_contrast_and_pseudobulk_does_not_remove_pairing():
    def check(records, model):
        rows = {str(i): (i, dict(person=p, arm=a)) for i, (p, a) in enumerate(records)}
        return methodology.replication(rows, donor="person", condition="arm", model=model)
    nested = [("1", "A"), ("2", "A"), ("3", "B"), ("4", "B")]
    assert check(nested, "independent")["passed"] and check(nested, "pseudobulk")["passed"]
    assert check(nested * 2, "donor_blocked")["reasons"] == ["aliased_condition_and_donor"]
    crossed = [(p, a) for p in ("1", "2") for a in ("A", "B")]
    assert check(crossed, "donor_blocked")["passed"]
    assert check(crossed, "pseudobulk")["reasons"] == ["unmodeled_pairing"]
    assert not check(crossed + [("3", "C"), ("4", "C")], "donor_blocked")["passed"]


def test_signed_directions_require_comparable_rows(tmp_path):
    first, second = tmp_path / "first.tsv", tmp_path / "second.tsv"
    header = "id\tassembly\tlog2FoldChange\tpadj\n"
    first.write_text(header + "G\tGRCh38\t1\t.01\n")
    second.write_text(header + "G\tGRCh37\t1.1\t.02\n")
    with bm.session("results", public=True, root=tmp_path / "study") as s:
        for path in (first, second):
            s.bind_table(path, key="id", identity=["assembly"])
    v = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    check = [dict(check="direction", left="@e1", right="@e2")]
    with pytest.raises(ValueError, match="row identity"):
        methodology.assess(v.sources, check)
    second.write_text(header + "G\tGRCh38\t1.1\t.02\n")
    with bm.session("results", public=True, root=tmp_path / "both") as s:
        for path in (first, second):
            s.bind_table(path, key="id", identity=["assembly"])
    from biomount import code_channel
    host = code_channel.CodeChannel(review=bm.open_session(s.lock, expect_lock=s.receipt["sha256"]))
    step = dict(op="batch", table="@e1", rule=["<", "padj", .05])
    plain, gated = host.execute([step, dict(step, checks=check)])
    assert gated["checks_passed"] == 1 and gated["delta_sha256"] != plain["delta_sha256"]
    assert gated["current"] == plain["current"]
