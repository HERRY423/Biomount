"""Typed slots, proof receipts, and closed-world offline challenge controls."""

import json
import shutil
import subprocess
from unittest.mock import patch

import pytest

from benchmarks import report_adversarial as suite
from biomount import execution, report
from biomount.brief_cli import main
from biomount.config import RuntimeConfig, runtime
from biomount.projects import json_bytes
from biomount.readset import ReadSet


@pytest.fixture
def app(tmp_path):
    with runtime(RuntimeConfig(mode="offline", data_dir=tmp_path / "data", cache_dir=tmp_path / "cache")), \
            patch("biomount.fetch._http", side_effect=AssertionError("unexpected network")):
        base = suite.hybrid(tmp_path)
        yield report.ReportCompiler(suite.RULES, baseline=base, current=base)


def test_anchors_resolve_to_cited_measurements_and_paper(app):
    text = suite.STARS + "\r\n" + suite.AF + "\n" + suite.PAPER
    proof, files = app.render(text, anchored=True)
    assert app.render(text) == (proof, files)
    assert proof["format"] == "biomount.report.v2"
    assert proof["machine_grounded"] and proof["human_endorsed"] is False
    assert [json.loads(line)["rendered"] for line in files["report.txt"].splitlines()] == [
        "2", "1.37e-06", "PMID:1671712"]
    for binding in proof["bindings"]:
        name = binding["claim_id"]
        assert binding["predicate"] == app.rules[name]["all"][binding["premise"] - 1]
        assert binding["predicate_sha256"] == execution.digest(binding["predicate"])
        assert binding["field"] == binding["predicate"]["field"]
        for side, snapshot in app.snapshots.items():
            batch = ReadSet(snapshot, None).verified(files[side + ".reads.json"], require=[name])
            for locator in binding["evidence"][side]:
                key = locator["receipt"]
                assert locator["snapshot_id"] == snapshot.id and key in batch["citations"][name]
                selection = batch["reads"][key]["selection"]
                for field in ("path", "pointer", "record_sha256", "payload_sha256"):
                    assert locator[field] == selection[field]
                assert selection["byte_range"] == [0, locator["selection_size"]]
            if binding["field"] == "gnomad.af":
                assert {v["pointer"] for v in binding["evidence"][side]} == {
                    "/population_frequency/exome/af", "/population_frequency"}
            if "paper" in binding:
                batch = ReadSet(snapshot, None).verified(files[side + ".papers.json"], require=[name])
                paper, = binding["paper_evidence"][side]
                assert paper["receipt"] in batch["citations"][name] and paper["pointer"] == "/papers/0"


def test_missing_delivery_cannot_be_promoted(app):
    _, files = app.render(app.anchored_table())
    batch = json.loads(files["current.reads.json"])
    key = batch["citations"][suite.KEY][0]
    assert report._evidence(batch, suite.KEY, [key], batch["snapshot_id"], 0)
    batch["reads"][key]["delivered"] = 0
    with pytest.raises(report.Refusal, match="incomplete_citation"):
        report._evidence(batch, suite.KEY, [key], batch["snapshot_id"], 0)
    batch["reads"][key]["delivered"] = 1
    batch["reads"][key]["selection"]["byte_range"][1] -= 1
    with pytest.raises(report.Refusal, match="incomplete_citation"):
        report._evidence(batch, suite.KEY, [key], batch["snapshot_id"], 0)


def test_mcp_diagnostics_avoid_echoing_untrusted_values(app):
    slot = suite.AF.replace("gnomad.af", "PRIVATE_MARKER")
    reply = app.call({"template": suite.STARS + "\n" + slot, "anchored": True})
    assert reply["isError"] and "PRIVATE_MARKER" not in str(reply)
    issue = json.loads(reply["content"][0]["text"])
    assert issue == {"code": "field_mismatch", "offset": len(suite.STARS) + 1,
                     "unit": "unicode_codepoint", "expected": "gnomad.af", "premise": 2}
    assert app.call({"template": suite.AF, "anchored": "true"})["isError"]
    partial = app.call({"template": suite.AF, "anchored": True})
    assert json.loads(partial["content"][0]["text"])["code"] == "incomplete_scope"
    result = app.call({"template": suite.STARS + "\n" + suite.AF})["structuredContent"]
    assert result["scope"] == "machine_grounded_fields"
    assert json.loads(result["text"].splitlines()[-1])["rendered"] == "1.37e-06"
    legacy = "not supported {{bio:" + suite.KEY + ":1.current}}"
    with pytest.raises(report.Refusal, match="unbound_interpretation"):
        app.render(legacy, anchored=False)
    with pytest.raises(report.Refusal):
        app.render(legacy, anchored=True)
    for text in ("NOT " + suite.STARS, "不支持 " + suite.AF, suite.STARS + " increased", suite.STARS + suite.AF,
                 "{{bio:pmid:1671712}} " + suite.STARS, "VCV000018088 " + suite.STARS):
        with pytest.raises(report.Refusal):
            app.render(text)


def cli(app):
    root = str(app.snapshots["baseline"].root)
    return ["report", "verify", "--rules", str(suite.RULES), "--baseline", root, "--current", root, "--anchored"]


def test_compiler_and_cli_default_to_all_fields(app, tmp_path, capsys):
    legacy = "{{bio:" + suite.KEY + ":1.current}}"
    for option in ({}, {"anchored": None}, {"anchored": 0}):
        with pytest.raises(report.Refusal):
            app.render(legacy, **option)
    strict, _ = app.render(app.anchored_table())
    prefix = cli(app)[:-1]
    out = tmp_path / "strict"
    assert main([*prefix, "--out", str(out)]) == 0
    assert json.loads(capsys.readouterr().out)["report_id"] == strict["report_id"]
    assert main([*prefix, "--verify", str(out)]) == 0
    assert main([*prefix, "--legacy-slots", "--out", str(tmp_path / "implicit")]) == 2
    invalid = tmp_path / "wrong"
    invalid.write_text("Review stars fell from " + legacy + ".", encoding="utf-8")
    for flags in ([], ["--legacy-slots"]):
        assert main([*prefix, *flags, "--template", str(invalid), "--out", str(tmp_path / "other")]) == 2


def test_canonical_cli_scope_and_no_rule_substitution(app, tmp_path):
    out = tmp_path / "proof"
    assert main([*cli(app), "--out", str(out)]) == 0
    proof = json.loads((out / "proof.json").read_bytes())
    assert len(proof["bindings"]) == 4
    verify = [*cli(app), "--verify", str(out), "--expect", proof["report_id"]]
    assert main(verify) == 0
    proof["bindings"][0]["predicate"]["value"] = 99
    (out / "proof.json").write_bytes(json_bytes(proof))
    assert main(verify) == 2
    template = tmp_path / "slot"
    template.write_text(suite.AF)
    partial = tmp_path / "one"
    assert main([*cli(app), "--template", str(template), "--out", str(partial)]) == 2
    assert not partial.exists()
    template.write_text(suite.STARS + "\n" + suite.AF)
    assert main([*cli(app), "--template", str(template), "--out", str(partial)]) == 0
    assert main([*cli(app), "--verify", str(partial)]) == 2
    assert main([*cli(app), "--template", str(template), "--verify", str(partial)]) == 0
    assert main([*cli(app), "--table", "--verify", str(partial)]) == 2


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="optional OpenSSH")
def test_signature_attributes_bytes_and_never_implies_endorsement(app, tmp_path):
    key, allowed, output = (tmp_path / name for name in ("key", "trusted", "report"))
    subprocess.run(["ssh-keygen", "-t", "ed25519", "-q", "-N", "", "-f", str(key)], check=True)
    allowed.write_text("review " + key.with_suffix(".pub").read_text())
    args = [*cli(app), "--identity", "review"]
    assert main([*args, "--key", str(key), "--out", str(output)]) == 0
    assert main([*args, "--allowed-signers", str(allowed), "--verify", str(output)]) == 0
    assert json.loads((output / "proof.json").read_bytes())["human_endorsed"] is False


def test_bh_family_identity_and_independent_refusals(tmp_path):
    with runtime(RuntimeConfig(mode="offline", data_dir=tmp_path / "data", cache_dir=tmp_path / "cache")):
        rules, before, after = suite.rna_case(tmp_path)
        good = report.ReportCompiler(rules, baseline=before, current=before)
        proof, _ = good.render(suite.Q)
        locator, = proof["bindings"][0]["evidence"]["current"]
        assert locator["family_size"] == 12 and locator["selector"]["column"] == "q_value"
        assert locator["selector"]["row"] == {"cell_type": "Alpha", "feature_id": "f01"}
        assert len(locator["family_sha256"]) == 64
        bad = report.ReportCompiler(rules, baseline=before, current=after)
        with pytest.raises(report.Refusal, match="inconsistent_bh_family"):
            bad.render(suite.Q)


def test_adversarial_decisions_and_external_scoring(tmp_path):
    kit = tmp_path / "kit"
    answers = tmp_path / "answers.json"
    answers.write_text(json.dumps({"bare": {f"c{i:02d}": None for i in range(1, 22)}}))
    with patch("biomount.fetch._http", side_effect=AssertionError("unexpected network")):
        results = suite.run(tmp_path, export=kit, answers=answers)
    requests = json.loads((kit / "requests.json").read_bytes())["requests"]
    assert len(requests) == 21 and results["external_unverified"]["bare"]["over_refusal"] == 4
    for task in requests.values():
        assert set(task) == {"rules", "snapshots", "template"}
        assert all((kit / "snapshots" / ident / "manifest.json").is_file() for ident in task["snapshots"].values())
    assert results["study"] == "deterministic_controls" and "model" not in results and results["human_review"] is False
    assert results["accepted"] == 4 and results["refused"] == 17
    for case, code in (("uncovered_genome", "frequency_unknown"), ("mixed_assembly", "assembly_mismatch"),
                       ("synthetic_retraction", "retracted_paper"), ("tampered_bh", "inconsistent_bh_family")):
        assert results["controls"][case] == {"refusal": code}
    expected = {k: v.get("value") for k, v in results["controls"].items()}
    graded = suite.score({**expected, "measured_af": None, "known_stars": "3", "uncovered_genome": "0"}, expected)
    assert graded == dict(correct_field=2, incorrect_field=1, over_refusal=1, correct_refusal=16, false_acceptance=1)
    with pytest.raises(ValueError):
        suite.score({}, expected)


def test_scientific_labels_do_not_launder_numbers_or_invert_polarity(app):
    legacy = "{{bio:" + suite.KEY + ":1.current}}"
    for label in ("TP53", "BRCA1", "Figure 1:", "CD8+ T cells", "log2 fold change"):
        info, files = app.render(label + " " + legacy, anchored=False)
        assert info["scope"] == "machine_grounded_slots_only"
        assert files["report.txt"].decode().startswith(label)
    for text in ("NOT supported", "completely benign", "fell from", "rose from", "ｎｏｔ supported", "Figure 1.29",
                 "TP531", "TP53=0.3", "0.01", "４", "log2 fold change 3", "VCV000018088"):
        with pytest.raises(report.Refusal):
            app.render(text + " " + legacy, anchored=False)


def test_controlled_sentences_are_bound_to_one_predicate(app):
    cite = "{{bio:" + suite.KEY + "#1:"
    old = suite.STARS.replace(":current", ":baseline")
    line = ("Figure 1: For " + cite + "entity}}, the review stars " + cite + "direction}} from "
            + old + " to " + suite.STARS + ".")
    text = line + "\n" + suite.AF
    proof, files = app.render(text)
    assert files["report.txt"].decode().startswith(
        "Figure 1: For VCV000018088, the review stars remained unchanged from 2 to 2.")
    assert proof["coverage"][0]["status"] == "still_holds"
    assert len(proof["coverage"][0]["predicates"]) == 2
    for bad in (text.replace("from ", "did not change from "), text.replace("review stars", "allele frequency"),
                text.replace(old, suite.STARS), text.replace(old, suite.AF), text.replace("For ", "For TP53 "),
                text.replace("Figure 1", "Figure 1.3"), text.replace("For ", "Not for ")):
        with pytest.raises(report.Refusal):
            app.render(bad)


def test_all_claims_all_premises_required_even_when_one_passes(tmp_path, app):
    spec = json.loads(suite.RULES.read_bytes())
    spec["claims"].append({"id": "failure", "all": [{**spec["claims"][0]["all"][0], "value": 4}]})
    path = tmp_path / "all.json"
    path.write_bytes(json_bytes(spec))
    base = app.snapshots["baseline"].root
    compiler = report.ReportCompiler(path, baseline=base, current=base)
    successful = app.anchored_table()
    with pytest.raises(report.Refusal, match="incomplete_scope"):
        compiler.render(successful)
    failure = "{{bio:failure#1:clinvar.review_status:current}}"
    for incomplete in (successful + failure.replace("current", "baseline"), suite.STARS + " " + failure,
                       successful + suite.PAPER, successful + suite.STARS):
        with pytest.raises(report.Refusal, match="incomplete_scope"):
            compiler.render(incomplete)
    proof, _ = compiler.render(successful + failure)
    assert [c["status"] for c in proof["coverage"]] == ["still_holds", "baseline_false"]


def test_upstream_xml_binds_exact_pubmed_and_allele(app, upstream, tmp_path):
    import gzip
    import hashlib
    from pathlib import Path
    source = upstream("VCV000018088.62.xml.gz")
    assert source.read_bytes() == (suite.HYBRID / "local/clinvar-62.xml.gz").read_bytes()
    xml = gzip.decompress(source.read_bytes())
    text = app.anchored_table() + suite.PAPER
    proof, _ = app.render(text)
    assert proof["bindings"][-1]["association"]["current"]["xml_sha256"] == hashlib.sha256(xml).hexdigest()
    app.citations = Path(tmp_path)
    for old, new in ((b'Version="62"', b'Version="61"'), (b'AlleleID="33127"', b'AlleleID="33128"'),
                     (b'alternateAlleleVCF="T"', b'alternateAlleleVCF="C"'), (b'1671712', b'1671713')):
        (tmp_path / source.name).write_bytes(gzip.compress(xml.replace(old, new)))
        with pytest.raises(report.Refusal, match="unlinked_or_ambiguous_paper"):
            app.render(text)


def test_claim_graph_report_preserves_any_not_and_complete_citations(tmp_path, app):
    from biomount import claim_v3
    graph = claim_v3.migrate(suite.RULES.read_bytes())
    root = graph["claims"][0]["root"]
    children = graph["nodes"][root].pop("all")
    graph["nodes"][children[0]]["value"] = 4
    graph["nodes"][root]["any"] = children
    graph["nodes"]["opposite"] = {"not": root}
    graph["claims"].append({"id": "complement", "root": "opposite"})
    rules = tmp_path / "graph.json"
    rules.write_bytes(json_bytes(graph))
    base = app.snapshots["baseline"].root
    compiler = report.ReportCompiler(rules, baseline=base, current=base)
    with pytest.raises(report.Refusal, match="incomplete_scope"):
        compiler.render(app.anchored_table())
    proof, files = compiler.render(compiler.table())
    assert proof["format"] == report.V2 and proof["rules_sha256"] == execution.digest(graph)
    assert [row["status"] for row in proof["coverage"]] == ["still_holds", "baseline_false"]
    assert "dependencies.json" in files and len(proof["bindings"]) == 8
    doc = json.loads(files["claims.json"])
    assert doc["proof_tree"][root]["operator"] == "any"
    for side in ("baseline", "current"):
        batch = json.loads(files[side + ".reads.json"])
        assert set(batch["citations"]) == {suite.KEY, "complement"}


def test_multi_measurement_paragraph_never_merges_bindings(app):
    draft = app.call({}, name="report_template")["structuredContent"]["template"]
    first, second = draft.splitlines()
    text = "## Results\n" + first + " " + second
    proof, files = app.render(text)
    assert [b["premise"] for b in proof["bindings"]] == [1, 1, 1, 2, 2, 2]
    assert files["report.txt"].startswith(b"## Results\nVCV000018088 review stars ")
    assert len(files["report.txt"].splitlines()) == 2
    assert app.render("Results\n" + first[:-1] + "; " + second)
    for bad in (text.replace("Results", "Results confirmed"), text.replace("review stars", "classification"),
                text.replace("exome", "genome"), text.replace(". ", ". Not "),
                text.replace("#2:entity", "#1:entity"), text.replace("#1:entity", "CDK4"),
                text.replace("review stars ", "review stars 3 "), first + " " + suite.AF,
                first + " " + first):
        with pytest.raises(report.Refusal):
            app.render(bad)


def test_gene_beyond_sample_panel_requires_an_exact_bound_subject():
    rule = {"field": "gene.symbol", "record": "gene/CDK4/record.json", "op": "==", "value": "CDK4"}
    scope = {"gene": {"all": [rule]}}
    text = "For CDK4, the gene symbol is {{bio:gene#1:gene.symbol:current}}."
    assert report._anchored_slots(text, scope, "GRCh38")[1]
    for fake in ("CDK6", "CDK41", "CDK4=1", "CDK4 was not", "TP53"):
        with pytest.raises(report.Refusal):
            report._anchored_slots(text.replace("CDK4", fake), scope, "GRCh38")


def test_discovery_pages_are_bounded_but_verification_scope_is_fixed(app, tmp_path):
    rule = app.rules[suite.KEY]["all"][0]
    path = tmp_path / "many.json"
    # Distinct authored nodes preserve all 50 slots even though the selectors match.
    nodes = {f"term{i}": rule for i in range(50)}
    nodes["group"] = {"all": list(nodes)}
    path.write_bytes(json_bytes({"format": app.spec["format"], "nodes": nodes,
                                 "claims": [{"id": "all", "root": "group"}]}))
    base = app.snapshots["baseline"].root
    engine = report.ReportCompiler(path, baseline=base, current=base)
    first = engine.call({}, name="list_claims")["structuredContent"]
    second = engine.call({"cursor": first["nextCursor"]}, name="list_claims")["structuredContent"]
    assert "nextCursor" not in second
    assert [v["premise"] for v in first["claims"] + second["claims"]] == list(range(1, 51))
    for invalid in (-1, 7, "0", "50", "9999999999", "non-number", [], None):
        assert engine.call({"cursor": invalid}, name="list_claims")["isError"]
    partial = "\n".join(v["current"] for v in first["claims"])
    with pytest.raises(report.Refusal, match="incomplete_scope"):
        engine.render(partial)
