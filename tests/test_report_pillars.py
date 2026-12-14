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
    _, files = app.render(suite.STARS)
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
    result = app.call({"template": suite.AF, "anchored": True})["structuredContent"]
    assert result["scope"] == "machine_grounded_fields"
    assert json.loads(result["text"])["rendered"] == "1.37e-06"
    legacy = "not supported {{bio:" + suite.KEY + ":1.current}}"
    assert app.render(legacy)[0]["format"] == "biomount.report.v1"
    with pytest.raises(report.Refusal):
        app.render(legacy, anchored=True)
    for text in ("NOT " + suite.STARS, "不支持 " + suite.AF, suite.STARS + " increased", suite.STARS + suite.AF,
                 "{{bio:pmid:1671712}} " + suite.STARS, "VCV000018088 " + suite.STARS):
        with pytest.raises(report.Refusal):
            app.render(text)


def cli(app):
    root = str(app.snapshots["baseline"].root)
    return ["verify", "report", "--rules", str(suite.RULES), "--baseline", root, "--current", root, "--anchored"]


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
    assert results["model"] == "not_run" and results["human_review"] is False
    assert results["accepted"] == 4 and results["refused"] == 17
    for case, code in (("uncovered_genome", "frequency_unknown"), ("mixed_assembly", "assembly_mismatch"),
                       ("synthetic_retraction", "retracted_paper"), ("tampered_bh", "inconsistent_bh_family")):
        assert results["controls"][case] == {"refusal": code}
    expected = {k: v.get("value") for k, v in results["controls"].items()}
    graded = suite.score({**expected, "measured_af": None, "known_stars": "3", "uncovered_genome": "0"}, expected)
    assert graded == dict(correct_field=2, incorrect_field=1, over_refusal=1, correct_refusal=16, false_acceptance=1)
    with pytest.raises(ValueError):
        suite.score({}, expected)
