"""Real offline snapshot and OpenSSH round trips for a single signed condition."""

from datetime import date
import json
from pathlib import Path
import shutil
import subprocess
from xml.etree import ElementTree

import pytest

from biomount import badges, claim_dsl, claim_signing, claims, local, policy
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project, json_bytes
from biomount.snapshots import digest, freeze

CLAIM = "unpublished-condition"
FIGURE = "sensitive-figure.svg"
IDENTITY = "review@example.org"
GENE = "gene/HBB/record.json"
PREDICATE = {"record": GENE, "variation_id": 2, "field": "clinvar.review_status", "op": "<", "value": 2}


@pytest.fixture
def case(tmp_path, monkeypatch):
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH required")
    monkeypatch.setattr(badges, "_today", lambda: date(2026, 1, 10))
    for key, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                       "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                       "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, key, value)
    monkeypatch.setattr("biomount.fetch._http", lambda *_: pytest.fail("network access"))
    key = tmp_path / "key"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
    signers = tmp_path / "allowed"
    signers.write_text(IDENTITY + " " + key.with_suffix(".pub").read_text())
    rules = tmp_path / "rules.json"
    rules.write_bytes(json_bytes({"format": claims.FORMAT, "claims": [
        {"id": CLAIM, "all": [PREDICATE]}, {"id": "baseline", "all": [{**PREDICATE, "op": ">="}]}]}))

    def snapshot(tag, review, **settings):
        source = tmp_path / f"{tag}.tsv"
        source.write_text(
            "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
            "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
            f"102\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tPathogenic\t{review}\t2\t-\n")
        with policy.mount("offline"):
            local._install("clinvar-variants", tag, source, local.URLS["clinvar-variants"], None, False)
            project = Project.parse({"format": "biomount.project.v1", "name": "unpublished-panel",
                                     "assembly": "GRCh38", "genes": ["HBB"], **settings})
            return freeze(tmp_path / "store", project=project)["directory"]

    before = snapshot("unpublished-one", "criteria provided, single submitter")
    after = snapshot("unpublished-two", "criteria provided, multiple submitters, no conflicts")

    def evidence(current=after, claim=CLAIM):
        return ["--claim", claim, "--baseline", before, "--current", current, "--rules", str(rules)]

    def issue(name, current=after, observed="2026-01-10", claim=CLAIM):
        return ["claim", "badge", "build", "--public", "--out", str(tmp_path / name), "--identity", IDENTITY,
                "--key", str(key), "--observed", observed, *evidence(current, claim)]

    trust = ["--identity", IDENTITY, "--allowed-signers", str(signers)]
    verify = ["claim", "badge", "verify", str(tmp_path / "badge"), *trust]
    return issue, verify, evidence, snapshot, ["claim", "badge", "subscribe", *trust]


def test_issue_replay_and_tamper(tmp_path, case, capsys):
    issue, verify, evidence, _, _ = case
    assert main(issue("badge")) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["state"] == "now_false" and info["failed_premises"] == [1]
    folder = tmp_path / "badge"
    assert {p.name for p in folder.iterdir()} == set(badges.FILES)
    raw = (folder / "badge.json").read_bytes()
    assert digest(raw) == info["badge_id"]
    data = json.loads(raw)
    term, = data["premises"]
    assert term["baseline"]["pass"] and not term["current"]["pass"]
    assert term["current"]["pointer"] == "/clinvar_variants/rows/0/stars"
    assert all(len(term["current"][k]) == 64 for k in ("receipt", "record_sha256", "versions_sha256"))
    svg = (folder / "badge.svg").read_bytes()
    assert digest(svg) == data["svg_sha256"] and ElementTree.fromstring(svg).tag.endswith("svg")
    assert b"2026-01-17" in svg and b"One rule" in svg
    for secret in (CLAIM, IDENTITY, "unpublished", "HBB", "variation_id", "actual", str(tmp_path)):
        assert secret.encode() not in raw + svg
    assert main([*verify, *evidence(), "--expect", info["badge_id"]]) == 0
    assert json.loads(capsys.readouterr().out)["replayed"]
    assert main([*verify, "--expect", "1" * 64]) == 2
    assert main([*verify, *evidence(claim="baseline")]) == 2
    assert main([*verify, "--identity", "other@example.org"]) == 2
    for name in badges.FILES:
        original = (folder / name).read_bytes()
        (folder / name).write_bytes(original + b"X")
        assert main(verify) == 2
        (folder / name).write_bytes(original)
    assert main(issue("badge")) == 2
    assert main([*verify, "--as-of", "2026-01-17"]) == 1
    assert main([*verify, "--as-of", "2026-01-09"]) == 1
    assert main([*verify, "--as-of", "2026-01-16"]) == 0


def test_disallow_signed_untrusted_text(tmp_path, case):
    issue, verify, *_ = case
    assert main(issue("badge")) == 0
    folder = tmp_path / "badge"
    data = json.loads((folder / "badge.json").read_bytes())
    data["premises"][0]["baseline"]["pointer"] = "<script>alert(1)</script>"
    raw = json_bytes(data)
    (folder / "badge.json").write_bytes(raw)
    (folder / "badge.sig").write_bytes(claim_signing.sign("badge", raw, IDENTITY, tmp_path / "key"))
    assert main(verify) == 2


def test_refuse_private_material_and_invalid_dates(tmp_path, case, monkeypatch):
    issue, _, evidence, snapshot, _ = case
    for settings in ({"sample_derived": ["genes"]}, {"privacy": "private"}):
        private = snapshot("restricted-" + next(iter(settings)), "unknown", **settings)
        assert main(issue("forbidden", private)) == 2
        assert main([*issue("forbidden"), "--baseline", private]) == 2
    assert main(issue("future", observed="2026-01-11")) == 2
    assert main([*issue("invalid"), "--valid-days", "0"]) == 2
    assert main(issue("invalid", claim="missing")) == 2
    assert main(issue(Path(evidence()[3]) / "new-dir")) == 2
    args = issue("forbidden")
    args.remove("--public")
    with pytest.raises(SystemExit):
        main(args)
    monkeypatch.setattr("biomount.readset.ReadSet.deliver", lambda *args, **kwargs: "fake")
    assert main(issue("forbidden")) == 2
    assert not (tmp_path / "forbidden").exists()


def test_figure_binding_and_replay(tmp_path, case):
    issue, verify, evidence, *_ = case
    figure = tmp_path / FIGURE
    figure.write_bytes(b"<svg>unpublished chart</svg>")
    graph = {"format": "biomount.dependencies.v1", "steps": [
        {"id": "source", "depends": [{"claim": CLAIM, "field": "clinvar.review_status"}],
         "claims": [CLAIM], "claim_text": {CLAIM: "<script>secret</script>"}},
        {"id": "figure", "after": ["source"], "outputs": [FIGURE], "illustrates": [CLAIM]}]}
    path = tmp_path / "graph.json"
    path.write_bytes(json_bytes(graph))
    bound = ["--dependencies", str(path), "--figure", FIGURE, "--artifacts-root", str(tmp_path)]
    assert main([*issue("badge"), *bound]) == 0
    raw = (tmp_path / "badge/badge.json").read_bytes()
    assert json.loads(raw)["figure"]["sha256"] == digest(figure.read_bytes())
    assert b"secret" not in raw and FIGURE.encode() not in raw and CLAIM.encode() not in raw
    assert main([*verify, *evidence(), *bound]) == 0
    figure.write_bytes(b"changed")
    assert main([*verify, *evidence(), *bound]) == 2
    assert main([*issue("invalid", claim="baseline"), *bound]) == 2
    graph["steps"][0]["depends"][0]["field"] = "clinvar.classification"
    path.write_bytes(json_bytes(graph))
    assert main([*issue("unrelated-field"), *bound]) == 2
    graph["steps"][0]["depends"][0]["field"] = "clinvar.review_status"
    graph["steps"][0]["after"] = ["figure"]
    path.write_bytes(json_bytes(graph))
    assert main([*issue("cycle"), *bound]) == 2


def test_missing_premises_are_explicit_and_masked_records_blocked(tmp_path, case, capsys):
    issue, verify, evidence, *_ = case
    path = tmp_path / "rules.json"
    spec = {"format": claims.FORMAT, "claims": [{"id": CLAIM, "all": [
        PREDICATE, {"field": "criterion.PS4", "record": GENE}]}]}
    path.write_bytes(json_bytes(spec))
    assert main(issue("badge")) == 0
    status = json.loads(capsys.readouterr().out)
    assert status["state"] == "undetermined" and status["unresolved_premises"] == [2]
    assert status["failed_premises"] == [1]
    assert main([*verify, *evidence()]) == 0
    data = json.loads((tmp_path / "badge/badge.json").read_bytes())
    assert data["premises"][1] == {"field": "criterion.PS4", "reason": "missing_case_control_evidence"}
    spec["claims"][0]["all"][1]["record"] = "sha256:" + "0" * 64
    path.write_bytes(json_bytes(spec))
    assert main(issue("masked")) == 2


def test_only_verified_synthetic_rna_is_allowed(tmp_path, case):
    issue, verify, evidence, *_ = case
    folder = shutil.copytree(Path(__file__).resolve().parents[1] / "examples/rna", tmp_path / "input")
    project = Project.parse({"format": "biomount.project.v1", "name": "demo", "assembly": "GRCh38",
                             "transcriptomes": ["cells-demo"], "sample_derived": []})
    source = f"claim {CLAIM}: rna.differential(study=cells-demo, gene=f01, cell_type=Alpha, engine=permutation).q < 0.05."
    (tmp_path / "rules.json").write_bytes(json_bytes(claim_dsl.compile_rules(source)))

    def example(tag):
        with policy.mount("offline"):
            rna.install([folder / "cells.json"], tag, "https://example.org/synthetic-rna")
            return freeze(tmp_path / "store", project=project)["directory"]

    before = example("original")
    assert main([*issue("badge", before), "--baseline", before]) == 0
    assert main([*verify, *evidence(before), "--baseline", before]) == 0
    raw = (tmp_path / "badge/badge.json").read_bytes()
    proof = json.loads(raw)["premises"][0]["current"]
    assert proof["column"] == "q_value" and len(proof["table_sha256"]) == 64
    assert b"cells-demo" not in raw and b"Alpha" not in raw
    counts = folder / "cells-counts.tsv"
    counts.write_text(counts.read_text().replace("SYN01\t6\t", "SYN01\t7\t", 1))
    assert main([*issue("unknown-source", example("edited")), "--baseline", before]) == 2


def test_subscription_selects_latest_no_stale_fallback(tmp_path, case, capsys):
    issue, _, evidence, snapshot, subscribe = case
    before = evidence()[3]
    assert main([*issue("old", before, "2026-01-04"), "--valid-days", "60"]) == 0
    first = json.loads(capsys.readouterr().out)
    assert first["state"] == "still_holds"
    subject = first["subject_id"]
    assert main(issue("new")) == 0
    assert json.loads(capsys.readouterr().out)["subject_id"] == subject
    assert main(issue("gap", snapshot("missing-stars", "unknown"))) == 0
    assert json.loads(capsys.readouterr().out)["state"] == "undetermined"
    assert main(issue("before", claim="baseline")) == 0
    assert json.loads(capsys.readouterr().out)["state"] == "baseline_false"
    args = [*subscribe, str(tmp_path / "new"), str(tmp_path / "old"), "--subject", subject]
    assert main([*args, "--out", str(tmp_path / "site")]) == 0
    assert json.loads(capsys.readouterr().out)["summary"] == {"now_false": 1}
    assert (tmp_path / "site" / subject / "badge.sig").read_bytes() == (tmp_path / "new/badge.sig").read_bytes()
    assert main([*args, "--as-of", "2026-01-17", "--out", str(tmp_path / "expired")]) == 1
    assert json.loads(capsys.readouterr().out)["summary"] == {"expired": 1}
    assert not (tmp_path / "expired" / subject).exists()
    assert main([*args, "--subject", "0" * 64]) == 1
    assert json.loads(capsys.readouterr().out)["summary"]["missing"] == 1
    assert main([*subscribe, str(tmp_path / "new"), str(tmp_path / "gap")]) == 2
    (tmp_path / "old/badge.svg").write_bytes(b"changed")
    assert main([*args, "--out", str(tmp_path / "aborted")]) == 2
    assert not (tmp_path / "aborted").exists()


def test_graph_badge_recomputes_anonymous_logic_without_disclosing_ids(tmp_path, case, capsys):
    from biomount import claim_v3
    issue, verify, evidence, _, _ = case
    path = tmp_path / "rules.json"
    graph = claim_v3.migrate(path.read_bytes())
    first, last = [r["root"] for r in graph["claims"]]
    graph["nodes"]["private-inverse"] = {"not": last}
    graph["nodes"]["private-either"] = {"any": [first, "private-inverse"]}
    graph["claims"][0]["root"] = "private-either"
    path.write_bytes(json_bytes(graph))
    assert main(issue("badge")) == 0
    assert json.loads(capsys.readouterr().out)["state"] == "now_false"
    assert main([*verify, *evidence()]) == 0
    raw = (tmp_path / "badge/badge.json").read_bytes()
    assert b"private-" not in raw and CLAIM.encode() not in raw and b"HBB" not in raw
    doc = json.loads(raw)
    doc.pop("subject_id")
    doc.pop("svg_sha256")
    assert doc["logic"][-1][0] == "any"
    for step in (["any", 99], ["not", 0, 1], ["all", 0], ["any", True], ["any", 0, 0]):
        with pytest.raises(ValueError):
            badges._validate({**doc, "logic": doc["logic"][:-1] + [step]})
    with pytest.raises(ValueError, match="status"):
        badges._validate({**doc, "status": "baseline_false"})
