"""Offline evidence projection, independent BH checks and detached human-review receipts."""

import csv
from io import StringIO
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from biomount import action_cache, brief_cli, fetch, local, policy, snapshots
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project, json_bytes

RESULT = "transcriptome/bulk-demo/differential.tsv"
PRIVATE = "unreleased-review"
AUTHOR = "test-author"
REVIEWER = "test-reviewer"


def cli(*args):
    return brief_cli.main(["claim", "contribute", *map(str, args)])


@pytest.fixture(autouse=True)
def offline(tmp_path, monkeypatch):
    for name in ("l0_snapshot", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, name, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(fetch, "_http", lambda *_: pytest.fail("unexpected HTTP"))
    with policy.mount("offline"):
        yield


def historical(tmp_path, **options):
    project = Project.parse({"format": "biomount.project.v1", "name": PRIVATE,
                             "assembly": "GRCh38", "genes": ["HBB"], **options})
    snaps = []
    for i, review in enumerate(("criteria provided, single submitter", "reviewed by expert panel"), 1):
        src = tmp_path / f"input-{i}.tsv"
        src.write_text(
            "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
            "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\tVCV\n"
            f"102\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tUncertain significance\t{review}\t1\t-\tVCV000000002.{i}\n")
        local._install("clinvar-variants", "v" + str(i), src, local.URLS["clinvar-variants"], None, False)
        snaps.append(snapshots.freeze(tmp_path / "store", project=project)["directory"])
    rules = tmp_path / "rules.json"
    term = {"field": "clinvar.review_status", "record": "gene/HBB/record.json", "op": "<",
            "value": 2, "variation_id": 2}
    rules.write_bytes(json_bytes({"format": "biomount.claim.v2", "claims": [
        {"id": PRIVATE, "all": [term]}, {"id": "stable", "all": [{**term, "value": 4}]}]}))
    return ["--public", "--baseline", snaps[0], "--current", snaps[1], "--rules", rules, "--claim", PRIVATE]


def test_historical_counterexample_and_scv_placeholders(tmp_path, capsys):
    args = historical(tmp_path)
    dest = tmp_path / "draft"
    capsys.readouterr()
    assert cli("draft", *args, "--out", dest) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["state"] == "draft" and not info["signed"]
    all_files = "".join(p.read_text(encoding="utf-8") for p in dest.iterdir())
    assert PRIVATE not in all_files and str(tmp_path) not in all_files
    proof = json.loads((dest / "evidence.json").read_bytes())
    assert proof["action_key"] == action_cache.action_key(args[2], args[4], args[6])
    step, = proof["failed_premises"]
    assert step["baseline"]["delivered"] and step["current"]["vcv"] == "VCV000000002.2"
    assert step["baseline"]["pass"] and not step["current"]["pass"]
    mapped, = json.loads((dest / "clinvar-scv.json").read_bytes())["rows"]
    assert mapped["Variant"]["G Start"] == 5227002 and mapped["Variant"]["AH Germline classification"] is None
    assert not (dest / "pubpeer.txt").exists() and "np:hasAssertion" in (dest / "nanopub.trig").read_text()
    verify = ["verify", dest, "--expect", info["draft_id"]]
    assert cli(*verify, *args) == 0 and json.loads(capsys.readouterr().out)["replayed"]
    assert cli("draft", *args[:-1], "stable", "--out", tmp_path / "skipped") == 2
    (dest / "evidence.json").write_text("{}")
    assert cli(*verify) == 2


@pytest.mark.parametrize("options", [{"privacy": "private"}, {"sample_derived": ["genes"]}])
def test_public_flag_cannot_override_private_evidence(tmp_path, options):
    args = historical(tmp_path, **options)
    assert cli("draft", *args, "--out", tmp_path / "draft") == 2
    assert not (tmp_path / "draft").exists()


def supplement(tmp_path):
    example = Path(__file__).resolve().parents[1] / "examples/rna"
    rna.install([example / "bulk.json"], "bulk", "https://example.org/synthetic")
    project = Project.load(example / "project.json")
    project = Project.parse({**project.spec(), "transcriptomes": ["bulk-demo"]})
    snap = snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
    rows = list(csv.DictReader(StringIO(snap.read(RESULT)[1].decode()), delimiter="\t"))
    table = tmp_path / "supplement.tsv"
    args = ["--public", "--current", snap.root, "--result", RESULT, "--gene", "f01", "--doi", "10.0000/test",
            "--supplement", table]

    def write(data):
        with table.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["cell_type", "feature_id", "p_value", "q_value"],
                                    delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(data)
        return [*args, "--expect-table", snapshots.digest(table.read_bytes())]

    return rows, write


def test_reproduce_q_only_for_matching_families(tmp_path, capsys):
    rows, write = supplement(tmp_path)
    dest = tmp_path / "draft"
    agreeing = write(rows)
    assert cli("draft", *agreeing, "--out", dest) == 2
    next(r for r in rows if r["feature_id"] == "f01")["q_value"] = "0.42"
    different = write(rows[::-1])
    assert cli("draft", *agreeing, "--out", dest) == 2  # old digest
    capsys.readouterr()
    assert cli("draft", *different, "--out", dest) == 0
    info = json.loads(capsys.readouterr().out)
    assert (dest / "pubpeer.txt").exists() and not (dest / "clinvar-scv.json").exists()
    evidence = json.loads((dest / "evidence.json").read_bytes())
    assert evidence["reported_q"] == 0.42 and evidence["family_size"] == 12
    assert evidence["frozen_q"] == pytest.approx(evidence["recomputed_q"])
    assert cli("verify", dest, "--expect", info["draft_id"], *different) == 0
    for invalid in (rows + rows, rows[:-1], [{**r, "p_value": "0.25"} for r in rows]):
        assert cli("draft", *write(invalid), "--out", tmp_path / "inconsistent") == 2


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="needs local OpenSSH")
def test_signed_draft_and_detached_test_approval(tmp_path, capsys):
    # Both principals and the evidence are isolated synthetic test fixtures.
    args = historical(tmp_path)
    trust = tmp_path / "trusted"
    for principal in (AUTHOR, REVIEWER):
        key = tmp_path / principal
        subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
        with trust.open("a") as out:
            out.write(principal + " " + key.with_suffix(".pub").read_text())
    root = tmp_path / "draft"
    capsys.readouterr()
    assert cli("draft", *args, "--identity", AUTHOR, "--key", tmp_path / AUTHOR, "--out", root) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["signed"] and info["state"] == "draft"
    auth = [root, "--expect", info["draft_id"], "--identity", AUTHOR, "--allowed-signers", trust]
    assert cli("verify", root, "--expect", info["draft_id"]) == 2
    approval = tmp_path / "review.json"
    assert cli("approve", *auth, "--reviewer", REVIEWER, "--key", tmp_path / AUTHOR, "--out", approval) == 2
    assert not approval.exists()
    assert cli("approve", *auth, "--reviewer", REVIEWER, "--key", tmp_path / REVIEWER, "--out", approval) == 0
    capsys.readouterr()
    assert cli("verify", *auth) == 0 and json.loads(capsys.readouterr().out)["state"] == "draft"
    assert cli("verify", *auth, "--reviewer", REVIEWER, "--approval", approval) == 0
    assert json.loads(capsys.readouterr().out)["state"] == "approved_for_manual_followup"
    approval.write_bytes(approval.read_bytes().replace(b"approved", b"sent"))
    assert cli("verify", *auth, "--reviewer", REVIEWER, "--approval", approval) == 2
    (root / "receipt.sig").write_text("bad signature")
    assert cli("verify", *auth) == 2


def test_negated_claim_draft_records_a_newly_true_leaf(tmp_path, capsys):
    from biomount import claim_v3
    args = historical(tmp_path)
    rules = args[6]
    graph = claim_v3.migrate(rules.read_bytes())
    key = graph["claims"][0]["root"]
    leaf, = graph["nodes"][key]["all"]
    graph["nodes"][leaf]["op"] = ">="
    graph["nodes"][key] = {"not": leaf}
    rules.write_bytes(json_bytes(graph))
    dest = tmp_path / "draft"
    assert cli("draft", *args, "--out", dest) == 0
    raw = (dest / "evidence.json").read_bytes()
    assert PRIVATE.encode() not in raw
    proof = json.loads(raw)
    assert len(proof["root_sha256"]) == 64 and "failed_premises" not in proof
    changed, = proof["changed_premises"]
    assert not changed["baseline"]["pass"] and changed["current"]["pass"]
    ident = json.loads(capsys.readouterr().out)["draft_id"]
    assert cli("verify", dest, "--expect", ident, *args) == 0
