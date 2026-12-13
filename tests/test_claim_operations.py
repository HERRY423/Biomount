"""Claim tooling does not mix publisher identities, grades or incomplete labels."""

import json
import shutil
import subprocess

import pytest

from biomount import adjudication, brief_cli, claim_signing, claims, policy
from biomount.config import CONFIG


def test_dispatch_keeps_offline_policy(monkeypatch):
    called = []

    def verb(argv):
        called.append((policy.current().mode, argv))
        return 1

    monkeypatch.setattr(adjudication, "command", verb)
    assert brief_cli.main(["--mode", "open", "claim", "adjudicate", "score"]) == 1
    assert called == [("offline", ["score"])]


def test_signatures_bind_subject_role_and_principal(tmp_path):
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH not installed")
    key = tmp_path / "local"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-f", key, "-N", ""], check=True)
    trust = tmp_path / "trusted"
    trust.write_text("alice,bob " + key.with_suffix(".pub").read_text())
    sig = claim_signing.sign("cache", b"abc", "alice", key)
    claim_signing.verify("cache", b"abc", "alice", trust, sig)
    for purpose, data, user in [("badge", b"abc", "alice"), ("cache", b"abc", "bob"),
                                ("cache", b"tampered", "alice"), ("cache", b"abc", "*")]:
        with pytest.raises(ValueError):
            claim_signing.verify(purpose, data, user, trust, sig)
    with pytest.raises(ValueError):
        claim_signing.sign("arbitrary", b"abc", "alice", key)


def form(folder, person, rows, *, ident="P", filename=None):
    path = folder / (filename or person)
    data = "\t".join(adjudication.HEADER) + "\n"
    for label, value in rows:
        data += f"{ident}\t{label}\t{person}\t{value}\n"
    path.write_text(data)
    return path


def proof():
    return {"evaluation_id": "E", "claims": [
        {"id": "x", "status": "undetermined"}, {"id": "y", "status": "now_false"},
        {"id": "z", "status": "still_holds"}]}


def test_disagreement_stays_blind_until_arbitrated(tmp_path):
    reference = [("x", "now_false"), ("y", "now_false"), ("z", "still_holds")]
    a = form(tmp_path, "A", reference)
    b = form(tmp_path, "B", [("x", "undetermined"), *reference[1:]])
    result, pending = adjudication.score("P", proof(), a, b)
    assert not result["scored"] and result["disagreements"] == 1
    assert "evaluation_id" not in result and "agreement" not in result
    assert pending["arbitrate.tsv"].decode().splitlines()[1:] == ["P\tx\t\t"]
    for person, rows in [("A", reference[:1]), ("B", reference[:1]), ("C", reference)]:
        with pytest.raises(ValueError):
            adjudication.score("P", proof(), a, b, form(tmp_path, person, rows, filename="arb"))
    result, pending = adjudication.score("P", proof(), a, b, form(tmp_path, "C", reference[:1]))
    assert result["agreement"] == pytest.approx(2 / 3)
    assert result["counterexample_recall"] == 0.5 and result["counterexample_precision"] == 1
    assert result["reference_by_prediction"]["now_false"]["undetermined"] == 1
    assert result["unresolved_predictions"] == 1 and not pending
    assert result["wilson_95"][0] < result["agreement"] < result["wilson_95"][1]


def test_reject_partial_wrong_or_duplicate_forms(tmp_path):
    rows = [(entry["id"], entry["status"]) for entry in proof()["claims"]]
    a = form(tmp_path, "Reviewer", rows)
    for name, choices, ident in [
        ("reviewer", rows, "P"), ("B", rows, "X"), ("B", rows[1:], "P"), ("B", [*rows, rows[0]], "P"),
        ("B", [*rows[1:], ("x", "")], "P"), ("B", [*rows[1:], ("x", "unknown")], "P")
    ]:
        with pytest.raises(ValueError):
            adjudication.score("P", proof(), a, form(tmp_path, name, choices, ident=ident, filename="other"))


def test_panel_no_machine_labels_and_no_export_of_private_inputs(tmp_path, monkeypatch):
    from biomount import local, snapshots
    from biomount.projects import Project
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(CONFIG, "l0_snapshot", None)
    data = tmp_path / "test.tsv"
    data.write_text(
        "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
        "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
        "102\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tPathogenic\tcriteria provided, single submitter\t2\t-\n")
    rules = tmp_path / "rules.json"
    term = {"record": "gene/HBB/record.json", "field": "clinvar.review_status",
            "op": "<", "value": 2, "variation_id": 2}
    rules.write_text(json.dumps({"format": claims.FORMAT, "claims": [{"id": "x", "all": [term]}]}))
    with policy.mount("offline"):
        local._install("clinvar-variants", "one", data, local.URLS["clinvar-variants"], None, False)
        for sample in ([], ["genes"]):
            project = Project.parse({"format": "biomount.project.v1", "name": "study", "assembly": "GRCh38",
                                     "genes": ["HBB"], "sample_derived": sample})
            source = snapshots.freeze(tmp_path / "snap", project=project)["directory"]
            folder = tmp_path / ("private" if sample else "public")
            common = ["--baseline", source, "--current", source, "--rules", str(rules)]
            result = brief_cli.main(["claim", "adjudicate", "prepare", *common, "--out", str(folder)])
            if sample:
                assert result == 2 and not folder.exists()
                continue
            assert result == 0
            text = (folder / "cases.json").read_text()
            assert not any(k in text for k in ('"pass"', "still_holds", "evaluation_id", "failed_premises"))
            panel_id = json.loads(text)["panel_id"]
            a = form(tmp_path, "One", [("x", "still_holds")], ident=panel_id)
            b = form(tmp_path, "Two", [("x", "still_holds")], ident=panel_id)
            check = ["claim", "adjudicate", "score", *common, "--out", str(tmp_path / "scored"),
                     "--first", str(a), "--second", str(b)]
            assert brief_cli.main(check) == 0
            assert json.loads((tmp_path / "scored" / "score.json").read_text())["agreement"] == 1.0
            assert brief_cli.main(check) == 2
