"""Only fabricated cases, labels and temporary test keys. No production panel is used."""

import json
import shutil
import subprocess

import pytest

from biomount import adjudication as adj, claims, review_signing
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.execution import digest
from biomount.projects import json_bytes

CLI = ["claim", "adjudicate"]
ROLES = ("first", "second", "arbitration")
NAMES = {"first": "key-a", "second": "key-b", "arbitration": "key-c"}
ONE = [("s1", "still_holds"), ("s2", "now_false"), ("s3", "now_false")]
TWO = [("s3", "now_false"), ("s2", "still_holds"), ("s1", "still_holds")]


def synthetic():
    term = {"field": "clinvar.review_status", "record": "gene/SYNTHETIC/record.json",
            "variation_id": 1, "op": "<", "value": 2}
    rules = {"format": claims.FORMAT, "claims": [{"id": key, "all": [term]} for key, _ in ONE]}
    panel = {"format": adj.FORMAT, "snapshots": {"baseline": "1" * 64, "current": "2" * 64},
             "rules_sha256": digest(rules),
             "cases": [{"claim": rule, "observations": [{"baseline": None, "current": None}]}
                       for rule in rules["claims"]]}
    panel["panel_id"] = digest(panel)
    proof = {"evaluation_id": "3" * 64, "claims": [{"id": key, "status": status} for key, status in ONE]}
    return panel, proof


def form(folder, role, rows, panel_id=None):
    ident = panel_id or synthetic()[0]["panel_id"]
    path = folder / (role + ".tsv")
    data = ["\t".join(adj.HEADER), *(f"{ident}\t{k}\talias-{role}\t{v}" for k, v in rows)]
    path.write_text("\n".join(data) + "\n")
    return path


@pytest.fixture
def signing_cli(tmp_path, monkeypatch):
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH needed")
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    lines = []
    for role in ROLES:
        key = tmp_path / role
        subprocess.run(["ssh-keygen", "-q", "-N", "", "-t", "ed25519", "-f", key], check=True)
        lines.append(f'{NAMES[role]} namespaces="biomount-review-v1" ' + key.with_suffix(".pub").read_text())
    (tmp_path / "allowed").write_text("".join(lines))

    def sign(role, key=None):
        return main([*CLI, "sign", "--panel", str(tmp_path / "cases.json"), "--form", str(tmp_path / (role + ".tsv")),
                     "--role", role, "--key", str(tmp_path / (key or role)), "--identity", NAMES[role],
                     "--out", str(tmp_path / (role + ".json"))])

    def score(dest="score", *, arb=False, inputs=None):
        inputs = inputs or ["--baseline", "mock", "--current", "mock", "--rules", "mock"]
        argv = [*CLI, "score", *inputs, "--strict",
                "--allowed-signers", str(tmp_path / "allowed"), "--out", str(tmp_path / dest)]
        for role in (ROLES if arb else ROLES[:2]):
            argv.extend(["--" + role, str(tmp_path / (role + ".tsv")),
                         "--" + role + "-identity", NAMES[role],
                         "--" + role + "-signature", str(tmp_path / (role + ".json"))])
        return argv

    return sign, score


@pytest.fixture
def setup(signing_cli, tmp_path, monkeypatch):
    monkeypatch.setattr(adj, "panel", lambda *_: synthetic())
    (tmp_path / "cases.json").write_bytes(json_bytes(synthetic()[0]))
    form(tmp_path, "first", ONE)
    form(tmp_path, "second", TWO)
    form(tmp_path, "arbitration", [("s2", "still_holds")])
    return signing_cli


def test_strict_random_order_blind_arbitration_and_signed_metrics(setup, tmp_path):
    sign, score = setup
    for role in ROLES:
        assert sign(role) == 0
    assert main(score("pending")) == 1
    pending = json.loads((tmp_path / "pending/score.json").read_bytes())
    assert pending["signatures_verified"] and not pending["scored"]
    assert pending["reviewer_agreement"] == pytest.approx(2 / 3)
    assert pending["reviewer_cohens_kappa"] == pytest.approx(0.4)
    for name in ("agreement", "cohens_kappa", "evaluation_id", "mismatches", "reference_by_prediction"):
        assert name not in pending
    assert (tmp_path / "pending/arbitrate.tsv").read_text().splitlines()[1].split("\t")[1:] == ["s2", "", ""]
    assert main([*score("resolved", arb=True), "--min-agreement", "0.6"]) == 0
    result = json.loads((tmp_path / "resolved/score.json").read_bytes())
    assert result["authentication"] == "distinct_trusted_keys" and not result["reviewer_identity_verified"]
    assert len({row["key_sha256"] for row in result["signatures"]}) == 3
    assert result["reviewer_cohens_kappa"] == result["cohens_kappa"] == pytest.approx(0.4)
    assert result["wilson_95"][0] < result["agreement"] < result["wilson_95"][1]
    assert result["reviewer_wilson_95"][0] < result["reviewer_agreement"] < result["reviewer_wilson_95"][1]
    assert not any(name in json.dumps(result) for name in NAMES.values())
    assert main(score("below_threshold", arb=True)) == 1


@pytest.mark.parametrize("role", ["second", "arbitration"])
def test_shared_key_behind_distinct_aliases_rejected(setup, tmp_path, role, capsys):
    sign, score = setup
    for name in ROLES:
        assert sign(name, "first" if name == role else name) == 0
    with (tmp_path / "allowed").open("a") as trust:
        trust.write(NAMES[role] + " " + (tmp_path / "first.pub").read_text())
    assert main(score(arb=True)) == 2
    assert "different signing keys" in capsys.readouterr().err
    assert not (tmp_path / "score").exists()


def test_missing_swapped_or_rewritten_signatures_cannot_fall_back(setup, tmp_path):
    sign, score = setup
    assert sign("first") == sign("second") == 0
    assert sign("first") == 2
    options = score()
    assert main(options[:-2]) == 2
    assert main([token for token in options if token != "--strict"]) == 2
    assert main([*options, "--first-identity", "key-b"]) == 2
    assert main([*options, "--second-signature", str(tmp_path / "first.json")]) == 2
    assert main([*options, "--arbitration-identity", "key-c"]) == 2
    assert main(score(arb=True)) == 2
    # Same semantic labels but the signed TSV bytes changed.
    form(tmp_path, "second", list(reversed(TWO)))
    assert main(options) == 2
    form(tmp_path, "second", TWO)
    path = tmp_path / "second.json"
    receipt = json.loads(path.read_bytes())
    receipt["statement"]["role"] = "first"
    path.write_bytes(json_bytes(receipt))
    assert main(options) == 2
    receipt["statement"]["role"] = "second"
    receipt["signature"] = json.loads((tmp_path / "first.json").read_bytes())["signature"]
    path.write_bytes(json_bytes(receipt))
    assert main(options) == 2
    assert not (tmp_path / "score").exists()


def test_wrong_panel_partial_duplicate_or_out_of_scope_arb(setup, tmp_path):
    sign, score = setup
    for bad in (ONE[:1], [*ONE, ONE[0]], [("s1", "")], []):
        form(tmp_path, "first", bad)
        assert sign("first") == 2
    form(tmp_path, "first", ONE, panel_id="0" * 64)
    assert sign("first") == 2
    form(tmp_path, "first", ONE)
    original = (tmp_path / "cases.json").read_bytes()
    (tmp_path / "cases.json").write_bytes(original.replace(b'"observations"', b'"changed"'))
    assert sign("first") == 2
    (tmp_path / "cases.json").write_bytes(original)
    form(tmp_path, "arbitration", ONE[:1])
    assert all(sign(r) == 0 for r in ROLES)
    assert main(score(arb=True)) == 2
    assert not (tmp_path / "score").exists()


def test_untrusted_signer_and_wrong_namespace(setup, tmp_path):
    sign, score = setup
    assert sign("first") == sign("second") == 0
    trust = tmp_path / "allowed"
    rows = trust.read_text()
    trust.write_text(rows.replace(review_signing.NAMESPACE, "unrelated"))
    assert main(score()) == 2
    trust.write_text(rows.replace("key-a", "*"))
    assert main(score()) == 2
    assert not (tmp_path / "score").exists()


def test_unsigned_not_authenticated_and_kappa_null_when_no_variation(tmp_path):
    panel, proof = synthetic()
    first = form(tmp_path, "first", ONE)
    second = form(tmp_path, "second", ONE)
    result, _ = adj.score(panel["panel_id"], proof, first, second)
    assert result["authentication"] == "unauthenticated"
    assert not result["signatures_verified"] and not result["reviewer_identity_verified"]
    assert result["cohens_kappa"] == result["reviewer_cohens_kappa"] == 1
    both = {"a": "undetermined", "b": "undetermined"}
    assert adj._kappa(both, both) is None
    left = {"a": "now_false", "b": "still_holds"}
    right = {"a": "still_holds", "b": "now_false"}
    assert adj._kappa(left, right) == -1


def test_agreed_forms_and_valid_receipts_for_another_panel(setup, tmp_path, monkeypatch):
    sign, score = setup
    form(tmp_path, "second", list(reversed(ONE)))
    assert sign("first") == sign("second") == 0
    assert main(score()) == 0
    result = json.loads((tmp_path / "score/score.json").read_bytes())
    assert result["signatures_verified"] and result["scored"] and result["disagreements"] == 0
    assert result["reviewer_cohens_kappa"] == result["cohens_kappa"] == 1
    assert not (tmp_path / "score/arbitrate.tsv").exists()
    panel, proof = synthetic()
    panel.pop("panel_id")
    panel["snapshots"]["current"] = "5" * 64
    panel["panel_id"] = digest(panel)
    monkeypatch.setattr(adj, "panel", lambda *_: (panel, proof))
    assert main(score("stale")) == 2
    assert not (tmp_path / "stale").exists()


def test_recomputed_panel_digest_cannot_include_machine_labels(setup, tmp_path):
    sign, _ = setup
    panel, _ = synthetic()
    panel.pop("panel_id")
    panel["cases"][0]["observations"][0]["baseline"] = {"actual": 1, "receipt": "6" * 64, "pass": True}
    panel["panel_id"] = digest(panel)
    (tmp_path / "cases.json").write_bytes(json_bytes(panel))
    form(tmp_path, "first", ONE, panel_id=panel["panel_id"])
    assert sign("first") == 2
    assert not (tmp_path / "first.json").exists()


@pytest.mark.parametrize("nested", [False, True])
def test_synthetic_end_to_end_panel_rebuilt_from_snapshots(signing_cli, tmp_path, monkeypatch, nested):
    from biomount import local, snapshots, policy
    from biomount.projects import Project

    sign, score = signing_cli
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(CONFIG, "l0_snapshot", None)
    genes = tmp_path / "genes.tsv"
    genes.write_text("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\nSYNTHETIC\tFiction\tHGNC:99999999\t\t\n")
    monkeypatch.setattr(CONFIG, "hgnc_tsv", str(genes))
    source = tmp_path / "fabricated.tsv"
    source.write_text(
        "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
        "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
        "1\t1\tSYNTHETIC\tGRCh38\t11\t12345\tT\tA\tBenign\tcriteria provided, single submitter\t1\t-\n")
    rules = tmp_path / "rules.json"
    rules.write_bytes(json_bytes({"format": claims.FORMAT, "claims": [synthetic()[0]["cases"][0]["claim"]]}))
    if nested:
        from biomount import claim_v3
        spec = claim_v3.migrate(rules.read_bytes())
        root = spec["claims"][0]["root"]
        spec["nodes"]["twice"] = {"not": "inverse"}
        spec["nodes"]["inverse"] = {"not": root}
        spec["claims"][0]["root"] = "twice"
        rules.write_bytes(json_bytes(spec))
    with policy.mount("offline"):
        local._install("clinvar-variants", "one", source, local.URLS["clinvar-variants"], None, False)
        project = Project.parse({"format": "biomount.project.v1", "name": "synthetic", "assembly": "GRCh38",
                                 "genes": ["SYNTHETIC"], "sample_derived": []})
        snap = snapshots.freeze(tmp_path / "snap", project=project)["directory"]
    out = tmp_path / "blind"
    args = ["--baseline", snap, "--current", snap, "--rules", str(rules)]
    assert main([*CLI, "prepare", *args, "--out", str(out)]) == 0
    data = (out / "cases.json").read_bytes()
    assert all(k not in data for k in (b'"pass"', b'"logical"', b'"witness"', b'"status"'))
    assert ("nodes" in json.loads(data)) == nested
    (tmp_path / "cases.json").write_bytes(data)
    for role in ("first", "second"):
        form(tmp_path, role, ONE[:1], panel_id=json.loads(data)["panel_id"])
        assert sign(role) == 0
    assert main(score(inputs=args)) == 0
    result = json.loads((tmp_path / "score/score.json").read_bytes())
    assert result["signatures_verified"] and result["agreement"] == 1
    assert result["reviewer_cohens_kappa"] is None and result["cohens_kappa"] is None
