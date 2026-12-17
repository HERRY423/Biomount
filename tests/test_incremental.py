"""Native preview parity, observation invalidation and refusal of incomplete proofs."""

import json
from pathlib import Path
import shutil
import subprocess
from unittest.mock import patch

import pytest

from biomount import claim_dsl, claims, incremental, local, policy
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.snapshots import freeze

RUST = Path(__file__).resolve().parents[1] / "rust/claim-engine"
GENE = "gene/HBB/record.json"
STARS = {"record": GENE, "variation_id": 2, "field": "clinvar.review_status", "op": "<", "value": 2}
CLASS = {**STARS, "field": "clinvar.classification", "op": "in", "value": ["P", "LP"]}


@pytest.fixture(scope="module")
def binary(tmp_path_factory):
    if not shutil.which("cargo"):
        pytest.skip("native engine tests need Cargo")
    target = tmp_path_factory.mktemp("native")
    subprocess.run(["cargo", "build", "--locked", "--offline", "--target-dir", target], cwd=RUST, check=True)
    return shutil.which("biomount-claim-engine", path=str(target / "debug"))


def setup(tmp_path, monkeypatch):
    for name, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                        "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                        "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, name, value)
    project = Project.parse({"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38",
                             "genes": ["HBB"], "sample_derived": ["genes"]})

    def snapshot(release, stars):
        path = tmp_path / f"{release}.tsv"
        path.write_text(
            "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
            "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
            f"102\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tPathogenic\t{stars}\t2\t-\n")
        local._install("clinvar-variants", release, path, local.URLS["clinvar-variants"], None, False)
        return freeze(tmp_path / "snapshots", project=project)["directory"]

    with policy.mount("offline"):
        a = snapshot("a", "criteria provided, single submitter")
        b = snapshot("b", "criteria provided, multiple submitters, no conflicts")
        gap = snapshot("gap", "unknown")
    rules = tmp_path / "rules.json"
    rules.write_bytes(json_bytes({"format": claims.FORMAT, "claims": [
        {"id": "sensitive", "all": [STARS, CLASS]},
        {"id": "category", "all": [CLASS]},
        {"id": "before", "all": [{**STARS, "op": ">="}]},
    ]}))
    return ["exp", "incremental", "--baseline", a, "--current", b, "--current", b,
            "--current", gap, "--current", a, "--rules", str(rules)]


def test_sparse_preview_repeated_update_loss_and_rollback(tmp_path, monkeypatch, binary, capsys):
    out = tmp_path / "preview"
    args = [*setup(tmp_path, monkeypatch), "--engine", binary, "--check-full", "--out", str(out)]
    assert main(args) == 0
    log = capsys.readouterr().out
    raw = (out / "incremental.json").read_text()
    assert all(key not in log + raw for key in ("sensitive", "HBB", "variation_id", "actual"))
    assert "affected" not in log
    result = json.loads(raw)
    assert result["redacted"] and result["preview_only"] and result["observations"] == 2
    batches = result["batches"]
    assert all(len(step["checked_evaluation_id"]) == 64 for step in batches)
    assert [step["rechecked"] for step in batches] == [2, 0, 2, 2]
    assert [c["id"] for c in batches[0]["affected"]] == ["claim-1", "claim-3"]
    assert batches[0]["predictions"]["now_false"] == 1
    assert batches[2]["predictions"]["undetermined"] == 2
    assert batches[3]["predictions"]["still_holds"] == 2
    assert main(args) == 2


def test_delivery_gate_and_bad_prediction_fail_closed(tmp_path, monkeypatch):
    out = tmp_path / "preview"
    args = [*setup(tmp_path, monkeypatch), "--engine", __file__, "--check-full", "--out", str(out)]
    with patch.object(ReadSet, "deliver", return_value="fake"):
        assert main(args) == 2
    with patch.object(incremental, "_native", return_value=("110", [{0: "1", 2: "1"}, {}, {}, {}])):
        assert main(args) == 2
    assert not out.exists()


def test_frequency_boundaries_and_unordered_membership(binary):
    rules = [[(0, "<", "f0.0001")], [(0, "in", "f0.0001,f0.25")], [(1, "!=", "i0")]]
    initial, batches = incremental._native(binary, rules, ["f0.00009", "i2"], [{0: "f0.0001"}, {0: "?"}])
    assert initial == "101"
    assert batches == [{0: "0", 1: "1"}, {0: "?", 1: "?"}]


def test_signed_model_effect_and_missing_evidence(binary):
    spec = claim_dsl.compile_rules("""
claim down: rna.differential(study=study, gene=f01, engine=edgeR).log2fc < -1.
claim missing: PS4(record=gene/HBB/record.json).
""")
    # The legacy Rust preview accepts flat conjunctions only.
    assert not any("not" in node or "any" in node for node in spec["nodes"].values())
    flat = {"format": claims.FORMAT, "claims": [{"id": k, "all": terms} for k, terms in claims.predicates(spec).items()]}
    _, rules = incremental._compile(flat)
    initial, batches = incremental._native(binary, rules, ["r-1.5", "?"], [{0: "r-1"}, {0: "?"}])
    assert initial == "1?" and batches == [{0: "0"}, {0: "?"}]


def test_reject_malformed_response():
    with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 0, b"1\n1\n88 0\n")):
        with pytest.raises(ValueError, match="invalid response"):
            incremental._native(Path("engine"), [[(0, "<", "i2")]], ["i2"], [{}])


def test_shared_graph_incremental_not_any_incomplete_and_rollback(tmp_path, monkeypatch):
    from biomount import claim_v3
    args = setup(tmp_path, monkeypatch)
    path = Path(args[-1])
    spec = claim_v3.migrate(path.read_bytes())
    first, second, last = [r["root"] for r in spec["claims"]]
    spec["nodes"].update(inverse={"not": first}, union={"any": [second, last]})
    spec["claims"].extend([{"id": "inverse", "root": "inverse"}, {"id": "union", "root": "union"}])
    path.write_bytes(json_bytes(spec))
    dest = tmp_path / "sparse"
    with patch.object(incremental, "_native", side_effect=AssertionError("flat engine")):
        assert main([*args, "--check-full", "--out", str(dest)]) == 0
    raw = (dest / "incremental.json").read_text()
    assert "sensitive" not in raw and "inverse" not in raw
    data = json.loads(raw)
    assert data["redacted"] and data["engine"] == "python-graph"
    assert all(len(batch["checked_evaluation_id"]) == 64 for batch in data["batches"])
    assert [batch["rechecked"] for batch in data["batches"]] == [4, 0, 4, 4]
    assert data["batches"][2]["predictions"]["undetermined"] == 4
    assert main([*args, "--engine", __file__]) == 2
