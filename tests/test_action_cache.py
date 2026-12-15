"""A real SSH signer, local OCI layout and public synthetic observations. No network."""

import json
from pathlib import Path
import shutil
import subprocess
from unittest.mock import patch

import pytest

from biomount import action_cache as cache, action_oci, claims, execution, policy
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project, json_bytes
from biomount.reference import chromosome
from biomount.snapshots import Snapshot, freeze

RNA = Path(__file__).resolve().parents[1] / "examples" / "rna"
SELECT = {"record": "variant/GRCh38/11-5227002-T-A/annotation.json", "field": "gnomad.af",
          "stratum": "exome", "op": "<", "value": 0.0001,
          "template": "PM2", "dataset": "gnomad_r4", "min_an": 10000}


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    for name, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                        "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                        "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, name, value)
    monkeypatch.setattr("biomount.fetch._http", lambda *_: pytest.fail("network access"))
    with policy.mount("offline"):
        yield


def capture(root, af=0.00001, **opts):
    project = Project.parse({"format": "biomount.project.v1", "name": "public", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"], **opts})
    value = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                          "refget": chromosome("GRCh38", "11").refget,
                          "vrs_id": "ga4gh:VA.fixture", "spdi": "NC_000011.10:5227001:T:A"}],
             "population_frequency": {"reference_assembly": "GRCh38", "dataset": "gnomad_r4",
                                      "coverage": {"exome": "observed"},
                                      "exome": {"af": af, "an": 100000, "ac": round(af * 100000), "filters": []}}}
    with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else value):
        return freeze(root / "snapshots", project=project)["directory"]


def rules(term=SELECT):
    return {"format": claims.FORMAT, "claims": [{"id": "observation", "all": [term]}]}


@pytest.fixture
def case(tmp_path):
    if not shutil.which("ssh-keygen"):
        pytest.skip("OpenSSH required")
    key = tmp_path / "signer"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", key], check=True)
    allowed = tmp_path / "allowed"
    allowed.write_text('publisher namespaces="biomount-claim-cache-v1" ' + key.with_suffix(".pub").read_text())
    path = tmp_path / "rules.json"
    path.write_bytes(json_bytes(rules()))
    return ["--baseline", capture(tmp_path), "--current", capture(tmp_path, 0.0001),
            "--rules", str(path), "--public", "--identity", "publisher"]


def args(root, evidence, op, backend="--store", *, dest="out"):
    options = (["--key", str(root / "signer")] if op == "build" else
               ["--out", str(root / dest), "--allowed-signers", str(root / "allowed")])
    return ["claim", "cache", op, backend, str(root / "store"), *evidence, *options]


@pytest.mark.parametrize("backend", ["--store", "--oci-layout"])
def test_cached_rna_skips_permutation_engine_and_replays_both_tables(tmp_path, case, capsys, backend):
    evidence = ["--input", str(RNA / "cells.json"), "--public", "--identity", "publisher"]
    build, use = [args(tmp_path, evidence, op, backend) for op in ("build", "use")]
    for cmd in (build, use):
        cmd.insert(2, "rna")
    assert main(build) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["rows"] == {"differential.tsv": 24, "enrichment.tsv": 16}
    assert main([*use, "--container-sha256", "a" * 64]) == 1
    assert main([str(RNA / "cells-current.json") if x == evidence[1] else x for x in use]) == 1
    capsys.readouterr()
    with patch.object(rna, "project", side_effect=AssertionError("RNA engine called on hit")):
        assert main([*use, "--expect", result["receipt_id"]]) == 0
    hit = json.loads(capsys.readouterr().out)
    assert hit["result_id"] == result["result_id"] and not hit["replayed"]
    use[use.index("--out") + 1] = str(tmp_path / "replay")
    assert main([*use, "--replay"]) == 0
    expected = rna.project(json.loads((RNA / "cells.json").read_bytes()), RNA)
    for name in result["rows"]:
        assert (tmp_path / "out" / name).read_bytes() == expected["_tables"][name].encode()
    use[use.index("--out") + 1] = str(tmp_path / "unsafe")
    if backend == "--store":
        (tmp_path / "store" / result["action_key"] / "differential.tsv").write_bytes(b"changed")
        assert main(use) == 2
    shutil.copytree(RNA, tmp_path / "inputs")
    study = tmp_path / "inputs/cells.json"
    use[use.index("--input") + 1] = str(study)
    (study.parent / "cells.tsv").write_bytes(b"changed")
    assert main(use) == 2
    study.write_bytes(b'{"id":"unknown"}')
    assert main(use) == 2 and not (tmp_path / "unsafe").exists()


@pytest.mark.parametrize("backend", ["--store", "--oci-layout"])
@pytest.mark.parametrize("nested", [False, True])
def test_verified_hit_does_not_run_the_engine_and_replay_compares_every_file(tmp_path, case, capsys, backend, nested):
    from biomount import claim_v3
    spec = rules()
    outputs = claims.FILES
    if nested:
        spec = claim_v3.migrate(json_bytes(spec))
        Path(case[5]).write_bytes(json_bytes(spec))
        outputs = claims.GRAPH_FILES
    build = args(tmp_path, case, "build", backend)
    use = args(tmp_path, case, "use", backend)
    assert main(use) == 1
    assert not json.loads(capsys.readouterr().out)["hit"]
    assert main(build) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["summary"]["now_false"] == 1
    assert result["action_key"] == cache.action_key(Snapshot(case[1]), case[3], spec)
    assert main(build) == 2
    with patch.object(claims, "evaluate", side_effect=AssertionError("cache hit recomputed")):
        assert main([*use, "--expect", result["receipt_id"]]) == 0
    hit = json.loads(capsys.readouterr().out)
    assert hit["hit"] and not hit["replayed"] and hit["evaluation_id"] == result["evaluation_id"]
    assert hit["compute_cpu_seconds"] >= hit["cpu_seconds_saved_estimate"] >= 0
    out = tmp_path / "out"
    assert {p.name for p in out.iterdir()} == set(outputs)
    assert len(json.loads((out / "current.reads.json").read_bytes())["citations"]["observation"]) == 2
    assert main([*args(tmp_path, case, "use", backend, dest="retry"), "--replay"]) == 0
    replay = json.loads(capsys.readouterr().out)
    assert replay["replayed"] and replay["cpu_seconds_saved_estimate"] == 0
    for name in outputs:
        assert (out / name).read_bytes() == (tmp_path / "retry" / name).read_bytes()
    assert main(["claim", "cache", "stats", backend, str(tmp_path / "store")]) == 0
    stats = json.loads(capsys.readouterr().out)
    assert stats["builds"] == 1 and stats["misses"] == 1 and stats["replays"] == 1
    assert stats["hit_rate"] == pytest.approx(2 / 3)


def test_key_binds_rule_program_inputs_and_runtime(tmp_path, monkeypatch):
    a, b = capture(tmp_path), capture(tmp_path, 0.0001)
    key = cache.action_key(a, b, rules())
    assert key != cache.action_key(b, a, rules())
    assert key != cache.action_key(a, b, rules({**SELECT, "min_an": 10001}))
    assert key != cache.action_key(a, b, rules(), container_sha256="1" * 64)
    with pytest.raises(ValueError, match="container"):
        cache.action_key(a, b, rules(), container_sha256="latest")
    monkeypatch.setattr(cache, "_program", lambda: "b" * 64)
    assert key != cache.action_key(a, b, rules())
    monkeypatch.setattr(execution, "implementation", lambda: execution.Implementation("2" * 64, "3" * 64))
    assert key != cache.action_key(a, b, rules())


def test_private_or_tampered_inputs_never_write_or_sign(tmp_path, case):
    for opts in ({"privacy": "private"}, {"sample_derived": ["variants"]}):
        bad = [*case]
        bad[1] = capture(tmp_path, **opts)
        with patch.object(cache.claim_signing, "sign", side_effect=AssertionError("signed private data")):
            assert main(args(tmp_path, bad, "build")) == 2
    (Path(case[1]) / SELECT["record"]).write_text("{}")
    assert main(args(tmp_path, case, "build")) == 2
    assert not (tmp_path / "store").exists() and not (CONFIG.data_dir / "claim-cache-usage").exists()


def test_no_downgrade_wrong_identity_pin_replay_or_tampering(tmp_path, case, capsys):
    assert main(args(tmp_path, case, "build")) == 0
    entry = tmp_path / "store" / json.loads(capsys.readouterr().out)["action_key"]
    use = args(tmp_path, case, "use")
    assert main([*use, "--identity", "other"]) == 2
    assert main([*use, "--expect", "0" * 64]) == 2
    with patch.object(cache, "_compute", return_value=({}, {})):
        assert main([*use, "--replay"]) == 2
    for name in cache.NAMES:
        path = entry / name
        raw = path.read_bytes()
        path.write_bytes(raw + b"x")
        assert main(use) == 2
        path.write_bytes(raw)
    (entry / "run.sh").write_text("unexpected")
    assert main(use) == 2
    assert not (tmp_path / "out").exists()


def test_oci_rejects_ambiguous_or_corrupt_blobs(tmp_path, case, capsys):
    assert main(args(tmp_path, case, "build", "--oci-layout")) == 0
    root = tmp_path / "store"
    key = json.loads(capsys.readouterr().out)["action_key"]
    index = root / "index.json"
    orig = index.read_bytes()
    data = json.loads(orig)
    data["manifests"] *= 2
    index.write_bytes(json_bytes(data))
    with pytest.raises(ValueError, match="ambiguous"):
        action_oci.get(root, key, cache.NAMES)
    index.write_bytes(orig)
    sha = data["manifests"][0]["digest"][7:]
    (root / "blobs" / "sha256" / sha).write_bytes(b"{}")
    assert main(args(tmp_path, case, "use", "--oci-layout")) == 2
    assert not (tmp_path / "out").exists()


def test_synthetic_rna_table_receipts_and_provenance(tmp_path, case, capsys):
    project = Project.parse({"format": "biomount.project.v1", "name": "demo", "assembly": "GRCh38",
                             "privacy": "offline", "transcriptomes": ["cells-demo"], "sample_derived": []})
    term = {"field": "rna.differential.q", "feature_id": "f01", "cell_type": "Alpha", "engine": "permutation",
            "record": "transcriptome/cells-demo/record.json", "op": "<", "value": 0.05}
    Path(case[5]).write_bytes(json_bytes(rules(term)))
    for i, source in enumerate(("https://example.org/synthetic-rna", "https://example.org/other")):
        tag = "demo" + str(i)
        rna.install([RNA / "cells.json"], tag, source)
        case[1] = case[3] = freeze(tmp_path / "rna", project=project, use={rna.DATASET: tag})["directory"]
        if i == 0:
            assert main(args(tmp_path, case, "build")) == 0
            assert json.loads(capsys.readouterr().out)["summary"]["still_holds"] == 1
            assert main([*args(tmp_path, case, "use"), "--replay"]) == 0
        else:
            with pytest.raises(ValueError, match="synthetic"):
                cache.action_key(case[1], case[3], rules(term))
