"""Integrity, privacy and full-scan parity for the persisted dependency index."""

import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import stat
import subprocess
import sys

import pytest

from biomount import claim_index as ci

ROOT = Path(__file__).resolve().parents[1]
S = "a" * 64
R = "b" * 64
SOURCE = "gene/HBB/record.json#/summary"
GRAPH = ci.manifest(S, R, [("sensitive", [SOURCE, SOURCE, "other"]), ("review", ["other"])])


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


@pytest.fixture(scope="module")
def native(tmp_path_factory):
    if not shutil.which("cargo"):
        pytest.skip("optional Rust backend needs cargo")
    target = tmp_path_factory.mktemp("claim-index-rust")
    subprocess.run(["cargo", "build", "--locked", "--offline", "--release", "--lib", "--target-dir", target],
                   cwd=ROOT / "rust/claim-engine", check=True)
    library = ("biomount_claim_engine.dll" if os.name == "nt" else
               "libbiomount_claim_engine.dylib" if sys.platform == "darwin" else "libbiomount_claim_engine.so")
    path = target / "release" / library
    return {"native": path, "native_sha256": sha(path.read_bytes())}


@pytest.fixture(params=["python", "rust"])
def backend(request):
    return {} if request.param == "python" else request.getfixturevalue("native")


def test_full_scan_parity_and_stable_order(tmp_path, backend):
    rng = random.Random(819)
    keys = [f"source-{i}" for i in range(101)]
    rows = [(f"claim-{i}", [keys[i % len(keys)], *rng.sample(keys, 3)]) for i in range(1800)]
    graph = ci.manifest(S, R, rows)
    path = tmp_path / "index"
    pin = ci.build(graph, path)["index_sha256"]
    index = ci.Index(path, pin, **backend)
    for n in (1, 2, 12, 101):
        for _ in range(6):
            changed = rng.sample(keys, n)
            expected = [i for i, (_, deps) in enumerate(rows) if set(deps).intersection(changed)]
            assert index.query(changed + changed) == expected
    assert index.info["candidates_only"]
    for invalid in ([], ["missing"], ["missing", keys[0]], [None], [""], keys[1]):
        with pytest.raises(ValueError):
            index.query(invalid)


def test_private_publication_and_immutable_open(tmp_path, backend):
    path = tmp_path / "index"
    info = ci.build(GRAPH, path)
    if os.name != "nt":
        assert stat.S_IMODE(path.stat().st_mode) == 0o600
    assert (info["claims"], info["keys"], info["edges"]) == (2, 2, 3)
    assert all(x not in path.read_bytes() for x in (b"sensitive", b"other", b"HBB", b"review"))
    with pytest.raises(ValueError):
        ci.build(GRAPH, path)
    with pytest.raises(ValueError):
        ci.Index(path, "d"*64, **backend)
    index = ci.Index(path, info["index_sha256"], **backend)
    path.write_bytes(b"substituted")
    # An open reader owns authenticated immutable bytes. A fresh process rejects the swap.
    assert index.query([SOURCE]) == [0]
    with pytest.raises(ValueError, match="digest"):
        ci.Index(path, info["index_sha256"], **backend)


def test_reject_structural_corruption_even_with_recomputed_digest(tmp_path, backend):
    path = tmp_path / "index"
    ci.build(GRAPH, path)
    raw = path.read_bytes()
    malformed = [raw[:4], raw[:-1], raw + b"!", b"X" + raw[1:]]
    # Duplicate digest, non-increasing directory offsets, dangling and repeated ordinals.
    malformed += [raw[:152] + raw[116:148] + raw[184:], raw[:148] + bytes(4) + raw[152:],
                  raw[:-4] + b"\xff"*4, raw[:-12] + bytes(12)]
    for data in malformed:
        path.write_bytes(data)
        with pytest.raises(ValueError):
            ci.Index(path, sha(data), **backend)


def test_opt_in_graph_comparison(tmp_path):
    path = tmp_path / "index"
    pin = ci.build(GRAPH, path)["index_sha256"]
    assert "claim_ids" not in ci.Index(path, pin).report(["other"])
    named = ci.Index(path, pin, dependencies=GRAPH)
    assert named.report(["other"])["claim_ids"] == ["sensitive", "review"]
    for wrong in ({**GRAPH, "snapshot_id": R}, {**GRAPH, "rules_sha256": S},
                  {**GRAPH, "claims": GRAPH["claims"][::-1]},
                  ci.manifest(S, R, [("changed", ["other", SOURCE]), ("review", ["other"])]),
                  ci.manifest(S, R, [("sensitive", [SOURCE]), ("review", ["other"])])):
        with pytest.raises(ValueError, match="identity"):
            ci.Index(path, pin, dependencies=wrong)


def test_invalid_graphs_and_immutable_destination(tmp_path):
    for graph in ({}, {**GRAPH, "format": "future"}, {**GRAPH, "claims": []},
                  {**GRAPH, "snapshot_id": "unbound"}, {**GRAPH, "claims": GRAPH["claims"] * 2},
                  {**GRAPH, "claims": [{"id": "foo", "dependencies": ["x", "x"]}]},
                  {**GRAPH, "claims": [{"id": "foo", "dependencies": ["bad\nkey"]}]}):
        with pytest.raises(ValueError):
            ci.build(graph, tmp_path / "index")
    assert not (tmp_path / "index").exists()
    proof = tmp_path / "proof"
    proof.mkdir()
    (proof / "claims.json").write_text("{}")
    (proof / "current.reads.json").write_text("{}")
    with pytest.raises(ValueError, match="immutable evaluation"):
        ci.build(GRAPH, proof / "index")
    (tmp_path / "manifest.json").write_text('{"format":"biomount.snapshot.v1"}')
    with pytest.raises(ValueError, match="immutable"):
        ci.build(GRAPH, tmp_path / "index")


def test_native_requires_matching_library(tmp_path, native):
    path = tmp_path / "index"
    pin = ci.build(GRAPH, path)["index_sha256"]
    for kwargs in ({"native": native["native"]}, {"native_sha256": "a"*64},
                   {**native, "native_sha256": "a"*64}, {"native": path, "native_sha256": pin}):
        with pytest.raises(ValueError):
            ci.Index(path, pin, **kwargs)


def test_command_across_processes(tmp_path, capsys):
    graph = tmp_path / "deps.json"
    graph.write_text('{"format":"a","format":"b"}')
    path = tmp_path / "frozen.idx"
    build = ["build", "--dependencies", str(graph), "--out", str(path)]
    with pytest.raises(ValueError, match="duplicate"):
        ci.command(build)
    graph.write_text(json.dumps(GRAPH))
    with pytest.raises(ValueError, match="digest mismatch"):
        ci.command([*build, "--dependencies-sha256", "c" * 64])
    assert ci.command([*build, "--dependencies-sha256", sha(graph.read_bytes())]) == 0
    pin = json.loads(capsys.readouterr().out)["index_sha256"]
    args = [sys.executable, "-m", "biomount.brief_cli", "claim", "index",
            "query", "--index", path, "--expect", pin, "--changed", SOURCE]
    raw = subprocess.check_output(args, cwd=ROOT, timeout=20)
    assert json.loads(raw)["affected_ordinals"] == [0] and b"sensitive" not in raw and b"HBB" not in raw
    result = json.loads(subprocess.check_output([*args, "--dependencies", graph], cwd=ROOT, timeout=20))
    assert result["claim_ids"] == ["sensitive"]
