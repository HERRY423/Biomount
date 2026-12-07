import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

import pytest

from biomount import fetch, projects, server, snapshots


def dossier(symbol, *args):
    value = fetch.fetch(fetch.Request("https://fixture.invalid/gene", "fixture"))
    return {"gene": {"symbol": symbol, "name": value["name"]}, "components": {"gene": {"status": "ok"}}}


def test_content_addressed_freeze(tmp_path):
    cache = fetch.Cache(tmp_path / "http.sqlite")
    store = tmp_path / "store"
    with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", return_value=b'{"name":"test"}'), \
            patch.object(projects, "gene_dossier", side_effect=dossier), patch.object(projects, "_releases", return_value={}):
        a = snapshots.freeze(store, ["hbb"])
        b = snapshots.freeze(store, ["HBB"])
    cache._db.close()
    assert a["snapshot_id"] == b["snapshot_id"] and a["receipt"] != b["receipt"]
    for run, hit in [(a, False), (b, True)]:
        receipt = json.loads(Path(run["receipt"]).read_bytes())
        assert receipt["observations"]["gene/HBB/record.json"][0]["from_cache"] is hit
    detached = tmp_path / "copy"
    shutil.copytree(a["directory"], detached)
    snap = snapshots.Snapshot(detached, a["snapshot_id"])
    assert snap.verify() == snap.id
    data = json.loads(snap.read("gene/HBB/record.json")[1])
    source = data["provenance"]["sources"][0]
    assert "retrieved_at" not in source and "from_cache" not in source
    assert snap.read(f"sources/{source['response_sha256']}.bin")[1] == b'{"name":"test"}'
    assert all(snap.read_uri(s["uri"])[1] for s in snap.manifest["skills"])
    uri = snap.prefix + "gene/HBB/summary.md"
    assert server.handle("resources/read", {"uri": uri}, [None], snapshot=snap)["contents"][0]["text"].encode() == snap.read_uri(uri)[1]
    assert server.handle("tools/list", {}, [None], snapshot=snap) == {"tools": []}
    with pytest.raises(server.RpcError):
        server.handle("tools/call", {"name": "gene_lookup"}, [None], snapshot=snap)
    env = {**os.environ, "BIOMOUNT_CACHE_DIR": str(tmp_path / "absent")}
    result = subprocess.run([sys.executable, "-m", "biomount", "read", "--snapshot", str(detached), uri],
                            capture_output=True, env=env, check=True)
    assert result.stdout == snap.read_uri(uri)[1]
    assert not (tmp_path / "absent").exists()
    with pytest.raises(ValueError, match="manifest digest"):
        snapshots.Snapshot(detached, "0" * 64)
    (detached / "extra.txt").touch()
    with pytest.raises(ValueError, match="unlisted"):
        snap.verify()
    (detached / "extra.txt").unlink()
    (detached / "sources" / (source["response_sha256"] + ".bin")).write_bytes(b"changed")
    with pytest.raises(ValueError, match="file digest"):
        snap.verify()


def test_changed_response_and_interrupted_freeze(tmp_path):
    ids = []
    for i in (1, 2):
        cache = fetch.Cache(tmp_path / f"{i}.sqlite")
        with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", return_value=json.dumps({"name": str(i)}).encode()), \
                patch.object(projects, "gene_dossier", side_effect=dossier), patch.object(projects, "_releases", return_value={}):
            ids.append(snapshots.freeze(tmp_path / "store", ["HBB"])["snapshot_id"])
        cache._db.close()
    assert ids[0] != ids[1]
    with patch.object(projects, "_releases", return_value={}), patch.object(projects, "gene_dossier", side_effect=RuntimeError("interrupted")), pytest.raises(RuntimeError):
        snapshots.freeze(tmp_path / "store", ["HBB"])
    assert {p.name for p in (tmp_path / "store").iterdir()} == set(ids) | {"receipts"}


def test_concurrent_freezes_publish_one_verified_directory(tmp_path):
    cache = fetch.Cache(tmp_path / "http.sqlite")
    store = tmp_path / "shared"
    with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", return_value=b'{"name":"test"}'), \
            patch.object(projects, "gene_dossier", side_effect=dossier), patch.object(projects, "_releases", return_value={}), \
            ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(lambda _: snapshots.freeze(store, ["HBB"]), range(3)))
    cache._db.close()
    assert len({r["directory"] for r in results}) == 1
    assert len({r["receipt"] for r in results}) == 3
    assert len(list(store.iterdir())) == 2
    assert snapshots.Snapshot(results[0]["directory"]).verify() == results[0]["snapshot_id"]
