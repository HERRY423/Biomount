"""Exercise the actual loopback-free daemon process and its bounded binary frames."""

import base64
from contextlib import closing, contextmanager, ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import time

import pytest

from biomount import daemon
from biomount.projects import PROJECT_FORMAT
from mcpfs_backing_fixture import build, columnar_blocks


@contextmanager
def running(*options):
    with tempfile.TemporaryDirectory() as private:
        folder = Path(private).resolve()
        root = folder / "session"
        env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
        # Starting with an open ambient policy must still select offline.
        env.update(BIOMOUNT_MODE="open", BIOMOUNT_DATA_DIR=str(folder / "db"), BIOMOUNT_CACHE_DIR=str(folder / "cache"),
                   BIOMOUNT_GENES="HBB")
        proc = subprocess.Popen([sys.executable, "-m", "biomount.daemon", "serve", root, *options],
                                env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        try:
            until = time.monotonic() + 20
            while not (root / "token").exists() or (root / "token").stat().st_size != 32:
                if proc.poll() is not None or time.monotonic() > until:
                    raise AssertionError(proc.communicate(timeout=1))
                time.sleep(0.01)
            assert daemon.request(root, "ping") == {}
            yield root
            daemon.request(root, "shutdown")
            assert proc.wait(timeout=10) == 0
            assert not (root / "token").exists() and not (root / "rpc.sock").exists()
            assert (root / "audit.ndjson").is_file()
        finally:
            if proc.poll() is None:
                proc.terminate()
                proc.wait(timeout=10)
            proc.stdout.close()
            proc.stderr.close()


def test_mcp_and_log_are_bound_to_a_local_session():
    with running() as root:
        key = (root / "token").read_bytes()
        if not daemon.WINDOWS:
            for name in ("token", "rpc.sock", "audit.ndjson"):
                assert stat.S_IMODE((root / name).stat().st_mode) == 0o600
            (root / "token").chmod(0o640)
            with pytest.raises(PermissionError):
                daemon.request(root, "ping")
            (root / "token").chmod(0o600)
        info = daemon.request(root, "initialize", {"protocolVersion": "2025-06-18"})
        assert info["protocolVersion"] == "2025-06-18"
        assert daemon.request(root, "resources/list")["resources"]
        assert daemon.request(root, "resources/templates/list")["resourceTemplates"]
        assert any(t["name"] == "gene_lookup" for t in daemon.request(root, "tools/list")["tools"])
        tool = daemon.request(root, "tools/call", {"name": "gene_lookup", "arguments": {"gene": "HBB"}})
        assert tool["structuredContent"]["entrez_id"] == 3043
        uri = "bio://gene/HBB/record.json"
        result = daemon.request(root, "resources/read", {"uri": uri})
        assert json.loads(result["contents"][0]["text"])["gene"]["symbol"] == "HBB"
        assert result["_meta"]["biomount"]["privacy_class"] == "private"
        with pytest.raises(ValueError):
            daemon.request(root, "resources/read", {"uri": "file:///etc/passwd"})
        with pytest.raises(ValueError):
            daemon.request(root, "pages/read", {"offset": 0, "length": 1})
        with pytest.raises(ValueError):
            daemon.request(root, "ping", {"key": "x" * (1 << 20)})
        log = (root / "audit.ndjson").read_bytes()
        assert all(value not in log for value in (b"HBB", b"gene_lookup", b"bio://", b"/etc/passwd", key))
        rows = [json.loads(line) for line in log.splitlines()]
        assert [v["seq"] for v in rows] == list(range(1, len(rows) + 1))
        assert rows[-1]["status"] == "error"
        assert rows[-3]["output_sha256"] == sha256(daemon._bytes({"result": result})).hexdigest()


def test_private_endpoint_auth_and_explicit_backpressure():
    with running("--clients", "2") as root:
        address = daemon._address(root, (root / "token").read_bytes())
        with closing(daemon._connect(address)) as one, closing(daemon._connect(address)) as two:
            c1, c2 = daemon._receive(one, 32), daemon._receive(two, 32)
            assert c1 != c2 and len(c1) == len(c2) == 32
            with pytest.raises(BlockingIOError, match="busy"):
                daemon.request(root, "ping")
            daemon._send(one, bytes(64))
            assert daemon._receive(one, 32) == b"denied"
            # A valid proof copied from a different connection must not work.
            key = (root / "token").read_bytes()
            daemon._send(two, bytes(32) + daemon._mac(key, b"client" + c1 + bytes(32)))
            assert daemon._receive(two, 32) == b"denied"
        assert len((root / "audit.ndjson").read_bytes().splitlines()) == 1


def test_pinned_pages_and_project_allowlist(tmp_path):
    project = tmp_path / "project.json"
    project.write_text(json.dumps(dict(format=PROJECT_FORMAT, name="local", assembly="GRCh38", genes=["HBB"])))
    path = tmp_path / "panel"
    pin = build(path, synthetic=True)
    with running("--project", str(project), "--projection", str(path), "--expect", pin) as root:
        with pytest.raises(ValueError):
            daemon.request(root, "resources/read", {"uri": "bio://gene/TP53/record.json"})
        assert daemon.request(root, "resources/read", {"uri": "bio://gene/HBB/record.json"})["contents"]
        params = dict(offset=columnar_blocks.BLOCK - 4, length=10)
        result = daemon.request(root, "pages/read", params)
        assert result["projection_id"] == pin
        assert base64.b64decode(result["base64"]) == bytes(4) + b"\x01" * 6
        assert daemon.request(root, "pages/read", dict(offset=result["bytes"], length=1))["base64"] == ""
        for args in ({"offset": -1}, {"offset": True}, {"length": (1 << 20) + 1}, {"path": "other"}):
            with pytest.raises(ValueError):
                daemon.request(root, "pages/read", {**params, **args})
        with (path / "records.parquet").open("r+b") as f:
            f.write(b"!")
        with pytest.raises(ValueError):
            daemon.request(root, "pages/read", params)


def test_refuse_an_untrusted_or_unpinned_projection(tmp_path):
    panel = tmp_path / "files"
    build(panel, synthetic=True)
    for pin in (None, "", "0" * 64):
        with pytest.raises(ValueError):
            daemon.serve(tmp_path / "never", projection=panel, expect=pin)
    assert not (tmp_path / "never").exists()
    with pytest.raises(FileExistsError):
        daemon.serve(tmp_path)

def test_session_resource_ttl_never_renews_or_bypasses_audit(tmp_path, monkeypatch):
    now, reads = [0], []
    monkeypatch.setattr(daemon, "monotonic", lambda: now[0])

    def read(method, params, *args, **kwargs):
        reads.append(params["uri"])
        return {"ttlMs": 8000, "contents": [len(reads)]}

    monkeypatch.setattr(daemon.server, "handle", read)
    with ExitStack() as stack:
        svc = daemon._Service(tmp_path, stack, None, None, None)

        def call(uri="bio://gene/HBB/record.json"):
            data, stop = svc.handle(daemon._bytes({"method": "resources/read", "params": {"uri": uri}}))
            assert not stop
            return json.loads(data)["result"]

        assert call()["contents"] == [1]
        now[0] += 2
        assert call() == {"ttlMs": 3000, "contents": [1]}
        now[0] += 3
        assert call()["contents"] == [2]
        assert call("bio://about/status.json") != call("bio://about/status.json")
        svc.project = object()
        assert call() != call()
        svc.project = None
        for i in range(130):
            call(f"bio://gene/G{i}/record.json")
        assert len(svc.genes) == 128
        assert call()["contents"] == [137]
        events = [json.loads(r) for r in (tmp_path / "audit.ndjson").read_bytes().splitlines()]
        assert len(events) == 138 and [r["seq"] for r in events if r["cache_hit"]] == [2]
