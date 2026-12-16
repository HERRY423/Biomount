"""Exercise the actual loopback-free daemon process and its bounded binary frames."""

import base64
from contextlib import closing, contextmanager, ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
import socket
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
def running(*options, probe=True):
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
            if probe:
                assert daemon.request(root, "ping") == {}
            yield root
            # A denied connection can still hold its slot until the worker exits.
            until = time.monotonic() + 5
            while True:
                try:
                    daemon.request(root, "shutdown")
                    break
                except BlockingIOError as exc:
                    if "daemon busy" not in str(exc) or time.monotonic() >= until:
                        raise
                    time.sleep(0.01)
            assert proc.wait(timeout=10) == 0
            assert not (root / "token").exists() and not (root / "rpc.sock").exists()
            assert (root / "audit.ndjson").is_file()
        finally:
            if proc.poll() is None:
                proc.terminate()
                proc.wait(timeout=10)
            proc.stdout.close()
            proc.stderr.close()


def check_private_windows_file(root):
    # Never change a real session secret. Loosen a new empty file.
    import ctypes as ct
    probe = root / "permission-test"
    with daemon._new_file(probe):
        daemon._private(probe)
    with pytest.raises(FileExistsError):
        daemon._new_file(probe)
    daemon._private(probe)
    security = ct.windll.advapi32
    desc = ct.c_void_p()
    assert security.ConvertStringSecurityDescriptorToSecurityDescriptorW(
        "D:P(A;;FR;;;WD)(A;;FA;;;OW)", 1, ct.byref(desc), None)
    try:
        assert security.SetFileSecurityW(str(probe), ct.c_ulong(0x80000004), desc)
    finally:
        ct.windll.kernel32.LocalFree(desc)
    with pytest.raises(PermissionError, match="unexpected session ACL"):
        daemon._private(probe)


def test_mcp_and_log_are_bound_to_a_local_session():
    with running() as root:
        key = (root / "token").read_bytes()
        if daemon.WINDOWS:
            check_private_windows_file(root)
        else:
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


@pytest.mark.parametrize("options", [()] if daemon.WINDOWS else [(), ("--multiplex",)])
def test_private_endpoint_auth_and_explicit_backpressure(options):
    # The published token already signals a listening endpoint. A preliminary
    # ping would compete for one of the two slots while its worker unwinds.
    with running("--clients", "2", *options, probe=False) as root:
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
        assert (root / "audit.ndjson").read_bytes() == b""


def test_channel_reuses_authentication_but_checks_and_audits_each_call(monkeypatch):
    from concurrent.futures import ThreadPoolExecutor

    with running() as root:
        with daemon.channel(root) as call:
            with ThreadPoolExecutor(1) as pool, pytest.raises(RuntimeError, match="owner"):
                pool.submit(call, "ping").result()
            with pytest.raises(ValueError, match="oversized"):
                call("ping", {"data": "x" * daemon.REQUEST})
            with pytest.raises(ValueError, match="invalid request"):
                call("resources/read", {"uri": "file:///etc/passwd"})
            assert call("ping") == {}
            assert call("resources/list")["resources"]
        with pytest.raises(RuntimeError, match="expired"):
            call("ping")
        rows = list(map(json.loads, (root / "audit.ndjson").read_bytes().splitlines()))
        assert [r["seq"] for r in rows] == [1, 2, 3, 4]
        assert [r["status"] for r in rows] == ["ok", "error", "ok", "ok"]
        with monkeypatch.context() as local:
            local.setattr(daemon, "MAX_CALLS", 1)
            with daemon.channel(root) as call:
                assert call("ping") == {}
                with pytest.raises(RuntimeError, match="expired"):
                    call("ping")


def test_ambiguous_outcome_closes_channel_without_retry(monkeypatch):
    with running() as root:
        with daemon.channel(root) as call, monkeypatch.context() as local:
            def interrupted(*args, **kwargs):
                raise TimeoutError("outcome unknown")
            local.setattr(daemon, "_receive", interrupted)
            with pytest.raises(TimeoutError):
                call("ping")
            with pytest.raises(RuntimeError, match="expired"):
                call("ping")


@pytest.mark.parametrize("options", [()] if daemon.WINDOWS else [(), ("--multiplex",)])
def test_pinned_pages_and_project_allowlist(tmp_path, options):
    project = tmp_path / "project.json"
    project.write_text(json.dumps(dict(format=PROJECT_FORMAT, name="local", assembly="GRCh38", genes=["HBB"])))
    path = tmp_path / "panel"
    pin = build(path, synthetic=True)
    with running("--project", str(project), "--projection", str(path), "--expect", pin, *options) as root:
        with pytest.raises(ValueError):
            daemon.request(root, "resources/read", {"uri": "bio://gene/TP53/record.json"})
        assert daemon.request(root, "resources/read", {"uri": "bio://gene/HBB/record.json"})["contents"]
        params = dict(offset=columnar_blocks.BLOCK - 4, length=10)
        result = daemon.request(root, "pages/read", params)
        assert result["projection_id"] == pin
        assert base64.b64decode(result["base64"]) == bytes(4) + b"\x01" * 6
        assert daemon.request(root, "pages/read", params) == result
        assert daemon.request(root, "pages/read", dict(offset=result["bytes"], length=1))["base64"] == ""
        for args in ({"offset": -1}, {"offset": True}, {"length": (1 << 20) + 1}, {"path": "other"}):
            with pytest.raises(ValueError):
                daemon.request(root, "pages/read", {**params, **args})
        with (path / "records.parquet").open("r+b") as f:
            f.write(b"!")
        with pytest.raises(ValueError):
            daemon.request(root, "pages/read", params)


def test_warm_pages_reuse_hashes_but_never_mask_modified_bytes(tmp_path, monkeypatch):
    path = tmp_path / "panel"
    pin = build(path, synthetic=True)
    hashes = []
    digest = columnar_blocks._digest

    def count(tag, data):
        hashes.append(tag)
        return digest(tag, data)

    monkeypatch.setattr(columnar_blocks, "_digest", count)
    with ExitStack() as stack:
        pages = daemon._Pages(stack, path, pin)
        params = dict(offset=columnar_blocks.BLOCK - 4, length=10)
        expected = pages.read(params)
        assert hashes == [b"\x01", b"\x01", b"\x00", b"\x00"]
        hashes.clear()
        assert pages.read(params) == expected and hashes == []
        assert pages.reader.data_bytes == 4 * columnar_blocks.BLOCK
        # Even an unreturned byte in a touched leaf must match the pinned proof.
        for name in ("records.parquet", "records.merkle"):
            file = path / name
            original = file.stat()
            with file.open("r+b", buffering=0) as f:
                byte = f.read(1)
                f.seek(0)
                f.write(bytes([byte[0] ^ 1]))
            os.utime(file, ns=(original.st_atime_ns, original.st_mtime_ns))
            with pytest.raises(ValueError, match="digest mismatch"):
                pages.read(params)
            with file.open("r+b", buffering=0) as f:
                f.write(byte)
            assert pages.read(params) == expected
        for i in range(80):
            pages.read(dict(offset=i * columnar_blocks.BLOCK, length=1))
        assert len(pages.reader._cache) == 64
        hashes.clear()
        assert pages.read(params) == expected and hashes == [b"\x00", b"\x00"]
        if os.name != "nt":
            # Removing a path must never switch an active session to new files.
            for name in ("records.parquet", "records.merkle"):
                (path / name).unlink()
                (path / name).write_bytes(b"replacement")
            unseen = pages.read(dict(offset=256 * columnar_blocks.BLOCK, length=5))
            assert base64.b64decode(unseen["base64"]) == b"\x05" * 5
    assert pages.reader.closed and not pages.reader._cache
    with pytest.raises(ValueError, match="closed"):
        pages.read(params)


@pytest.mark.parametrize("fallback", [False, True])
def test_concurrent_page_reads_have_independent_offsets(tmp_path, monkeypatch, fallback):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier
    from types import SimpleNamespace

    path = tmp_path / "panel"
    pin = build(path, synthetic=True)
    with ExitStack() as stack:
        pages = daemon._Pages(stack, path, pin)
        if fallback:
            monkeypatch.setattr(columnar_blocks, "os", SimpleNamespace())
        # All workers must enter positional reads before any worker finishes.
        barrier = Barrier(8, timeout=10)
        fetch = pages.reader._fetch

        def overlap(stream, offset, length):
            if stream is pages.reader._data:
                barrier.wait()
            return fetch(stream, offset, length)

        monkeypatch.setattr(pages.reader, "_fetch", overlap)

        def check(block):
            data = pages.read(dict(offset=block * columnar_blocks.BLOCK - 3, length=9))
            assert data["projection_id"] == pin
            assert base64.b64decode(data["base64"]) == bytes([(block - 1) % 251]) * 3 + bytes([block % 251]) * 6

        with ThreadPoolExecutor(8) as pool:
            list(pool.map(check, [1, 2, 127, 128, 129, 130, 255, 256] * 4))
        assert pages.reader.tell() == 0


def test_refuse_an_untrusted_or_unpinned_projection(tmp_path):
    panel = tmp_path / "files"
    build(panel, synthetic=True)
    for pin in (None, "", "0" * 64):
        with pytest.raises(ValueError):
            daemon.serve(tmp_path / "never", projection=panel, expect=pin)
    assert not (tmp_path / "never").exists()
    with pytest.raises(FileExistsError):
        daemon.serve(tmp_path)


def test_multiplex_refuses_named_pipes_before_creating_session(tmp_path, monkeypatch):
    monkeypatch.setattr(daemon, "WINDOWS", True)
    with pytest.raises(ValueError, match="Unix stream sockets"):
        daemon.serve(tmp_path / "unused", multiplex=True)
    assert not (tmp_path / "unused").exists()


@pytest.mark.skipif(daemon.WINDOWS, reason="Unix sockets only")
def test_multiplex_malformed_and_idle_peers_are_isolated():
    with ExitStack() as peers:
        with running("--multiplex", probe=False) as root:
            key = (root / "token").read_bytes()

            def peer():
                conn = peers.enter_context(closing(daemon._connect(daemon._address(root, key))))
                challenge = daemon._receive(conn, 32)
                nonce = bytes(32)
                daemon._send(conn, nonce + daemon._mac(key, b"client" + challenge + nonce))
                assert daemon._receive(conn, 32) == daemon._mac(key, b"server" + challenge + nonce)
                return conn

            idle, invalid, over = peer(), peer(), peer()
            idle.sendall(b"\x00\x00\x00\x08{")  # Never finish the first frame.
            over.sendall((daemon.REQUEST + 1).to_bytes(4, "big"))
            with pytest.raises(EOFError):
                daemon._receive(over, 100)
            daemon._send(invalid, b'{"method":"shutdown","method":"ping","params":{}}')
            assert "error" in json.loads(daemon._receive(invalid, 256))
            assert daemon.request(root, "ping") == {}
            rows = list(map(json.loads, (root / "audit.ndjson").read_bytes().splitlines()))
            assert [(r["seq"], r["method"], r["status"]) for r in rows] == [
                (1, "invalid", "error"), (2, "ping", "ok")]
        # Shutdown releases even readers still waiting for a partial body.
        assert idle.recv(1) == invalid.recv(1) == b""


@pytest.mark.skipif(daemon.WINDOWS, reason="Unix sockets only")
def test_multiplex_slow_dispatch_finishes_during_shutdown(monkeypatch):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Event

    started, release = Event(), Event()
    def handle(method, *args, **kwargs):
        if method == "resources/list":
            started.set()
            assert release.wait(10)
            return {"resources": []}
        assert method == "ping"
        return {}

    monkeypatch.setattr(daemon.server, "handle", handle)
    with ExitStack() as stack:
        root = Path(stack.enter_context(tempfile.TemporaryDirectory())).resolve() / "s"
        daemon._protect(root)
        svc = daemon._Service(root, stack, None, None, None)
        sock = stack.enter_context(socket.socket(socket.AF_UNIX, socket.SOCK_STREAM))
        sock.bind(svc.address)
        sock.listen(8)
        with daemon._new_file(root / "token") as f:
            os.fchmod(f.fileno(), 0o600)
            f.write(svc.key)
        pool = stack.enter_context(ThreadPoolExecutor(4))
        server = pool.submit(daemon._multiplex, svc, sock, pool, 8)
        delayed = pool.submit(daemon.request, root, "resources/list")
        try:
            assert started.wait(3)
            assert daemon.request(root, "ping") == {}
            assert daemon.request(root, "shutdown") == {}
            assert svc.stop.wait(1) and not delayed.done()
        finally:
            release.set()
            if not svc.stop.is_set():
                svc.stop.set()
                with closing(daemon._connect(svc.address)):
                    pass  # Wake the listener if the test failed before shutdown.
        assert delayed.result(timeout=3) == {"resources": []}
        server.result(timeout=3)
        rows = list(map(json.loads, (root / "audit.ndjson").read_bytes().splitlines()))
        assert [(r["seq"], r["method"]) for r in rows] == [(1, "ping"), (2, "shutdown"), (3, "resources/list")]


def test_session_resource_ttl_never_renews_or_bypasses_audit(tmp_path, monkeypatch):
    now, reads = [0], []
    monkeypatch.setattr(daemon, "monotonic", lambda: now[0])

    def read(method, params, *args, **kwargs):
        reads.append(params["uri"])
        return {"ttlMs": 8000, "contents": [len(reads)]}

    monkeypatch.setattr(daemon.server, "handle", read)
    root = tmp_path / "session"
    daemon._protect(root)
    with ExitStack() as stack:
        svc = daemon._Service(root, stack, None, None, None)

        def call(uri="bio://gene/HBB/record.json"):
            data, stop = svc.handle(daemon._bytes({"method": "resources/read", "params": {"uri": uri}}))
            assert not stop
            return json.loads(data)["result"]

        assert call() == {"ttlMs": 5000, "contents": [1]}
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
        events = [json.loads(r) for r in (root / "audit.ndjson").read_bytes().splitlines()]
        assert len(events) == 138 and [r["seq"] for r in events if r["cache_hit"]] == [2]
    assert not svc.genes


@pytest.mark.parametrize("fail_first", [False, True])
def test_concurrent_gene_reads_share_only_success_in_one_session(tmp_path, monkeypatch, fail_first):
    from concurrent.futures import ThreadPoolExecutor
    from threading import Barrier, Event

    target, other = "bio://gene/HBB/record.json", "bio://gene/APP/record.json"
    started, release = Event(), Event()
    waiting = Barrier(8, timeout=5)
    reads = []

    def read(method, params, *args, **kwargs):
        reads.append(params["uri"])
        n = len(reads)
        if n == 1:
            started.set()
            assert release.wait(10)
            if fail_first:
                raise ValueError("failed first read")
        return {"ttlMs": 1000, "contents": [n]}

    def call(svc, uri=target):
        reply, _ = svc.handle(daemon._bytes({"method": "resources/read", "params": {"uri": uri}}))
        return json.loads(reply)

    monkeypatch.setattr(daemon.server, "handle", read)
    monkeypatch.setattr(daemon, "monotonic", lambda: 1)
    with ExitStack() as stack:
        first, second = tmp_path / "first", tmp_path / "second"
        for root in (first, second):
            daemon._protect(root)
        svc = daemon._Service(first, stack, None, None, None)
        separate = daemon._Service(second, stack, None, None, None)
        pool = stack.enter_context(ThreadPoolExecutor(9))
        leader = pool.submit(call, svc)
        try:
            assert started.wait(5)
            pending = svc.loading[target]
            wait = pending.wait

            def observe_wait():
                waiting.wait()
                assert wait(10)

            monkeypatch.setattr(pending, "wait", observe_wait)
            followers = [pool.submit(call, svc) for _ in range(7)]
            waiting.wait()
            assert pool.submit(call, svc, other).result(timeout=5)["result"]["contents"] == [2]
            assert pool.submit(call, separate).result(timeout=5)["result"]["contents"] == [3]
        finally:
            release.set()
        if fail_first:
            assert "error" in leader.result()
        else:
            assert leader.result()["result"]["contents"] == [1]
        assert all(f.result(timeout=5)["result"]["contents"] == [4 if fail_first else 1] for f in followers)
        assert reads == [target, other, target] + ([target] if fail_first else [])
        assert not svc.loading
        log = (first / "audit.ndjson").read_bytes()
        assert b"bio://" not in log
        rows = list(map(json.loads, log.splitlines()))
        assert len(rows) == 9 and sum(r["cache_hit"] for r in rows) == 7 - int(fail_first)
        assert sum(r["status"] == "error" for r in rows) == int(fail_first)
