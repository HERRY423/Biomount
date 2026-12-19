"""Offline Unix socket integration, abuse checks and indicative warm-call timings."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import json
import math
import os
from pathlib import Path
import socket
import stat
import statistics
import struct
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
TOOL = "gene_lookup"
BODY = b'{"gene":"HBB"}'


def slow_stdio():
    assert not {"MCPFS_CTL_SOCK", "MCPFS_OBSERVE"}.intersection(os.environ)
    sys.path.insert(0, str(ROOT))
    from biomount import server

    def slow(*_):
        time.sleep(5.5)
        return {"content": [{"type": "text", "text": "late"}]}

    with patch.object(server, "_call_tool", slow):
        server.serve_stdio()


@contextmanager
def running(command, endpoint, env):
    daemon = subprocess.Popen(command, cwd=ROOT, env=env)
    try:
        deadline = time.monotonic() + 15
        while not (endpoint.is_socket() and stat.S_IMODE(endpoint.stat().st_mode) == 0o600):
            assert daemon.poll() is None and time.monotonic() < deadline, "control daemon did not start"
            time.sleep(0.01)
        yield
    finally:
        daemon.terminate()
        try:
            daemon.wait(timeout=10)
        except subprocess.TimeoutExpired:
            daemon.kill()
            daemon.wait()
            raise
    assert daemon.returncode == 0 and not endpoint.exists()
    assert not endpoint.with_suffix(".token").exists()


def frame(tool=TOOL.encode(), body=BODY):
    return struct.pack("!HI", len(tool), len(body)) + tool + body


def exchange(endpoint, payload):
    with socket.socket(socket.AF_UNIX) as conn:
        conn.settimeout(6)
        conn.connect(str(endpoint))
        data = bytearray()
        assert conn.recv(1) == b"\xa1"
        conn.sendall(endpoint.with_suffix(".token").read_bytes())
        assert conn.recv(1) == b"\xa1"
        try:
            conn.sendall(payload)
            conn.shutdown(socket.SHUT_WR)
            while chunk := conn.recv(4096):
                data.extend(chunk)
        except (ConnectionResetError, BrokenPipeError):
            pass  # Invalid frames may be rejected with unread bytes.
        return data


def check_hbb(body):
    record = json.loads(body)
    assert record["symbol"] == "HBB" and record["entrez_id"] == 3043


def measure(label, call, n=31):
    samples = []
    for _ in range(n):
        start = time.perf_counter_ns()
        body = call()
        samples.append((time.perf_counter_ns() - start) / 1e6)
        check_hbb(body)
    p95 = sorted(samples)[math.ceil(0.95 * n) - 1]
    print(f"{label} n={n} median_ms={statistics.median(samples):.3f} p95_ms={p95:.3f}")


def run(binary):
    with tempfile.TemporaryDirectory(dir="/tmp") as work:
        env = {"HOME": work, "PATH": os.environ["PATH"], "BIOMOUNT_MODE": "offline", "BIOMOUNT_GENES": "HBB"}
        endpoint = Path(work) / "ctl"
        listen = [binary, "serve", "--ctl-sock", endpoint]
        serve = [*listen, "--catalog-budget-mib", "64", "--max-nodes", "262144", "--initialize-first",
                 "--", sys.executable, "-m", "biomount", "--mode", "offline", "serve", "--classic"]
        invoke = [binary, "invoke", "--ctl-sock", endpoint, TOOL]

        def cli(command, *, success=True, data=None, extra=None):
            result = subprocess.run(command, env={**env, **(extra or {})}, cwd=ROOT, timeout=10,
                                    input=data, capture_output=True)
            assert result.returncode == (0 if success else 1), result.stderr
            return result.stdout

        Path(work).chmod(0o755)
        cli(serve, success=False)
        Path(work).chmod(0o700)
        endpoint.write_text("keep")
        cli(serve, success=False)
        assert endpoint.read_text() == "keep"
        endpoint.unlink()
        cli([*listen, "--fast-fail-s", "0", "--", "false"], success=False)

        token = endpoint.with_suffix(".token")
        token.write_bytes(os.urandom(32))
        token.chmod(0o600)
        old = token.read_bytes()
        cli(serve, success=False)
        assert token.read_bytes() == old and not endpoint.exists()

        # A same-UID server can still be buggy. Refuse invalid status, oversized or short replies.
        with socket.socket(socket.AF_UNIX) as peer, ThreadPoolExecutor(max_workers=1) as pool:
            peer.settimeout(5)
            peer.bind(str(endpoint))
            endpoint.chmod(0o600)
            peer.listen()
            for bad in (struct.pack("!BI", 99, 0), struct.pack("!BI", 1, 2**24 + 1),
                        struct.pack("!BI", 1, 13) + b"{}"):
                response = pool.submit(cli, [*invoke, BODY], success=False)
                with peer.accept()[0] as conn:
                    conn.settimeout(5)
                    conn.sendall(b"\xa1")
                    assert conn.recv(32, socket.MSG_WAITALL) == old
                    conn.sendall(b"\xa1")
                    with conn.makefile("rb") as request:
                        assert request.read() == frame()
                    conn.sendall(bad)
                assert response.result() == b""
        endpoint.unlink()

        token.unlink()
        with running(serve, endpoint, env):
            assert stat.S_IMODE(token.stat().st_mode) == 0o600 and len(token.read_bytes()) == 32
            actual = token.read_bytes()
            assert actual != old
            token.chmod(0o640)
            cli([*invoke, BODY], success=False)
            token.chmod(0o600)
            with socket.socket(socket.AF_UNIX) as stale:
                stale.settimeout(2)
                stale.connect(str(endpoint))
                assert stale.recv(1) == b"\xa1"
                stale.sendall(old)
                assert stale.recv(1) == b"\xa3"
            clients = []
            try:
                for _ in range(8):
                    conn = socket.socket(socket.AF_UNIX)
                    clients.append(conn)
                    conn.settimeout(2)
                    conn.connect(str(endpoint))
                    assert conn.recv(1) == b"\xa1"
                with socket.socket(socket.AF_UNIX) as ninth:
                    ninth.settimeout(2)
                    ninth.connect(str(endpoint))
                    assert ninth.recv(1) == b"\xa2"
                rejected = subprocess.run([*invoke, BODY], env=env, capture_output=True, timeout=3)
                assert rejected.returncode == 1 and b"busy" in rejected.stderr
                print("Authentication, rotation, permission and explicit busy checks passed.")
            finally:
                for conn in clients:
                    conn.close()
            check_hbb(cli([*invoke, "--pretty", "-"], data=BODY))
            assert json.loads(cli([*invoke, "{}"], success=False))["isError"]
            unknown = cli([*invoke[:-1], "unknown_tool", "{}"], success=False)
            assert json.loads(unknown)["error"]["message"] == "unknown tool"
            cli([*invoke, "-"], data=b'{"k":"' + b"x" * 2**20 + b'"}', success=False)
            opt_in = {"MCPFS_CTL_SOCK": str(endpoint)}
            check_hbb(cli([binary, "invoke", "tools/gene_lookup", "--fields", "gene", "string", "HBB"],
                          extra=opt_in))
            cli([binary, "invoke", "resources/gene_lookup", BODY], success=False, extra=opt_in)
            alias = Path(work) / "link"
            alias.symlink_to(endpoint)
            cli([binary, "invoke", "--ctl-sock", alias, TOOL, BODY], success=False)
            endpoint.chmod(0o660)
            cli([*invoke, BODY], success=False)
            endpoint.chmod(0o600)
            for payload in (frame(b"../gene_lookup"), frame(body=b"[]"), frame(body=b"null"),
                            frame() + b"x", frame()[:-1], struct.pack("!HI", 1, 2**20 + 1)):
                assert not exchange(endpoint, payload)

            def raw_call():
                data = exchange(endpoint, frame())
                status, length = struct.unpack_from("!BI", data)
                assert status == 1 and length == len(data) - 5
                return data[5:]

            with ThreadPoolExecutor(max_workers=4) as pool:
                for reply in pool.map(lambda _: raw_call(), range(12)):
                    check_hbb(reply)
            measure("socket", raw_call)
            measure("invoke", lambda: cli([*invoke, BODY]))
            cold = [sys.executable, "-m", "biomount", "--mode", "offline", "call", TOOL, "--gene", "HBB"]
            measure("python_cli", lambda: cli(cold), n=11)

        slow = ["--initialize-first", "--", sys.executable, __file__, "--slow"]
        # With no explicit limits, progress keeps the call alive past five seconds.
        private = {"MCPFS_CTL_SOCK": str(endpoint), "MCPFS_OBSERVE": "1"}
        with running([*listen, *slow], endpoint, {**env, **private}):
            assert token.read_bytes() != actual
            start = time.perf_counter()
            assert cli([*invoke, BODY]) == b"late"
            print(f"progress_s={time.perf_counter() - start:.3f}")
        cli([*listen, *slow], success=False, extra={"MCPFS_REQUEST_MAX_MS": "bad"})
        with running([*listen, "--fast-fail-s", "4", *slow], endpoint,
                     {**env, "MCPFS_REQUEST_IDLE_MS": "5000", "MCPFS_REQUEST_MAX_MS": "30000"}):
            start = time.perf_counter()
            response = cli([*invoke, BODY], success=False)
            elapsed = time.perf_counter() - start
            assert "error" in json.loads(response) and 3.75 <= elapsed < 5.5, (response, elapsed)
            print(f"fast_fail_s={elapsed:.3f}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--slow"]:
        slow_stdio()
    elif len(sys.argv) == 2:
        run(Path(sys.argv[1]).resolve())
    else:
        raise SystemExit("usage: python tests/mcpfs_control.py PATH_TO_MCPFS")
