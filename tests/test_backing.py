"""Linux broker contract. Merkle reads and proof denial are also tested by mcpfs-vfs."""

import array
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import socket
import stat
import sys
import tempfile
import time

import pytest

from biomount import backing, columnar, columnar_blocks
from biomount.execution import digest
from biomount.projects import json_bytes


pytestmark = pytest.mark.skipif(sys.platform != "linux", reason="SCM_RIGHTS + SO_PEERCRED host bridge")


@pytest.fixture
def panel(tmp_path):
    root = tmp_path / "panel"
    root.mkdir()
    data = root / "records.parquet"
    # Only the projection envelope is exercised here. No Arrow dependency.
    data.write_bytes(b"PAR1" + b"z" * columnar_blocks.BLOCK + b"PAR1")
    table = columnar_blocks.build(data, root / "records.merkle")
    manifest = {"format": columnar.FORMAT, "source": {"release": "example"}, "dataset": columnar.CLINVAR,
                "assembly": "GRCh38", "table": {"rows": 1, **table}}
    manifest["projection_id"] = digest(manifest)
    (root / "manifest.json").write_bytes(json_bytes(manifest))
    return root, manifest["projection_id"]


@pytest.fixture
def endpoint():
    # Linux sockaddr_un has a 108-byte path limit, shorter than some CI paths.
    with tempfile.TemporaryDirectory(dir="/tmp") as temp:
        yield Path(temp) / "local.sock"


def client(endpoint):
    sock = socket.socket(socket.AF_UNIX, socket.SOCK_SEQPACKET)
    sock.settimeout(3)
    deadline = time.monotonic() + 3
    while True:
        try:
            sock.connect(str(endpoint))
            return sock
        except (FileNotFoundError, ConnectionRefusedError):
            if time.monotonic() >= deadline:
                sock.close()
                raise
            time.sleep(.01)


def test_transfer_exact_projection_and_read_only_fds(panel, endpoint):
    directory, pin = panel
    with ThreadPoolExecutor(1) as pool:
        done = pool.submit(backing.command, [str(directory), "--expect", pin, "--socket", str(endpoint), "--timeout", "5"])
        with client(endpoint) as conn:
            assert stat.S_IMODE(endpoint.stat().st_mode) == 0o600
            conn.sendall(pin.encode())
            payload, controls, _, _ = conn.recvmsg(65536, socket.CMSG_SPACE(8))
        assert done.result() == 0
    assert not endpoint.exists()
    (level, kind, data), = controls
    assert (level, kind) == (socket.SOL_SOCKET, socket.SCM_RIGHTS)
    fds = array.array("i")
    fds.frombytes(data)
    try:
        assert len(fds) == 2
        assert hashlib.sha256(payload).hexdigest() == pin
        expected = json.loads((directory / "manifest.json").read_bytes())
        expected.pop("projection_id")
        assert json.loads(payload) == expected
        assert os.fsencode(directory) not in payload
        for fd, name in zip(fds, ("records.parquet", "records.merkle")):
            assert os.path.samestat(os.fstat(fd), (directory / name).stat())
            with pytest.raises(OSError):
                os.write(fd, b"x")
    finally:
        for fd in fds:
            os.close(fd)


@pytest.mark.parametrize("message", [b"0" * 64, b"", b"oversized" * 128])
def test_receiver_must_request_exact_pin(panel, endpoint, message):
    directory, pin = panel
    with ThreadPoolExecutor(1) as pool:
        done = pool.submit(backing.serve, directory, endpoint, pin, 5)
        with client(endpoint) as conn:
            if message:
                conn.sendall(message)
            else:
                conn.shutdown(socket.SHUT_WR)
            data, controls, _, _ = conn.recvmsg(65536, socket.CMSG_SPACE(8))
            assert not data and not controls
        with pytest.raises(ValueError, match="pin mismatch"):
            done.result()
    assert not endpoint.exists()


def test_invalid_input_never_opens_endpoint(panel, endpoint):
    root, pin = panel
    with pytest.raises(ValueError, match="pinned"):
        backing.serve(root, endpoint, "a" * 64, 1)
    with pytest.raises(ValueError, match="lowercase"):
        backing.serve(root, endpoint, "", 1)
    with pytest.raises(ValueError, match="timeout"):
        backing.serve(root, endpoint, pin, 0)
    path = root / "manifest.json"
    manifest = json.loads(path.read_bytes())
    manifest["source"]["release"] = "replacement"
    path.write_bytes(json_bytes(manifest))
    with pytest.raises(ValueError, match="digest"):
        backing.serve(root, endpoint, pin, 1)
    manifest["format"] = columnar.LEGACY
    path.write_bytes(json_bytes(manifest))
    with pytest.raises(ValueError, match="pinned"):
        backing.serve(root, endpoint, pin, 1)
    path.unlink()
    os.mkfifo(path)
    with pytest.raises(ValueError, match="regular files"):
        backing.serve(root, endpoint, pin, 1)
    assert not endpoint.exists()


def test_broker_rejects_shared_directory_and_preserves_existing_path(panel, endpoint):
    root, pin = panel
    endpoint.parent.chmod(0o750)
    with pytest.raises(ValueError, match="0700"):
        backing.serve(root, endpoint, pin, 1)
    endpoint.parent.chmod(0o700)
    endpoint.write_bytes(b"existing")
    with pytest.raises(OSError):
        backing.serve(root, endpoint, pin, 1)
    assert endpoint.read_bytes() == b"existing"


@pytest.mark.parametrize("release", ["invalid\nrelease", "a" * 65536])
def test_broker_rejects_invalid_even_if_pinned(panel, endpoint, release):
    root, _ = panel
    path = root / "manifest.json"
    meta = json.loads(path.read_bytes())
    del meta["projection_id"]
    meta["source"]["release"] = release
    meta["projection_id"] = digest(meta)
    path.write_bytes(json_bytes(meta))
    with pytest.raises(ValueError, match="metadata"):
        backing.serve(root, endpoint, meta["projection_id"], 1)
    assert not endpoint.exists()


def test_broker_timeout_removes_socket(panel, endpoint):
    root, pin = panel
    with pytest.raises(socket.timeout):
        backing.serve(root, endpoint, pin, 1)
    assert not endpoint.exists()


@pytest.mark.parametrize("name", ["records.parquet", "records.merkle"])
def test_broker_refuses_wrong_sizes_and_links(panel, endpoint, name):
    root, pin = panel
    path = root / name
    good = path.read_bytes()
    path.write_bytes(good[:-1])
    with pytest.raises(ValueError, match="sizes"):
        backing.serve(root, endpoint, pin, 1)
    other = root.parent / "other"
    other.write_bytes(good)
    path.unlink()
    path.symlink_to(other)
    with pytest.raises(OSError):
        backing.serve(root, endpoint, pin, 1)
    assert not endpoint.exists()
