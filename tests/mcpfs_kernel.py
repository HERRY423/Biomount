"""Linux kernel smoke test for a single offline mount. No fallback to a mock VFS.

MCPFS_FUSEFS=/path/to/mcpfs-fusefs python tests/mcpfs_kernel.py
The mcpfs helper must be next to the mount binary. Exit 77 means no usable FUSE.
"""

from contextlib import contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import time

from mcpfs_backing_fixture import build, columnar_blocks

ROOT = Path(__file__).resolve().parents[1]
CLI = [sys.executable, "-m", "biomount", "--mode", "offline"]


@contextmanager
def running(command, env, **kwargs):
    proc = subprocess.Popen(command, env=env, cwd=ROOT, stdin=subprocess.DEVNULL, **kwargs)
    try:
        yield proc
    finally:
        if proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()


def ready(proc, endpoint, mount=None):
    deadline = time.monotonic() + 20
    while proc.poll() is None:
        if endpoint.is_socket() and (mount is None or mount.is_mount()):
            return True
        if time.monotonic() >= deadline:
            raise TimeoutError(f"startup timed out waiting for {endpoint}")
        time.sleep(0.05)
    return False


@contextmanager
def mounted(command, env, diagnostic, mount, unmount):
    try:
        with running(command, env, stderr=diagnostic) as daemon:
            try:
                yield daemon
            finally:
                if mount.is_mount():
                    subprocess.run([unmount, "-u", "--", mount], check=True, timeout=15)
            if daemon.wait(timeout=15):
                raise RuntimeError(f"mount exited with status {daemon.returncode}")
    finally:
        # A disconnected FUSE mount can fail stat(). Detach only this test's
        # private mount before TemporaryDirectory tries to descend into it.
        with Path("/proc/self/mountinfo").open("rb") as info:
            if any(line.split()[4] == os.fsencode(mount) for line in info):
                subprocess.run([unmount, "-uz", "--", mount], check=True, timeout=15)


def check(mount, control, helper, env, projection, table):
    def call(*args):
        return subprocess.check_output(args, cwd=ROOT, env=env, timeout=15)

    assert stat.S_IMODE(control.stat().st_mode) == 0o600
    credential = control.with_suffix(".token").stat()
    assert stat.S_IMODE(credential.st_mode) == 0o600 and credential.st_size == 32
    journal = mount / ".session/readset.json"
    initial = json.loads(call("cat", journal))
    assert initial["resources"] == initial["tools"] == []

    record = mount / "bio/gene/HBB/record.json"
    data = call("busybox", "cat", record) if os.getenv("MCPFS_TEST_BUSYBOX") else call("cat", record)
    assert record.stat().st_size == len(data) > 0
    gene = json.loads(data)["gene"]
    assert gene["symbol"] == "HBB" and gene["entrez_id"] == 3043
    digest = sha256(data).hexdigest()
    assert os.getxattr(record, "user.bio.sha256") == digest.encode()
    assert os.getxattr(record, "user.bio.privacy_class") == b"private"
    assert os.getxattr(record, "user.bio.assembly") == b"GRCh38"

    # Synthetic bytes exercise authenticated cross-block reads, not Parquet decoding.
    local = mount / "local/records.parquet"
    assert os.getxattr(local, "user.bio.projection_id") == projection.encode()
    assert os.getxattr(local, "user.bio.merkle_root") == table["merkle_root"].encode()
    assert "user.bio.vrs_id" not in os.listxattr(local)
    sealed = bool(os.getenv("MCPFS_TEST_FSVERITY"))
    assert os.getxattr(local, "user.bio.io_mode") == (b"fs-verity" if sealed else b"direct")
    with local.open("rb", buffering=0) as stream:
        if sealed:
            import mmap
            with mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as mapping:
                assert mapping[columnar_blocks.BLOCK - 4:columnar_blocks.BLOCK + 6] == bytes(4) + b"\x01" * 6
                assert mapping[-37:] == b"x" * 37
            print("fs-verity mmap crossed two leaves and read the final partial block.")
        assert os.pread(stream.fileno(), 10, columnar_blocks.BLOCK - 4) == bytes(4) + b"\x01" * 6
        assert os.pread(stream.fileno(), 50, table["bytes"] - 37) == b"x" * 37

    args = b'{"gene":"HBB"}'
    reply = call(helper, "invoke", "--ctl-sock", control, "gene_lookup", args)
    result = json.loads(reply)
    assert result["symbol"] == "HBB" and result["entrez_id"] == 3043

    raw = call("cat", journal)
    assert b"HBB" not in raw and b"gene_lookup" not in raw and b"bio://" not in raw
    log = json.loads(raw)
    assert log["format"] == "biomount.observed.v1" and log["scope"] == "vfs_calls_only"
    assert not log["truncated"] and log["dropped_resources"] == log["dropped_tools"] == 0
    small, paged = log["resources"]
    assert small["scope"] == "vfs_bytes" and small["state"] == "byte_complete"
    assert small["sha256"] == digest and small["ranges"] == [[0, len(data)]]
    assert small["uri_sha256"] == sha256(b"bio://gene/HBB/record.json").hexdigest()
    assert paged["scope"] == "paged_bytes" and paged["state"] == "observed_partial"
    for start, stop in ((columnar_blocks.BLOCK - 4, columnar_blocks.BLOCK + 6),
                        (table["bytes"] - 37, table["bytes"])):
        assert any(a <= start < stop <= b for a, b in paged["ranges"])
    from biomount import capture
    events = mount / ".session/events.ndjson"
    assert journal.stat().st_size == len(raw)
    stream = call("cat", events)
    assert events.stat().st_size == len(stream) and capture._journal(stream) == log
    assert b"HBB" not in stream and b"gene_lookup" not in stream and b"bio://" not in stream
    assert paged["projection_id"] == projection and paged["size"] == table["bytes"]
    tool, = log["tools"]
    assert tool["status"] == "json" and tool["name_sha256"] == sha256(b"gene_lookup").hexdigest()
    assert tool["input_sha256"] == sha256(args).hexdigest()
    assert tool["output_sha256"] == sha256(reply.removesuffix(b"\n")).hexdigest()


def smoke():
    if not __debug__:
        raise SystemExit("Run without -O to enable the smoke test assertions.")
    unmount = shutil.which("fusermount3")
    if sys.platform != "linux" or not Path("/dev/fuse").is_char_device() or not unmount:
        print("Requires Linux, /dev/fuse and fusermount3.", file=sys.stderr)
        return 77
    binary = Path(os.environ.get("MCPFS_FUSEFS", ROOT / "rust/mcpfs/target/release/mcpfs-fusefs")).resolve()
    helper = binary.with_name("mcpfs")
    for exe in (binary, helper):
        if not exe.is_file() or not os.access(exe, os.X_OK):
            raise SystemExit(f"Missing executable {exe}")

    with tempfile.TemporaryDirectory(dir=os.getenv("MCPFS_TEST_FSVERITY") or "/tmp") as folder, tempfile.TemporaryFile() as diagnostic:
        work = Path(folder)
        mount, control, socket = work / "mnt", work / "ctl", work / "backing"
        env = {"HOME": folder, "PATH": os.environ["PATH"], "MCPFS_FUSEFS": str(binary),
               "BIOMOUNT_MODE": "offline", "BIOMOUNT_GENES": "HBB", "LC_ALL": "C"}
        local = work / "projection"
        projection = build(local, synthetic=True)
        if os.getenv("MCPFS_TEST_FSVERITY"):
            # This opt-in test seals only freshly created private fixture files.
            # Linux x86_64 FS_IOC_ENABLE_VERITY, version 1, SHA-256.
            import fcntl
            import struct
            for name in ("records.parquet", "records.merkle"):
                with (local / name).open("rb") as handle:
                    fcntl.ioctl(handle, 0x40806685, struct.pack("=III116x", 1, 1, 4096))
        table = json.loads((local / "manifest.json").read_bytes())["table"]
        serve = [*CLI, "backing", local, "--expect", projection, "--socket", socket]
        start = [*CLI, "mount", mount, "--dynamic", "--observe", "--ctl-sock", control,
                 "--backing-socket", socket, "--backing-expect", projection]
        with running(serve, env) as broker:
            if not ready(broker, socket):
                raise RuntimeError(f"backing exited early ({broker.returncode})")
            with mounted(start, env, diagnostic, mount, unmount) as daemon:
                if not ready(daemon, control, mount):
                    diagnostic.seek(0)
                    reason = diagnostic.read().decode(errors="replace")
                    print(reason, file=sys.stderr)
                    if "mounting FUSE filesystem" in reason and any(
                        msg in reason for msg in ("Operation not permitted", "Permission denied")
                    ):
                        raise SystemExit(77)
                    raise RuntimeError(f"mount exited early ({daemon.returncode})")
                if broker.wait(timeout=5) or socket.exists():
                    raise RuntimeError("One-shot descriptor broker did not close cleanly")
                check(mount, control, helper, env, projection, table)
            assert not control.exists() and not control.with_suffix(".token").exists()
    print("Kernel FUSE dynamic lookup, xattrs, paged backing, mounted control socket and readset passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(smoke())
