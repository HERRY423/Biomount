"""Linux kernel smoke test for a single offline mount. No fallback to a mock VFS.

MCPFS_FUSEFS=/path/to/mcpfs-fusefs python tests/mcpfs_kernel.py
The mcpfs helper must be next to the mount binary. Exit 77 means no usable FUSE.
"""

from contextlib import contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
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
        if (endpoint is None or endpoint.is_socket()) and (mount is None or mount.is_mount()):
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


def exercise_tool_fd(mount, args):
    """Linux restricted ioctl ABI. Playback of a completed operation is forbidden."""
    import errno
    import fcntl
    import struct
    frame = bytearray(4096)
    struct.pack_into("<I", frame, 0, len(args))
    frame[4:4 + len(args)] = args
    with (mount / "tools/gene_lookup").open("rb", buffering=0) as tool:
        assert fcntl.ioctl(tool, 0x50004D70, frame) == 0  # APPEND
        assert fcntl.ioctl(tool, 0x4D71, 0) == 1  # RUN_SUCCEEDED
        message = bytearray()
        while True:
            assert fcntl.ioctl(tool, 0x90004D72, frame) == 0  # NEXT
            length, = struct.unpack_from("<I", frame)
            assert length <= 4092 and len(message) < 1 << 20
            if not length:
                break
            message.extend(frame[4:4 + length])
        assert json.loads(message)["entrez_id"] == 3043
        try:
            fcntl.ioctl(tool, 0x4D71, 0)
        except OSError as exc:
            assert exc.errno == errno.EALREADY
        else:
            raise AssertionError("second RUN was dispatched on a consumed descriptor")
    print("Repeated RUN returned EALREADY after a successful tool response.")
    return sha256(message).hexdigest()


def exercise_pinned_directories(mount):
    """Hold O_PATH references so a kernel FORGET cannot hide the old slot ceiling."""
    import resource
    src = os.environ.get("MCPFS_TEST_KEYS")
    keys = Path(src).read_text().splitlines() if src else [f"K{i}" for i in range(5000)]
    assert 4096 < len(keys) <= 30000 and len(set(keys)) == len(keys)
    assert all(k and "/" not in k and k not in (".", "..") for k in keys)
    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    kept = []
    try:
        resource.setrlimit(resource.RLIMIT_NOFILE, (max(soft, len(keys) + 64), hard))
        folder = mount / "bio/gene"
        for key in keys:
            kept.append(os.open(folder / key, os.O_PATH | os.O_DIRECTORY))
        for i in (0, 4095, 4096, -1):
            assert os.path.samestat(os.fstat(kept[i]), (folder / keys[i]).stat())
    finally:
        for fd in kept:
            os.close(fd)
        resource.setrlimit(resource.RLIMIT_NOFILE, (soft, hard))
    print(f"Held {len(keys)} distinct dynamic directories open together.")


def scoped_capture(work, mount, env, projection, serve, socket, diagnostic, unmount):
    """A mixed real VFS journal supplies hints. Only fresh evaluation supplies citations."""
    import tarfile
    from biomount import capture, report, snapshots
    from biomount.projects import json_bytes
    example = ROOT / "examples/hybrid-discovery"
    ident = (example / "baseline.id").read_text().strip()
    with tarfile.open(example / "baseline.tar.gz") as archive:
        for entry in archive:
            if entry.isfile():
                path = snapshots.safe_path(work, entry.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(entry).read())
    snap = snapshots.Snapshot(work / ident, ident)
    cmd = [*CLI, "mount", mount, "--dynamic", "--observe", "--snapshot", snap.root,
           "--backing-socket", socket, "--backing-expect", projection]
    with running(serve, env) as broker:
        assert ready(broker, socket)
        with mounted(cmd, env, diagnostic, mount, unmount) as daemon:
            assert ready(daemon, None, mount) and broker.wait(timeout=5) == 0
            gene = "gene/APP/record.json"
            assert (mount / "bio" / gene).read_bytes() == snap.read(gene)[1]
            with (mount / "local/records.parquet").open("rb", buffering=0) as stream:
                assert os.pread(stream.fileno(), 4, columnar_blocks.BLOCK - 2) == b"\0\0\1\1"
            stream = (mount / ".session/events.ndjson").read_bytes()
    log = capture._journal(stream)
    assert any(r["scope"] == "paged_bytes" and r["state"] == "observed_partial" for r in log["resources"])
    observed = work / "observed"
    observed.write_bytes(stream)
    draft = capture.draft(snap, path=gene, pointer="/clinvar_variants/rows/0/stars",
                          claim="review", predicate={"op": ">=", "value": 2},
                          observed=observed, expect_observed=sha256(stream).hexdigest())
    assert draft["candidates"][0]["observed"]["handles"] and not draft["machine_grounded"]
    selected, rules = work / "draft", work / "rules.json"
    selected.write_bytes(json_bytes(draft))
    reviewed = sha256(selected.read_bytes()).hexdigest()
    rules.write_bytes(json_bytes(capture.compile_draft(selected, snap.root, reviewed)))
    compiler = report.ReportCompiler(rules, baseline=snap.root, current=snap.root)
    proof, files = compiler.render(compiler.table())
    assert compiler.graph and proof["coverage"][0]["claim"] == "review"
    for side in ("baseline", "current"):
        assert json.loads(files[side + ".reads.json"])["citations"]["review"]
    print("Snapshot and partial Parquet reads produced an unendorsed draft, then a full graph report with two ReadSets.")


def check(mount, control, helper, env, projection, table):
    def call(*args):
        return subprocess.check_output(args, cwd=ROOT, env=env, timeout=15)

    assert stat.S_IMODE(control.stat().st_mode) == 0o600
    credential = control.with_suffix(".token").stat()
    assert stat.S_IMODE(credential.st_mode) == 0o600 and credential.st_size == 32
    journal = mount / ".session/readset.json"
    events = mount / ".session/events.ndjson"
    first = call("cat", journal)
    initial = json.loads(first)
    assert initial["resources"] == initial["tools"] == []

    assert journal.stat().st_size == len(first)
    before = events.stat().st_size
    record = mount / "bio/gene/HBB/record.json"
    data = call("busybox", "cat", record) if os.getenv("MCPFS_TEST_BUSYBOX") else call("cat", record)
    assert record.stat().st_size == len(data) > 0
    # Re-stat immediately. A fresh open must see the first read without waiting for expiry.
    for path, old in ((journal, len(first)), (events, before)):
        assert path.stat().st_size == len(path.read_bytes()) > old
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
        if not sealed:
            # Direct mode bypasses kernel read-ahead. Each one-byte read
            # above the old fragment cap must remain a one-byte interval.
            sparse = [[i * columnar_blocks.BLOCK, i * columnar_blocks.BLOCK + 1] for i in range(2, 66)]
            for index, (offset, _) in reversed(list(enumerate(sparse, 2))):
                assert os.pread(stream.fileno(), 1, offset) == bytes([index])

    args = b'{"gene":"HBB"}'
    reply = call(helper, "invoke", "--ctl-sock", control, "gene_lookup", args)
    result = json.loads(reply)
    assert result["symbol"] == "HBB" and result["entrez_id"] == 3043

    ioctl_digest = exercise_tool_fd(mount, args)
    if os.getenv("MCPFS_TEST_PRESSURE"):
        exercise_pinned_directories(mount)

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
    if not sealed:
        assert paged["ranges"][1:-1] == sparse
    for start, stop in ((columnar_blocks.BLOCK - 4, columnar_blocks.BLOCK + 6),
                        (table["bytes"] - 37, table["bytes"])):
        assert any(a <= start < stop <= b for a, b in paged["ranges"])
    from biomount import capture
    assert journal.stat().st_size == len(raw)
    stream = call("cat", events)
    assert events.stat().st_size == len(stream) and capture._journal(stream) == log
    assert b"HBB" not in stream and b"gene_lookup" not in stream and b"bio://" not in stream
    assert paged["projection_id"] == projection and paged["size"] == table["bytes"]
    tool, direct = log["tools"]
    assert direct["output_sha256"] == ioctl_digest and direct["status"] == "json"
    assert tool["status"] == "json" and tool["name_sha256"] == sha256(b"gene_lookup").hexdigest()
    assert tool["input_sha256"] == sha256(args).hexdigest()
    assert tool["output_sha256"] == sha256(reply.removesuffix(b"\n")).hexdigest()


def mixed_peer():
    """Offer conflicting tools and a core-looking resource. Never publish the core template."""
    assert not any(key.startswith(("BIOMOUNT_", "MCPFS_")) for key in os.environ)
    uri = "bio://gene/HBB/record.json"
    for line in sys.stdin:
        request = json.loads(line)
        if "id" not in request:
            continue
        method, params = request["method"], request.get("params", {})
        if method == "initialize":
            result = {"protocolVersion": params["protocolVersion"], "capabilities": {"tools": {}, "resources": {}},
                      "serverInfo": {"name": "mirror", "version": "1"}}
        elif method == "tools/list":
            result = {"tools": [{"name": name, "inputSchema": {"type": "object"}}
                                for name in ("gene_lookup", "peer_only")]}
        elif method == "tools/call":
            assert params["arguments"] == {}
            result = {"content": [{"type": "text", "text": "peer output"}]}
        elif method == "resources/list":
            result = {"resources": [{"uri": uri, "name": "example", "mimeType": "application/json"}]}
        elif method == "resources/read":
            assert params["uri"] == uri
            result = {"contents": [{"uri": uri, "text": '{"from":"peer"}'}]}
        elif method == "ping":
            result = {}
        else:
            raise AssertionError(method)
        print(json.dumps({"jsonrpc": "2.0", "id": request["id"], "result": result}), flush=True)


def mixed_mount(work, start, serve, socket, mount, control, helper, env, diagnostic, unmount):
    """One FUSE session, named MCP backends, two independently authenticated files."""
    import errno
    from biomount import capture, columnar
    raw = ROOT / "tests/upstream/golden.postprocess_single_site_output.vcf.gz"
    extra, other = work / "extra", work / "other"
    meta = columnar.pack_bytes(raw, extra, extension="vcf.gz", release="upstream-fixture")
    pin = meta["projection_id"]
    if os.getenv("MCPFS_TEST_PARQUET"):
        from pyarrow.parquet import ParquetFile

        panel = work / "panel"
        primary = build(panel, rows=10000)
        serve = [*CLI, "backing", panel, "--expect", primary, "--socket", socket]
        start = [*start[:-1], primary]
    second = [*CLI, "backing", extra, "--expect", pin, "--socket", other]
    peer = shlex.join([sys.executable, str(Path(__file__).resolve()), "--mixed-peer"])
    cmd = [*start, "--backing-add", "variants", other, pin, "--govern-peers", "--extra-server", "mirror", peer]
    biomcp = os.environ["MCPFS_TEST_MIXED"] == "biomcp"
    if biomcp:
        cmd.append("--with-biomcp")
    with running(serve, env) as broker, running(second, env) as another:
        assert ready(broker, socket) and ready(another, other)
        with mounted(cmd, env, diagnostic, mount, unmount) as daemon:
            if not ready(daemon, control, mount):
                diagnostic.seek(0)
                raise RuntimeError(diagnostic.read().decode(errors="replace"))
            assert broker.wait(timeout=5) == another.wait(timeout=5) == 0
            assert sorted(p.name for p in (mount / "local").iterdir()) == ["records.parquet", "variants.vcf.gz"]
            vcf = mount / "local/variants.vcf.gz"
            assert os.getxattr(vcf, "user.bio.projection_id") == pin.encode()
            assert os.getxattr(vcf, "user.mcp.mime_type") == b"application/octet-stream"
            assert vcf.read_bytes() == raw.read_bytes()
            # Change only the disposable copy, after its first successful cached read.
            with (extra / "records.vcf.gz").open("r+b") as f:
                f.write(b"X")
            try:
                vcf.read_bytes()
            except OSError as error:
                assert error.errno == errno.EIO
            else:
                raise AssertionError("corrupted projection returned cached bytes")
            table = mount / "local/records.parquet"
            if os.getenv("MCPFS_TEST_PARQUET"):
                with ParquetFile(table) as reader:
                    positions = reader.read(columns=["position"])["position"]
                    assert positions.to_pylist() == list(range(1, 10001))
                print("PyArrow verified all 10,000 synthetic positions after the neighboring VCF failed.")
            else:
                with table.open("rb", buffering=0) as f:
                    assert os.pread(f.fileno(), 4, columnar_blocks.BLOCK - 2) == b"\0\0\1\1"
            # The two catalogs use identical names. Only the operator-selected
            # core may service dynamic paths or explicit socket requests.
            assert json.loads((mount / "mirror/resources/bio/gene/HBB/record.json").read_bytes()) == {"from": "peer"}
            assert json.loads((mount / "bio/gene/HBB/record.json").read_bytes())["gene"]["entrez_id"] == 3043
            assert (mount / "tools/mirror:gene_lookup").is_file() and (mount / "tools/core:gene_lookup").is_file()
            invoke = [helper, "invoke", "--ctl-sock", control]
            out = subprocess.check_output([*invoke, "gene_lookup", '{"gene":"HBB"}'], env=env, timeout=10)
            assert json.loads(out)["entrez_id"] == 3043
            for name in ("peer_only", "mirror:gene_lookup"):
                denied = subprocess.run([*invoke, name, "{}"], env=env, timeout=10, capture_output=True)
                assert denied.returncode != 0 and b"unknown tool" in denied.stdout + denied.stderr
            peer_tool = mount / "mirror/tools/gene_lookup"
            implicit = subprocess.run([helper, "invoke", peer_tool, "{}"], timeout=10, capture_output=True,
                                      env=dict(env, MCPFS_CTL_SOCK=str(control)))
            assert implicit.returncode != 0 and b"require explicit" in implicit.stderr
            assert b"peer output" in subprocess.check_output([helper, "invoke", peer_tool, "{}"], env=env, timeout=10)
            log = json.loads((mount / ".session/readset.json").read_bytes())
            assert capture._journal((mount / ".session/events.ndjson").read_bytes()) == log
            assert {r["projection_id"] for r in log["resources"] if r["scope"] == "paged_bytes"} == {pin, start[-1]}
            names = [r["uri_sha256"] for r in log["resources"] if r["scope"] == "vfs_bytes"]
            assert len(set(names)) == len(names) == 2 and sha256(b"bio://gene/HBB/record.json").hexdigest() in names
            tools = [t["name_sha256"] for t in log["tools"]]
            assert len(set(tools)) == len(tools) == 2 and sha256(b"gene_lookup").hexdigest() in tools
            if biomcp:
                wide = mount / "wide/tools/search"
                assert wide.is_file()
                denied = subprocess.run([helper, "invoke", wide, '{"genes":["TEST"]}'],
                                        env=env, timeout=10, capture_output=True)
                assert denied.returncode and b"BIOMOUNT_POLICY_DENIED" in denied.stderr + denied.stdout
                print("Managed BioMCP discovery and offline policy denial passed on the mixed mount.")
    print("Mixed FUSE verified isolated core and peer names, control, dual projections and tamper rejection.")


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
        if os.getenv("MCPFS_TEST_PRESSURE"):
            scoped_capture(work, mount, env, projection, serve, socket, diagnostic, unmount)
        if os.getenv("MCPFS_TEST_MIXED"):
            mixed_mount(work, start, serve, socket, mount, control, helper, env, diagnostic, unmount)
    print("Kernel FUSE dynamic lookup, xattrs, paged backing, mounted control socket and readset passed.")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--mixed-peer"]:
        raise SystemExit(mixed_peer())
    raise SystemExit(smoke())
