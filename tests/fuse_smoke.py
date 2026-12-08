"""Exercise the kernel FUSE mount with deterministic upstream responses (Linux)."""

import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def serve_fixture(gate):
    from benchmarks.fixture import response
    from biomount import fetch, server

    def upstream(request):
        if request.url.endswith(".fasta"):
            end = time.monotonic() + 20
            while not gate.exists():
                if time.monotonic() > end:
                    raise RuntimeError("smoke test did not release the fixture")
                time.sleep(.025)
        return response(request)

    with patch.object(fetch, "_http", upstream):
        server.serve_stdio()


def smoke():
    binary = os.environ.get("MCPFS_FUSEFS") or str(ROOT / "third_party/mcpfs/target/release/mcpfs-fusefs")
    unmount = shutil.which("fusermount3")
    if sys.platform != "linux" or not Path("/dev/fuse").exists() or not unmount or not os.access(binary, os.X_OK):
        print("Requires Linux with /dev/fuse, fusermount3 and a built mcpfs-fusefs.", file=sys.stderr)
        return 77
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        mount, gate = work / "mount", work / "release"
        mount.mkdir()
        env = {**os.environ, "BIOMOUNT_CACHE_DIR": str(work / "cache"), "BIOMOUNT_DEADLINE": "0.25",
               "BIOMOUNT_GENES": "HBB", "NCBI_API_KEY": "", "BIOMOUNT_EMAIL": "",
               "PATH": str(Path(binary).resolve().parent) + os.pathsep + os.environ["PATH"]}
        with (work / "mount.log").open("w+b") as log:
            proc = subprocess.Popen([binary, "mount", "stdio://", str(mount), "--", sys.executable,
                                     str(Path(__file__).resolve()), "--serve", str(gate)],
                                    cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
            try:
                end = time.monotonic() + 15
                while not os.path.ismount(mount):
                    if proc.poll() is not None or time.monotonic() >= end:
                        raise RuntimeError("kernel mount did not become ready")
                    time.sleep(.05)
                listing = subprocess.check_output(["ls", str(mount / "tools")], timeout=10)
                assert b"protein_sequence" in listing.splitlines()
                panel = subprocess.check_output(["cat", str(mount / "resources/bio/panel/genes.tsv")], timeout=10)
                assert b"HBB\t" in panel
                cmd = [str(mount / "tools/protein_sequence"), "--protein", "P68871"]
                first = subprocess.run(cmd, env=env, capture_output=True, timeout=10)
                assert first.returncode and b"BIOMOUNT_PENDING" in first.stdout + first.stderr, first
                wrapper = ["bash", str(ROOT / "scripts/bioretry")]
                exhausted = subprocess.run([*wrapper, *cmd], capture_output=True, timeout=10,
                                           env={**env, "BIORETRY_TRIES": "1"})
                assert exhausted.returncode == 75, exhausted
                gate.touch()
                final = subprocess.check_output([*wrapper, *cmd], env={**env, "BIORETRY_SLEEP": "0.2"}, timeout=15)
                assert b">P68871" in final and b"GATPQKLY" in final
            except BaseException:
                log.seek(0)
                print(log.read().decode("utf-8", "replace"), file=sys.stderr)
                raise
            finally:
                gate.touch()
                if os.path.ismount(mount):
                    subprocess.run([unmount, "-u", "--", str(mount)], check=True, timeout=15)
                if proc.poll() is None:
                    proc.terminate()
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                        proc.wait()
    print("Kernel mount, resource read, tool call and PENDING retry passed.")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--serve":
        serve_fixture(Path(sys.argv[2]))
    else:
        raise SystemExit(smoke())
