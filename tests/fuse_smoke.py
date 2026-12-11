"""Exercise the kernel FUSE mount with deterministic upstream responses (Linux)."""

import json
import os
import shlex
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


def check_literature(mount, env, federated=False):
    root = mount / "resources/bio/project/annotation-methods/literature/vep-mane"
    network = json.loads((root / "network.json").read_bytes())
    assert network["captured_papers"] == 54 and len(network["publication_gaps"]) == 2
    for file, prefix in (("references.bib", "@"), ("references.ris", "TY  - ")):
        assert sum(line.startswith(prefix) for line in (root / file).read_text().splitlines()) == 52

    def call(tool, *args):
        return subprocess.check_output([str(mount / "tools" / tool), "--network", "vep-mane", *args],
                                       env=env, text=True, timeout=10)

    assert len(json.loads(call("literature_network", "--analysis", "network_similar", "--limit", "2"))["rows"]) == 2
    assert json.loads(call("literature_paper", "--paper", "27268795"))["metadata_resolved"]
    relation = json.loads(call("literature_path", "--from_paper", "27268795", "--to_paper", "35388217"))
    assert relation["edges"] == [{"citing": "W4224014283", "cited": "W2417483443"}]
    exported = call("literature_export", "--papers", "35388217", "--format", "ris")
    assert exported.startswith("TY  - ") and "10.1038/s41586-022-04558-8" in exported
    if federated:
        rows = [json.loads(line) for line in Path(env["BIOMOUNT_EGRESS_LEDGER"]).read_text().splitlines()]
        assert all(r["source"] == "MCP stdio peer" for r in rows)
        assert any(r["decision"] == "deny" and r["class"] == "S3" for r in rows)
    else:
        assert not Path(env["BIOMOUNT_EGRESS_LEDGER"]).exists()


def check_federation(mount, env, cli):
    core = mount / "core"
    assert (mount / "wide/tools/search").is_file() and (mount / "wide/tools/get").is_file()
    assert (mount / "mirror/resources/bio/panel/genes.tsv").is_file()
    assert (mount / "tools/mirror:gene_lookup").is_file() and (mount / "tools/core:gene_lookup").is_file()
    denied = subprocess.run([mount / "wide/tools/search", '{"genes":["TEST"]}'], capture_output=True, env=env)
    assert denied.returncode and b"BIOMOUNT_POLICY_DENIED" in denied.stderr + denied.stdout
    marker = "synthetic-coordinate-fixture"
    denied = subprocess.run([mount / "tools/get", json.dumps({"variant": marker})], capture_output=True, env=env)
    assert denied.returncode and b"BIOMOUNT_POLICY_DENIED" in denied.stderr + denied.stdout
    audit = json.loads(subprocess.check_output([*cli, "audit", "egress", "--check-variant", marker], env=env))
    assert audit["matching_decisions"] == {"allow": 0, "deny": 1}
    assert marker not in Path(env["BIOMOUNT_EGRESS_LEDGER"]).read_text()
    tool = core / "tools/literature_paper"
    schema = json.loads(os.getxattr(tool, "user.mcp.output_schema"))
    assert "metadata_resolved" in json.dumps(schema)
    assert b"OUTPUT SCHEMA" in subprocess.check_output([tool, "--help"], env=env)
    card = subprocess.check_output([tool, "--network", "vep-mane", "--paper", "27268795", "--view", "compact"], env=env)
    assert json.loads(card)["summary"]["paper"]["openalex_id"] == "W2417483443"
    network = core / "resources/bio/project/annotation-methods/literature/vep-mane/network.json"

    def release(data):
        return json.loads(data)["provenance"]["data_versions"]["datasets"]["inciteful"]["release"]

    assert release(network.read_bytes()) == "fixture"
    # The pinned client debounces subscription negotiation for 250 ms.
    time.sleep(.7)
    with network.open("rb") as old:
        before = old.read()
        assert release(before) == "fixture"
        subprocess.run([*cli, "data", "import-inciteful", "--input", "sample/vep-mane.inciteful.json",
                        "--release", "updated"], cwd=ROOT, env=env, check=True, stdout=subprocess.DEVNULL)
        end = time.monotonic() + 3  # shorter than this resource's 5-second TTL
        while release(network.read_bytes()) != "updated":
            assert time.monotonic() < end, "resource update did not invalidate the kernel mount"
            time.sleep(.05)
        old.seek(0)
        assert old.read() == before
    check_literature(core, env, federated=True)


def smoke(literature=False, federation=False, workspace_view=False):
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
        backend = [sys.executable, str(Path(__file__).resolve()), "--serve", str(gate)]
        if literature or federation:
            env.update(BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_EGRESS_LEDGER=str(work / "egress.jsonl"))
            cli = [sys.executable, "-m", "biomount", "--mode", "offline"]
            subprocess.run([*cli, "data", "import-inciteful", "--input", "sample/vep-mane.inciteful.json",
                            "--release", "fixture"], cwd=ROOT, env=env, check=True, stdout=subprocess.DEVNULL)
            backend = [*cli, "serve", "--project", str(ROOT / "examples/vep-mane.project.json")]
        command = [binary, "mount", "stdio://", str(mount), "--", *backend]
        if workspace_view:
            setup = [sys.executable, str(ROOT / "examples/spatial-workflow/prepare.py"), "--work", str(work / "inputs")]
            cfg = json.loads(subprocess.check_output(setup, cwd=ROOT, env=env))
            directory = Path(cfg["workspace"])
            ident = json.loads((directory / "workspace.json").read_bytes())["workspace_id"]
            command = [sys.executable, "-m", "biomount", "mount", str(mount), "--workspace", str(directory)]
        if federation:
            mirror = [sys.executable, str(Path(__file__).resolve()), "--serve", str(gate)]
            command = [*cli, "mount", str(mount), "--project", str(ROOT / "examples/vep-mane.project.json"),
                       "--govern-peers", "--with-biomcp", "--extra-server", "mirror", shlex.join(mirror)]
        with (work / "mount.log").open("w+b") as log:
            proc = subprocess.Popen(command,
                                    cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
            try:
                end = time.monotonic() + 15
                while not os.path.ismount(mount):
                    if proc.poll() is not None or time.monotonic() >= end:
                        raise RuntimeError("kernel mount did not become ready")
                    time.sleep(.05)
                if workspace_view:
                    root = mount / "resources/bio/workspace" / ident
                    record = "spatial/demo-section/record.json"
                    assert json.loads((root / "snapshots/baseline" / record).read_bytes())["tissue_spots"] == 2
                    assert json.loads((root / "snapshots/current" / record).read_bytes())["tissue_spots"] == 3
                    assert (root / "diff/changed.tsv").read_bytes() == (directory / "diff/changed.tsv").read_bytes()
                    print("Verified baseline, current and spatial drift through the kernel FUSE mount.")
                    return 0
                if federation:
                    check_federation(mount, env, cli)
                    print("Federated BioMCP discovery, colliding tools, output schemas, raw exports and URI invalidation verified.")
                    return 0
                if literature:
                    check_literature(mount, env)
                    print("Offline FUSE literature resources, four tools and zero egress events verified.")
                    return 0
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
                assert final.startswith(b">P68871") and b"GATPQKLY" in final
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
    elif sys.argv[1:] == ["--catalog"]:
        from benchmarks.genome_catalog import run
        run()
    elif sys.argv[1:] == ["--literature"]:
        raise SystemExit(smoke(literature=True))
    elif sys.argv[1:] == ["--workspace"]:
        raise SystemExit(smoke(workspace_view=True))
    elif sys.argv[1:] == ["--federation"]:
        raise SystemExit(smoke(federation=True))
    else:
        raise SystemExit(smoke())
