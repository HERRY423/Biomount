"""Exercise the kernel FUSE mount with deterministic upstream responses (Linux)."""

import csv
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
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


def install_catalog(work, env, tag):
    source = work / (tag + ".tsv")
    genes = ["HBB", "TP53", *(f"GENE{i}" for i in range(10))]
    source.write_text("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\n" +
                      "".join(f"{gene}\t{gene}-{tag}\tHGNC:{i}\t{i}\t\tprotein-coding gene\n"
                              for i, gene in enumerate(genes, 1)))
    data = [sys.executable, "-m", "biomount", "--mode", "offline", "data"]
    for args in (["install", "hgnc", "--input", source, "--source-url", "https://example.org/hgnc", "--release", tag],
                 ["build-catalog"]):
        subprocess.run([*data, *args], cwd=ROOT, env=env, stdout=subprocess.DEVNULL, check=True, timeout=20)


def install_drift(work, env, day):
    cli = [sys.executable, "-m", "biomount", "--mode", "offline"]

    def run(*args):
        return json.loads(subprocess.check_output([*cli, *args], cwd=ROOT, env=env, timeout=20))

    saved = work / "reference.json"
    if not saved.exists():
        saved.write_text(json.dumps(run("freeze", "--genes", "HBB", "--store", work / "old-panel")))
    baseline = json.loads(saved.read_text())["directory"]
    current = run("freeze", "--genes", "HBB", "--store", work / "new-panel")["directory"]
    directory = work / day
    feed = run("advisory", "build", "--baseline", baseline, "--current", current, "--out", directory,
               "--public", "--observed", day, "--stream", "panel")
    return run("advisory", "install", directory, "--stream", "panel", "--expect", feed["feed_id"])


def check_release_switch(work, env, mount, mode):
    base = mount / "resources/bio"
    stream = base / "drift/panel/latest.json"
    old_feed = json.loads(stream.read_bytes())
    assert old_feed["observed"] == "2026-12-01"
    gene = base / "gene/HBB/record.json"
    # Cover a second open after subscription negotiation and a cache larger
    # than the client's set of watched URIs. TP53 is cold until after the switch.
    for i in range(10):
        (base / f"gene/GENE{i}/record.json").read_bytes()
    before = gene.read_bytes()
    assert json.loads(before)["gene"]["name"] == "HBB-old"
    time.sleep(.7)
    with gene.open("rb") as handle:
        assert handle.read() == before
        install_catalog(work, env, "new")
        update = install_drift(work, env, "2026-12-08")
        target = old_feed if mode == "pinned" else update
        end = time.monotonic() + 5
        while json.loads(stream.read_bytes())["feed_id"] != target["feed_id"]:
            if time.monotonic() > end:
                raise AssertionError("incorrect public advisory stream selection")
            time.sleep(.1)
        assert json.loads((stream.parent / "2026-W49.json").read_bytes()) == old_feed
        selected = "old" if mode == "pinned" else "new"
        def read_symbol(symbol):
            raw = (base / f"gene/{symbol}/record.json").read_bytes()
            assert json.loads(raw)["gene"]["name"] == f"{symbol}-{selected}"
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(read_symbol, ("HBB", "TP53", "GENE0", "GENE9")))
        status = json.loads((base / "about/status.json").read_bytes())
        assert status["release_selection"] == {"mode": mode, "datasets": {"hgnc": selected},
                                                "available_datasets": {"hgnc": "new"}}
        assert status["layer0"]["datasets"]["hgnc"] == selected
        result = subprocess.check_output([mount / "tools/gene_lookup", "--gene", "HBB"], env=env, timeout=10)
        assert json.loads(result)["name"] == f"HBB-{selected}"
        handle.seek(0)
        assert handle.read() == before
    data = [sys.executable, "-m", "biomount", "--mode", "offline", "data"]
    for args in (["use", "hgnc", "old"], ["build-catalog"]):
        subprocess.run([*data, *args], cwd=ROOT, env=env, stdout=subprocess.DEVNULL, check=True, timeout=20)
    assert gene.read_bytes() == before
    assert json.loads((base / "about/status.json").read_bytes())["release_selection"]["datasets"] == {"hgnc": "old"}
    print(f"Verified {mode} releases and public drift across concurrent reads, open handles, status, tools and rollback.")


def check_spatial(mount, env):
    tools = mount / "tools"
    root = mount / "resources/bio/project/visium-demo/spatial/demo-section"

    def call(name, *args):
        return subprocess.check_output([tools / ("spatial_" + name), "--section", "demo-section", *args],
                                       text=True, env=env, timeout=10)

    assert (tools / "gene_lookup").is_file()  # second tools/list page
    assert json.loads(call("qc"))["expression"]["tissue_qc"]["missing"] == 1
    assert json.loads(call("spots", "--gene", "MBP", "--limit", "2"))["next_offset"] == 2
    assert json.loads(call("neighbors", "--barcode", "C"))["count"] == 3
    point = json.loads(call("neighbors", "--barcode", "A", "--coordinates", "registered"))
    assert point["units"] == "micrometer" and point["results"][0]["distance"] == 30
    assert (root / "coordinates.tsv").read_text().splitlines()[1] == "A\t100\t50\t30.25\t-12.875"
    tsv = call("expression", "--gene", "MBP", "--group", "region", "--format", "tsv")
    rows = list(csv.DictReader(tsv.splitlines(), delimiter="\t"))
    assert [r["gene_umi"] for r in rows] == ["0", "16", "0"]
    assert abs(json.loads(call("autocorrelation", "--gene", "g1"))["moran_i"] - 1/3) < 1e-10
    import hashlib
    for path, expected in json.loads((root / "record.json").read_bytes())["tables_sha256"].items():
        assert hashlib.sha256((root / path).read_bytes()).hexdigest() == expected
    assert not Path(env["BIOMOUNT_EGRESS_LEDGER"]).exists()


def check_rna(mount, env):
    import hashlib
    tools = mount / "tools"
    root = mount / "resources/bio/project/rna-demo/transcriptome"

    def call(name, *args, study="cells-demo"):
        return subprocess.check_output([tools / name, "--study", study, *args], text=True, env=env, timeout=10)

    assert (tools / "gene_lookup").is_file()
    assert json.loads(call("rna_qc", study="bulk-demo"))["qc"]["donors"] == 10
    assert json.loads(call("rna_expression", "--gene", "f01", "--donor_id", "d01",
                           "--cell_type", "Alpha"))["results"][0]["raw_count"] == 12
    assert json.loads(call("scrna_cells", "--barcode", "bad01"))["results"][0]["status"] == "high_mt"
    assert json.loads(call("scrna_composition", "--limit", "1"))["total_matches"] == 20
    assert json.loads(call("rna_differential", "--cell_type", "Alpha", "--gene", "f01"))["results"][0]["p_value"] == 2/252
    panel = json.loads(call("rna_differential", "--cell_type", "Alpha", "--analysis", "stability",
                            "--genes", '["f01","SYN02"]'))
    assert {r["feature_id"] for r in panel["results"]} == {"f01", "f02"}
    pair = json.loads(call("rna_differential", "--analysis", "interactions", "--comparison", "a-b", "--gene", "f01"))
    assert pair["results"][0]["status"] == "tested"
    pathways = json.loads(call("pathway_enrichment", "--method", "interaction-gsea", "--comparison", "a-b"))
    assert {r["comparison"] for r in pathways["results"]} == {"a-b"}
    tsv = call("pathway_enrichment", "--cell_type", "Alpha", "--pathway", "module-one", "--direction", "up", "--format", "tsv")
    row, = csv.DictReader(tsv.splitlines(), delimiter="\t")
    assert row["hits"] == "3" and row["q_value"] == "0.2"
    ranked = json.loads(call("pathway_enrichment", "--method", "gsea", "--cell_type", "Alpha", "--pathway", "module-one"))
    assert ranked["results"][0]["leading_edge"] and ranked["results"][0]["nes"] > 0
    for study in ("cells-demo", "bulk-demo"):
        for path, expected in json.loads((root / study / "record.json").read_bytes())["tables_sha256"].items():
            assert hashlib.sha256((root / study / path).read_bytes()).hexdigest() == expected
    assert not Path(env["BIOMOUNT_EGRESS_LEDGER"]).exists()


def smoke(literature=False, federation=False, workspace_view=False, release_mode=None, spatial=False, rna=False, impact=False):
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
        if rna:
            env.update(BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_EGRESS_LEDGER=str(work / "egress.jsonl"))
            cli = [sys.executable, "-m", "biomount", "--mode", "offline"]
            example = ROOT / "examples/rna"
            inputs = shutil.copytree(example, work / "studies")
            spec = json.loads((inputs / "cells-current.json").read_bytes())
            spec["gsea"] = {"min_size": 2, "seed": 17}
            spec["sensitivity"] = {"leave_one_donor_out": True}
            spec["interactions"] = {"pairs": [{"id": "a-b", "left": "Alpha", "right": "Beta"}], "gsea": True}
            (inputs / "ranked.json").write_text(json.dumps(spec))
            subprocess.run([*cli, "data", "import-rna", "--input", example / "bulk.json", "--input", inputs / "ranked.json",
                            "--release", "test", "--source-url", "https://example.org/synthetic-rna"], cwd=ROOT, env=env,
                           check=True, stdout=subprocess.DEVNULL)
            command = [*cli, "mount", str(mount), "--project", str(example / "project.json")]
        if spatial:
            env.update(BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_EGRESS_LEDGER=str(work / "egress.jsonl"))
            cli = [sys.executable, "-m", "biomount", "--mode", "offline"]
            example = ROOT / "examples/spatial-expression"
            inputs = shutil.copytree(example, work / "section")
            spec = json.loads((inputs / "section.json").read_bytes())
            spec["registration"] = {"target": "atlas", "units": "micrometer", "version": "v1",
                                    "affine": [[0.3, 0, 0.25], [0, -0.5, 12.125], [0, 0, 1]]}
            (inputs / "registered.json").write_text(json.dumps(spec))
            subprocess.run([*cli, "data", "import-spatial", "--input", inputs / "registered.json", "--release", "test",
                            "--source-url", "https://example.org/visium"], cwd=ROOT, env=env, check=True,
                           stdout=subprocess.DEVNULL)
            command = [*cli, "mount", str(mount), "--project", str(example / "project.json")]
        if release_mode:
            env.update(BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_EGRESS_LEDGER=str(work / "egress.jsonl"))
            install_catalog(work, env, "old")
            install_drift(work, env, "2026-12-01")
            command = [sys.executable, "-m", "biomount", "--mode", "offline", "mount", str(mount)]
            if release_mode == "live":
                command.append("--live")
        if workspace_view:
            setup = [sys.executable, str(ROOT / "examples/spatial-workflow/prepare.py"), "--work", str(work / "inputs")]
            cfg = json.loads(subprocess.check_output(setup, cwd=ROOT, env=env))
            directory = Path(cfg["workspace"])
            ident = json.loads((directory / "workspace.json").read_bytes())["workspace_id"]
            command = [sys.executable, "-m", "biomount", "mount", str(mount), "--workspace", str(directory)]
        if impact:
            demo = "release_demo.py" if impact == "tracked" else "impact_demo.py"
            setup = [sys.executable, str(ROOT / "examples/rna" / demo), "--work", str(work / "impact")]
            event = json.loads(subprocess.check_output(setup, cwd=ROOT, env=env))["events"][0]
            directory, ident = Path(event["directory"]), event["impact_id"]
            command = [sys.executable, "-m", "biomount", "mount", str(mount), "--workspace", str(directory)]
        if federation:
            mirror = [sys.executable, str(Path(__file__).resolve()), "--serve", str(gate)]
            command = [*cli, "mount", str(mount), "--live", "--project", str(ROOT / "examples/vep-mane.project.json"),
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
                if release_mode:
                    check_release_switch(work, env, mount, release_mode)
                    return 0
                if rna:
                    check_rna(mount, env)
                    print("Verified six local RNA tools and both complete study directories through FUSE.")
                    return 0
                if impact:
                    root = mount / "resources/bio/impact" / ident
                    for name in ("impact.json", "claims.tsv", "steps.tsv", "artifacts.tsv", "README.md", "plan.json", "event-drift.json",
                                 "workspace/review/README.md", "workspace/snapshots/current/transcriptome/cells-demo/gsea.tsv"):
                        assert (root / name).read_bytes() == (directory / name).read_bytes()
                    if impact == "tracked":
                        for name in ("review/by-claim/figure-2a.md", "review/by-output/figure-2a.svg.md",
                                     "review/unresolved.tsv", "review/tracking.tsv", "sources/cells-demo/reactome/manifest.json",
                                     "derivations/cells-demo/membership.diff.tsv", "derivations/cells-demo/statistics.diff.tsv",
                                     "workspace/snapshots/current/transcriptome/cells-demo/recipe.json"):
                            assert (root / name).read_bytes() == (directory / name).read_bytes()
                        assert "adjusted_q_only" in (root / "derivations/cells-demo/statistics.diff.tsv").read_text()
                    assert not (root / "registration.json").exists() and not (mount / "tools").exists()
                    print("Verified activation report, claims, artifacts, plan and nested GSEA evidence through FUSE.")
                    return 0
                if spatial:
                    check_spatial(mount, env)
                    print("Verified five local Visium tools, both tool pages and all seven section views through FUSE.")
                    return 0
                if workspace_view:
                    root = mount / "resources/bio/workspace" / ident
                    record = "spatial/demo-section/record.json"
                    assert json.loads((root / "snapshots/baseline" / record).read_bytes())["tissue_spots"] == 2
                    assert json.loads((root / "snapshots/current" / record).read_bytes())["tissue_spots"] == 3
                    assert (root / "diff/changed.tsv").read_bytes() == (directory / "diff/changed.tsv").read_bytes()
                    for path in (directory / "review").rglob("*"):
                        if path.is_file():
                            assert (root / path.relative_to(directory)).read_bytes() == path.read_bytes()
                    queue = list(csv.DictReader((root / "review/queue.tsv").read_text().splitlines(), delimiter="\t"))
                    row, = [r for r in queue if r["evidence"] == "spatial.tissue_spots"]
                    assert (row["before"], row["after"], row["current_pointer"]) == ("2", "3", "/tissue_spots")
                    assert (root / row["detail"]).is_file() and not (mount / "tools").exists()
                    reads = work / "user/reads.json"
                    cmd = [sys.executable, "-m", "biomount", "evidence"]
                    args = ["--workspace", root, "--expect", ident, "--side", "baseline", "--read-set", reads]
                    for verb, extra in (("read", ["--item", row["item"]]),
                                        ("cite", ["--item", row["item"], "--claim", "count"]), ("verify-reads", [])):
                        result = subprocess.check_output([*cmd, verb, *args, *extra], cwd=ROOT, env=env, timeout=30)
                        if verb == "read":
                            assert json.loads(result) == 2
                    assert json.loads(reads.read_bytes())["citations"]["count"]
                    print("Verified both snapshots, review views and explicit citation through the kernel FUSE mount.")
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
    elif sys.argv[1:] == ["--rna"]:
        raise SystemExit(smoke(rna=True))
    elif sys.argv[1:] == ["--impact"]:
        raise SystemExit(smoke(impact=True) or smoke(impact="tracked"))
    elif sys.argv[1:] == ["--spatial"]:
        raise SystemExit(smoke(spatial=True))
    elif sys.argv[1:] == ["--release-switch"]:
        raise SystemExit(smoke(release_mode="pinned") or smoke(release_mode="live"))
    elif sys.argv[1:] == ["--federation"]:
        raise SystemExit(smoke(federation=True))
    else:
        raise SystemExit(smoke())
