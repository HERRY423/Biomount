import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
import threading
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from urllib.parse import parse_qs, quote, urlsplit

import pytest

from benchmarks import fixture
from biomount import clinvar_index, fetch, server, snapshots, tools
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.upstreams import Upstreams


@pytest.fixture
def cache(tmp_path, monkeypatch):
    local = fetch.Cache(tmp_path / "http.sqlite")
    monkeypatch.setattr(fetch, "_cache", local)
    monkeypatch.setattr(CONFIG, "clinvar_index", None)
    yield local
    local._db.close()


@pytest.mark.parametrize("args,build,dataset", [
    ({}, "GRCh38", "gnomad_r4"),
    ({"build": "GRCh37"}, "GRCh37", "gnomad_r2_1"),
    ({"dataset": "gnomad_r2_1_controls"}, "GRCh37", "gnomad_r2_1_controls"),
    ({"build": "GRCh38", "dataset": "gnomad_r3"}, "GRCh38", "gnomad_r3"),
])
def test_gnomad_build_routes_and_missing_records(args, build, dataset, monkeypatch):
    monkeypatch.setattr(CONFIG, "gnomad_dataset", "gnomad_r4")
    with patch.object(tools, "fetch", return_value={"errors": [{"message": "Variant not found"}]}) as upstream:
        obj = server.call_tool("gnomad_variant", {"variant": "rs334", **args}, None)["structuredContent"]
    assert f"dataset: {dataset})" in json.loads(upstream.call_args.args[0].body)["query"]
    assert (obj["reference_assembly"], obj["gnomad_dataset"], obj["found"]) == (build, dataset, False)
    assert obj["provenance"]["data_versions"] == {"reference_assembly": build, "gnomad_dataset": dataset}


def test_gnomad_rejects_conflicts_and_checks_returned_evidence(monkeypatch):
    monkeypatch.setattr(CONFIG, "gnomad_dataset", "gnomad_r2_1")
    base = {"variant": "1-123-A-G"}
    with patch.object(tools, "fetch") as upstream:
        for extra in ({"build": "GRCh37", "dataset": "gnomad_r4"}, {"build": "typo"}, {"dataset": "future_set"}):
            assert server.call_tool("gnomad_variant", {**base, **extra}, None)["isError"]
        upstream.assert_not_called()
        v = {"variant_id": base["variant"], "reference_genome": "GRCh37", "exome": {"ac": 2, "an": 10}}
        upstream.return_value = {"data": {"variant": v}}
        assert server.call_tool("gnomad_variant", {**base, "build": "GRCh38"}, None)["isError"]
        project = fixture.fixture_project()
        v.update(reference_genome="GRCh38", joint={"ac": 2, "an": 40})
        result = server.handle("tools/call", {"name": "gnomad_variant", "arguments": base}, [None], project=project)
        record = result["structuredContent"]
        assert record["dataset"] == "gnomad_r4" and record["combined"]["af"] == .05
        assert record["combined"]["method"] == "gnomad_joint"
        v["variant_id"] = "1-124-A-G"
        assert server.call_tool("gnomad_variant", {**base, "build": "GRCh38"}, None)["isError"]
        upstream.return_value = {"errors": [{"message": "Dataset not found"}]}
        assert server.call_tool("gnomad_variant", base, None)["isError"]


def test_canary_all_tools_cache_logs_and_snapshot(cache, tmp_path, monkeypatch, capsys):
    from biomount.local.literature import install
    from biomount.local import rna, spatial
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    rna.install([Path(__file__).resolve().parents[1] / "examples/rna/cells.json"],
                "canary-test", "https://example.org/rna")
    spatial.install([Path(__file__).resolve().parents[1] / "examples/spatial-expression/section.json"],
                    "canary-test", "https://example.org/visium")
    install([Path(__file__).resolve().parents[1] / "sample" / "vep-mane.inciteful.json"], "canary-test")
    key, email = "canary+7F/secret!", "canary+test@example.invalid"
    monkeypatch.setattr(CONFIG, "ncbi_api_key", key)
    monkeypatch.setattr(CONFIG, "contact_email", email)
    monkeypatch.setattr(fetch, "_throttle", lambda url: None)
    ncbi_calls = []

    def wire(req, request):
        parts = urlsplit(request.full_url)
        params = parse_qs(parts.query)
        obj = None
        if parts.hostname == fetch.NCBI_HOST:
            assert params["api_key"] == [key] and params["email"] == [email]
            ncbi_calls.append(parts.path)
        else:
            assert "api_key" not in params and "email" not in params
        if parts.hostname == "search.rcsb.org":
            obj = {"result_set": []}
        elif parts.hostname == "alphafold.ebi.ac.uk" or "/mapping/" in parts.path:
            obj = []
        elif parts.hostname == "pubchem.ncbi.nlm.nih.gov":
            obj = {"PropertyTable": {"Properties": [{"CID": 1}]}}
        elif parts.hostname == "gnomad.broadinstitute.org" and "variant(" in json.loads(request.data)["query"]:
            obj = {"data": {"variant": None}}
        if obj is not None:
            data = json.dumps(obj).encode()
        elif "/sequence/region/human/" in parts.path:
            data = b">synthetic\nAC\n"
        else:
            source = "gnomAD GraphQL" if "gnomad." in parts.netloc else "fixture"
            data = fixture.response(SimpleNamespace(url=request.full_url, body=request.data, source=source))
        res = io.BytesIO(data)
        res.headers = {"X-UniProt-Release": "2026_04"} if parts.hostname == "rest.uniprot.org" else {}
        return res

    monkeypatch.setattr(fetch, "_open_request", wire)
    cases = {"gene_lookup": {"gene": "HBB"}, "gene_search": {"query": "HBB"},
             "protein_lookup": {"protein": "P68871"}, "protein_sequence": {"protein": "P68871"},
             "region_sequence": {"region": "11:1-2"}, "variant_annotate": {"variant": "11-5227002-T-A"},
             "variant_normalize": {"variant": "NC_000011.10:5227001:T:A"},
             "clinvar_search": {"query": "HBB"}, "gnomad_variant": {"variant": "rs334"},
             "gnomad_constraint": {"gene": "HBB"}, "structure_search": {"protein": "P68871"},
             "pathways": {"protein": "P68871"}, "compound_lookup": {"cid": 1}, "pubmed_search": {"query": "HBB"},
             **{k: {"study": "cells-demo"} for k in ("rna_qc", "rna_expression", "scrna_cells", "scrna_composition",
                                                "rna_differential", "pathway_enrichment")},
             "spatial_qc": {"section": "demo-section"}, "spatial_spots": {"section": "demo-section"},
             "spatial_neighbors": {"section": "demo-section", "barcode": "B"},
             "spatial_expression": {"section": "demo-section", "gene": "MBP"},
             "spatial_autocorrelation": {"section": "demo-section", "gene": "MBP"},
             "literature_network": {"network": "vep-mane"}, "literature_paper": {"network": "vep-mane", "paper": "27268795"},
             "literature_path": {"network": "vep-mane", "from_paper": "27268795", "to_paper": "35388217"},
             "literature_export": {"network": "vep-mane", "papers": "35388217"}}
    assert set(cases) == set(tools.TOOLS)
    responses = []
    for name, args in cases.items():
        reply = server.call_tool(name, {**args, "with_provenance": True}, None)
        assert not reply.get("isError"), reply
        responses.append(reply)
    project = fixture.fixture_project()
    a = snapshots.freeze(tmp_path / "store", project=project)
    b = snapshots.freeze(tmp_path / "store", project=project)
    assert ncbi_calls and a["snapshot_id"] == b["snapshot_id"]
    snap = snapshots.Snapshot(a["directory"])
    assert snap.verify() == a["snapshot_id"]
    gene = json.loads(snap.read("gene/HBB/record.json")[1])
    versions = gene["provenance"]["data_versions"]
    assert versions["reference_assembly"] == "GRCh38" and versions["uniprot_release"] == "2026_04"
    assert versions["ensembl_release"] == versions["clinvar_last_update"] == "synthetic-1"
    assert "gnomad_constraint_release" in versions and versions["gnomad_constraint_release"] is None
    assert versions == snap.manifest["data_versions"]["by_record"]["gene/HBB/record.json"]
    assert {"ClinVar", "UniProtKB", "gnomAD"} <= snap.manifest["source_notices"].keys()
    assert "PubChem" not in snap.manifest["source_notices"]
    status = server.handle("resources/read", {"uri": "bio://about/status.json"}, [None])
    assert json.loads(status["contents"][0]["text"])["upstreams"]["gnomAD GraphQL"]["samples"] > 0
    server.log("fixture", quote(email, safe=""), key)
    output = [json.dumps(responses).encode(), capsys.readouterr().err.encode()]
    output += [p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()]
    for form in (key, email, quote(key, safe=""), quote(email, safe="")):
        assert all(form.encode() not in data for data in output)


def test_private_scopes_and_reflected_response(cache, monkeypatch):
    url = "https://example.invalid/record?private=hidden-value"
    secret = fetch.Secret("transport-canary")
    req = fetch.Request(url, "fixture", secrets={"access": secret}, secret_headers={"Authorization": secret})
    second = fetch.Request(url, "fixture", secrets={"access": fetch.Secret("different-scope")})
    assert req.key != second.key
    assert req.key != fetch.Request(url.replace("hidden-value", "other-value"), "fixture").key
    assert req.recorded_url == "https://example.invalid"
    assert "transport-canary" not in repr(req) + repr(secret)
    monkeypatch.setattr(fetch, "_http", lambda r: b'{"echo":"transport-canary"}')
    fetch.start_call(None)
    with pytest.raises(fetch.UpstreamError, match="private request data"):
        fetch.fetch(req)
    assert cache.stats()["entries"] == 0


def test_clinvar_counts_reuse_and_invalidate_on_release(cache, monkeypatch):
    from biomount import dossier
    release, count_calls = ["release-a"], []

    def count_response(req):
        if req.url.endswith(".fasta"):
            raise AssertionError("unexpected request")
        if "einfo.fcgi" in req.url:
            return json.dumps({"einforesult": {"dbinfo": [{"lastupdate": release[0]}]}}).encode()
        count_calls.append(req.url)
        return json.dumps({"esearchresult": {"count": len(count_calls)}}).encode()

    monkeypatch.setattr(fetch, "_http", count_response)
    monkeypatch.setattr(dossier, "gene_record", lambda *a: {"symbol": "HBB"})
    monkeypatch.setattr(dossier, "protein_lookup", lambda a: {})
    monkeypatch.setattr(dossier, "gnomad_constraint", lambda a: {"found": False})
    def read():
        ctx = fetch.start_call(None)
        return dossier.gene_dossier("HBB")["clinvar_counts"], ctx.provenance()["data_versions"]

    a, _ = read()
    assert read()[0] == a and len(count_calls) == 3
    with cache._db:
        cache._db.execute("UPDATE http SET fetched=0 WHERE url LIKE '%einfo.fcgi%'")
    release[0] = "release-b"
    b, versions = read()
    assert len(count_calls) == 6 and b != a and versions["clinvar_last_update"] == "release-b"


def test_local_index_counts_lineage_and_atomic_rebuild(tmp_path, cache, monkeypatch):
    raw = (b"#AlleleID\tGeneSymbol\tClinicalSignificance\tVariationID\tAssembly\n"
           b"1\tHBB\tPathogenic\t100\tGRCh37\n1\tHBB\tPathogenic\t100\tGRCh38\n"
           b"2\tHBB;HBD\tLikely pathogenic\t101\tGRCh38\n3\tHBB\tUncertain significance\t102\tGRCh38\n"
           b"4\tHBB\tPathogenic/Likely pathogenic\t103\tGRCh38\n5\tHBB\tPathogenic\t104\tGRCh37\n"
           b"5\tHBB\tLikely pathogenic\t104\tGRCh38\n")
    path, index = tmp_path / "variant_summary.txt.gz", tmp_path / "counts.sqlite"
    path.write_bytes(gzip.compress(raw))
    assert clinvar_index.build_index(path, index)["tsv_sha256"] == hashlib.sha256(raw).hexdigest()
    path.write_bytes(gzip.compress(b"bad header\n"))
    with pytest.raises(ValueError):
        clinvar_index.build_index(path, index)
    monkeypatch.setattr(CONFIG, "clinvar_index", str(index))
    monkeypatch.setattr(fetch, "_http", fixture.response)
    snap = snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=fixture.fixture_project())["directory"])
    record = json.loads(snap.read("gene/HBB/record.json")[1])
    assert record["clinvar_counts"] == {"pathogenic": 1, "likely_pathogenic": 1, "vus": 1}
    assert record["clinvar_count_method"] == "variant_summary_exact_class"
    src, = [s for s in record["provenance"]["sources"] if s["method"] == "LOCAL"]
    extract = json.loads(snap.read("sources/" + src["response_sha256"] + ".bin")[1])
    assert extract["variation_ids"]["pathogenic"] == [100]
    assert extract["tsv_sha256"] == hashlib.sha256(raw).hexdigest() and snap.verify() == snap.id
    assert not any("esearch" in s["url"] for s in record["provenance"]["sources"])


def test_slow_pool_isolation_retry_and_metrics(cache, monkeypatch):
    upstreams = Upstreams(4)
    monkeypatch.setattr(fetch, "UPSTREAMS", upstreams)
    gate, entered = threading.Event(), threading.Event()
    calls = []

    def upstream(req):
        calls.append(req.url)
        if req.source == "gnomAD GraphQL":
            entered.set()
            assert gate.wait(6)
            return b'{"data":{"variant":null}}'
        return fixture.response(req)

    monkeypatch.setattr(fetch, "_http", upstream)
    try:
        args = {"variant": "rs334"}
        pending = server.call_tool("gnomad_variant", args, .05)
        assert entered.is_set() and pending["_meta"]["retry_after_s"] > 0
        assert server.call_tool("gnomad_variant", args, .05)["isError"]
        assert server.call_tool("gnomad_variant", {"variant": "rs335"}, .05)["isError"]
        status = upstreams.status()["gnomAD GraphQL"]
        assert (status["in_flight"], status["queued"]) == (1, 1)
        assert server.call_tool("gene_lookup", {"gene": "HBB"}, 2)["structuredContent"]["symbol"] == "HBB"
        gate.set()
        assert not server.call_tool("gnomad_variant", args, 2).get("isError")
        assert not server.call_tool("gnomad_variant", {"variant": "rs335"}, 2).get("isError")
        assert calls.count(tools.GNOMAD) == 2
        status = upstreams.status()["gnomAD GraphQL"]
        assert status["samples"] == 2 and status["p95_s"] >= status["p50_s"] >= 0
        assert status["error_rate"] == 0
    finally:
        gate.set()
        for pool in upstreams.pools.values():
            pool.shutdown()


def test_warm_project(cache, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(fetch, "_http", fixture.response)
    project = fixture.fixture_project()
    spec = tmp_path / "panel.json"
    spec.write_text(json.dumps(project.spec()), encoding="utf-8")
    assert main(["warm", "--project", str(spec)]) == 0
    printed = capsys.readouterr().out
    assert all(kind in printed for kind in ("gene", "variant", "protein", "releases"))
    capture = snapshots.freeze(tmp_path / "store", project=project)
    receipt = json.loads(Path(capture["receipt"]).read_bytes())
    assert all(s["from_cache"] for sources in receipt["observations"].values() for s in sources)
    with patch("biomount.projects.acquire", side_effect=fetch.UpstreamError("unavailable")):
        assert main(["warm", "--project", str(spec)]) == 1


def test_retry_observes_completed_failure_without_recaching(cache, monkeypatch):
    gate = threading.Event()
    calls = []
    def delayed_failure(req):
        calls.append(req.url)
        assert gate.wait(5)
        return b'{"errors":[{"message":"Dataset not found"}]}'

    monkeypatch.setattr(fetch, "_http", delayed_failure)
    try:
        args = {"variant": "rs334"}
        assert server.call_tool("gnomad_variant", args, .025)["_meta"]["biomount/status"] == "pending"
        gate.set()
        for _ in range(2):
            response = server.call_tool("gnomad_variant", args, 2)
            assert response["content"][0]["text"].startswith("upstream error: gnomAD: Dataset not found")
        assert len(calls) == 1 and cache.stats()["entries"] == 0
    finally:
        gate.set()



def test_fast_stdio_query_remains_available_during_slow_calls(tmp_path):
    script = """
import threading
from unittest.mock import patch
from benchmarks.fixture import response
from biomount import fetch, server
release = threading.Event()
def upstream(req):
    if req.source == "gnomAD GraphQL":
        release.wait(2)
        return b'{"data":{"variant":null}}'
    release.set()
    return response(req)
with patch.object(fetch, "_http", upstream):
    server.serve_stdio()
"""
    # The fast request releases the slow upstream. A single saturated RPC pool
    # would let a slow request time out before ever starting the gene lookup.
    calls = [("gnomad_variant", {"variant": "rs334"})] * 4 + [("gene_lookup", {"gene": "HBB"})]
    wire = "".join(json.dumps({"jsonrpc": "2.0", "id": i, "method": "tools/call",
                              "params": {"name": name, "arguments": args}}) + "\n"
                   for i, (name, args) in enumerate(calls))
    env = {**os.environ, "BIOMOUNT_CACHE_DIR": str(tmp_path), "BIOMOUNT_WORKERS": "4", "BIOMOUNT_DEADLINE": "1"}
    proc = subprocess.run([sys.executable, "-c", script], input=wire, text=True, env=env,
                          capture_output=True, timeout=15, check=True)
    replies = {r["id"]: r["result"] for r in map(json.loads, proc.stdout.splitlines())}
    assert len(replies) == 5 and all("structuredContent" in r for r in replies.values())
    assert replies[4]["structuredContent"]["symbol"] == "HBB"


def test_bounded_cli_wall_clock_and_recovery(tmp_path, monkeypatch):
    # Force a cold process to wait on a real SQLite writer, then release it.
    # This exercises the public CLI and process exit without an external service.
    local = fetch.Cache(tmp_path / "http-cache.sqlite")
    monkeypatch.setattr(fetch, "_cache", local)
    monkeypatch.setattr(fetch, "_http", lambda req: b">region\nAT\n" if req.parse == "text" else b'{"releases":[113]}')
    try:
        assert not server.call_tool("region_sequence", {"region": "1:1-2"}, None).get("isError")
        local._db.execute("PRAGMA user_version=0")
        local._db.commit()
        local._db.execute("BEGIN IMMEDIATE")
        env = {**os.environ, "BIOMOUNT_CACHE_DIR": str(tmp_path)}
        cmd = [sys.executable, "-m", "biomount", "call", "region_sequence", "--region", "1:1-2"]
        timed = subprocess.run(cmd + ["--wait", "1.5"], capture_output=True, env=env, timeout=6)
        assert timed.returncode == 75 and b"BIOMOUNT_PENDING" in timed.stderr and not timed.stdout
        local._db.rollback()
        ok = subprocess.run(cmd + ["--wait", "8"], capture_output=True, env=env, timeout=12)
        assert ok.returncode == 0 and ok.stdout.splitlines() == [b">region", b"AT"], ok
        bad = subprocess.run(cmd[:-1] + ["bad", "--wait", "8"], capture_output=True, env=env, timeout=12)
        assert bad.returncode == 1
    finally:
        local._db.close()


def test_cancel_queued_and_running_operations_and_bound_pending(monkeypatch):
    from concurrent.futures import Future

    monkeypatch.setattr(CONFIG, "workers", 4)
    calls, flags, output = [], {}, io.StringIO()
    started, release = threading.Barrier(3), threading.Event()
    shared = Future()

    def handle(method, params, *args, **kwargs):
        if method == "ping":
            return {}
        key = params["name"]
        calls.append(key)
        flags[key] = fetch.request_cancelled.get()
        if key in ("blocked", "running"):
            started.wait(10)
            if key == "blocked":
                assert release.wait(10)
            else:
                fetch.start_call(10).wait(shared)
        return {"ok": True}

    def request(i, name):
        return json.dumps({"method": "tools/call", "id": i, "params": {"name": name}})

    def cancel(i):
        return json.dumps({"method": "notifications/cancelled", "params": {"requestId": i}})

    def commands():
        yield request(0, "running")
        yield request("one", "blocked")
        started.wait(10)
        # Bool and integer IDs must not alias. Unhashable IDs must not crash dispatch.
        for wrong in (False, [], {}, "0", "late-id"):
            yield cancel(wrong)
        assert not flags["running"].is_set()
        yield request(0, "duplicate")
        for i in range(2, 64):
            yield request(i, "queued")
            yield cancel(i)
        yield request(64, "busy")
        yield cancel(0)
        yield cancel("one")
        assert all(f.is_set() for f in flags.values())
        yield '{"id":100,"method":"ping"}'
        release.set()

    monkeypatch.setattr(server, "handle", handle)
    monkeypatch.setattr(sys, "stdin", commands())
    monkeypatch.setattr(sys, "stdout", output)
    server._serve(SimpleNamespace(prefix="test/"), None, False)
    assert set(calls) == {"running", "blocked"} and len(calls) == 2
    replies = [json.loads(line) for line in output.getvalue().splitlines()]
    assert [reply["id"] for reply in replies] == [None, 64, 100]
    assert [r["error"]["code"] for r in replies[:2]] == [-32600, -32001]
    assert not shared.done() and fetch.request_cancelled.get() is None


def test_slow_progress_output_never_owns_registration_lock():
    writing, release, cleaned = threading.Event(), threading.Event(), threading.Event()

    def send(msg):
        writing.set()
        release.wait(10)

    tracker = server._Progress(send, interval=.005)

    def work():
        with tracker.track({"method": "tools/call", "params": {"_meta": {"progressToken": 0}}}):
            assert writing.wait(5)
        cleaned.set()

    thread = threading.Thread(target=work)
    thread.start()
    try:
        assert writing.wait(5)
        assert cleaned.wait(2), "tracking blocked on output"
        assert not tracker.active
    finally:
        release.set()
        thread.join()
        tracker.close()


def test_unsent_progress_suppressed_on_cancel():
    lock, seen = threading.RLock(), []
    tracker = server._Progress(seen.append, .005, output_lock=lock)
    flag = threading.Event()
    token = fetch.request_cancelled.set(flag)
    try:
        with lock:
            with tracker.track({"method": "resources/read", "params": {"_meta": {"progressToken": "id"}}}):
                flag.set()
                threading.Event().wait(.025)
        tracker.close()
        assert not seen
    finally:
        fetch.request_cancelled.reset(token)
