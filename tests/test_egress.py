import io
import json
import os
import socket
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import Mock

import pytest

from biomount import fetch, ledger, policy, server
from biomount.config import CONFIG
from biomount.projects import PROJECT_FORMAT, Project
from biomount.snapshots import Snapshot, freeze


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "audit" / "egress.jsonl"))
    monkeypatch.setattr(CONFIG, "private", False)
    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(fetch, "_private_cache", None)
    return tmp_path


def sample(**fields):
    return Project.parse({"format": PROJECT_FORMAT, "name": "research-group", "assembly": "GRCh38",
                          "variants": ["22-12345678-A-G"], "sample_derived": ["variants"], **fields})


@pytest.mark.parametrize("mode", ["private", "offline"])
def test_no_network_or_cache_through_any_tool(isolated, monkeypatch, mode):
    forbidden = Mock(side_effect=AssertionError("unexpected network, cache or worker activity"))
    monkeypatch.setattr(fetch, "cache", forbidden)
    monkeypatch.setattr(fetch.UPSTREAMS, "submit", forbidden)
    monkeypatch.setattr(socket, "getaddrinfo", forbidden)
    monkeypatch.setattr(socket.socket, "connect", forbidden)
    secret = "22-12345678-A-G"
    args = {"gene_lookup": {"gene": "HBB"}, "gene_search": {"query": secret},
            "protein_lookup": {"protein": "P68871"}, "protein_sequence": {"protein": "P68871"},
            "region_sequence": {"region": "22:12345678-12345678"}, "variant_annotate": {"variant": secret},
            "variant_normalize": {"variant": secret}, "clinvar_search": {"query": secret},
            "gnomad_variant": {"variant": secret}, "gnomad_constraint": {"gene": "HBB"},
            "structure_search": {"protein": "P68871"}, "pathways": {"protein": "P68871"},
            "compound_lookup": {"name": secret}, "pubmed_search": {"query": secret},
            **{k: {"study": "absent"} for k in ("rna_qc", "rna_expression", "scrna_cells", "scrna_composition",
                                               "rna_differential", "pathway_enrichment")},
            "spatial_qc": {"section": "absent"}, "spatial_spots": {"section": "absent"},
            "spatial_neighbors": {"section": "absent", "barcode": secret},
            "spatial_expression": {"section": "absent", "gene": secret},
            "spatial_autocorrelation": {"section": "absent", "gene": secret},
            "literature_network": {"network": "public-methods"}, "literature_paper": {"network": "public-methods", "paper": "W1"},
            "literature_path": {"network": "public-methods", "from_paper": "W1", "to_paper": "W2"},
            "literature_export": {"network": "public-methods", "papers": "W1"}}
    assert args.keys() == server.TOOLS.keys()
    with policy.mount(mode):
        for tool, params in args.items():
            reply = server.call_tool(tool, params, 4)
            if reply.get("isError"):
                assert reply["_meta"]["biomount/status"] in {"policy_denied", "local_miss"}
        with pytest.raises(policy.PolicyDenied):
            fetch.fetch_many([fetch.Request("https://rest.ensembl.org/info/data", "Ensembl REST", input_class="S0"),
                              fetch.Request("https://rest.ensembl.org/vep/homo_sapiens/id", "Ensembl VEP",
                                            input_class="S2", body=b"{}")])
    forbidden.assert_not_called()
    report = ledger.report(verify=True, variant=secret)
    assert report["allowed"] == report["matching_decisions"]["allow"] == 0
    assert report["matching_decisions"]["deny"] == 1 and report["denied"] > 1
    assert secret not in ledger.path().read_text()
    assert not CONFIG.cache_dir.exists()


def test_private_public_ids_and_worker_context(isolated, monkeypatch):
    wire_urls = []
    def wire(req, outgoing):
        wire_urls.append(outgoing.full_url)
        assert policy.current().mode == "private"
        obj = {"PropertyTable": {"Properties": [{"CID": 2244}]}}
        resp = io.BytesIO(json.dumps(obj).encode())
        resp.headers = {}
        return resp

    monkeypatch.setattr(fetch, "_open_request", wire)
    authorized = sample(allow_public_ids=True)
    args = {"cid": 2244}
    assert server.call_tool("compound_lookup", args, None, sample())["_meta"]["biomount/status"] == "policy_denied"
    for _ in range(2):
        reply = server.call_tool("compound_lookup", args, None, authorized)
        assert reply["structuredContent"]["cid"] == 2244
    for name, fields in (("compound_lookup", {"inchikey": "private-text"}), ("protein_lookup", {"protein": "ZZZUNKNOWN"}),
                         ("gene_lookup", {"gene": "22-12345678-A-G"}), ("pubmed_search", {"query": "HBB"})):
        assert server.call_tool(name, fields, None, authorized)["_meta"]["biomount/status"] == "policy_denied"
    with policy.mount("offline"):
        assert server.call_tool("compound_lookup", args, None, authorized)["_meta"]["biomount/status"] == "policy_denied"
    assert server.call_tool("compound_lookup", {**args, "mode": "open"}, None, sample()).get("isError")
    assert len(wire_urls) == 1
    assert (CONFIG.cache_dir / "private").stat().st_mode & 0o777 == 0o700
    assert ledger.report(verify=True)["allowed"] == 1


def test_ledger_concurrency_chain_and_tail(isolated):
    req = fetch.Request("https://example.invalid/query", "extension", body=b"private term", audit_inputs=("secret",))
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(lambda _: ledger.record(req, "test", "open", True), range(20)))
    file = ledger.path()
    assert ledger.report(verify=True, variant="secret")["matching_decisions"]["allow"] == 20
    assert ledger.report(verify=True, since="2100-01-01T00:00:00Z")["allowed"] == 0
    lines = file.read_bytes().splitlines(keepends=True)
    assert b"private term" not in b"".join(lines) and b"secret" not in b"".join(lines)
    for damaged in (lines[:-1], lines[:2] + lines[3:], [lines[1], lines[0], *lines[2:]],
                    [lines[0].replace(b'"allow"', b'"other"'), *lines[1:]]):
        file.write_bytes(b"".join(damaged))
        with pytest.raises(ValueError):
            ledger.report(verify=True)


def test_mode_cli_stdio_and_wait(isolated):
    project = isolated / "project.json"
    project.write_text(json.dumps(sample().spec()))
    env = {**os.environ, "BIOMOUNT_PROJECT": str(project), "BIOMOUNT_DATA_DIR": str(CONFIG.data_dir),
           "BIOMOUNT_EGRESS_LEDGER": str(ledger.path()), "BIOMOUNT_CACHE_DIR": str(CONFIG.cache_dir)}
    cmd = [sys.executable, "-m", "biomount", "--mode", "open"]
    run = subprocess.run(cmd + ["call", "pubmed_search", "--query", "private term", "--wait", "5"],
                         env=env, capture_output=True, text=True, timeout=10)
    assert run.returncode == 77 and "private mode" in run.stdout
    rpc = {"jsonrpc": "2.0", "id": 1, "method": "tools/call",
           "params": {"name": "pubmed_search", "arguments": {"query": "private term"}}}
    process = subprocess.run(cmd + ["serve"], env=env, input=json.dumps(rpc) + "\n", capture_output=True,
                             text=True, timeout=10, check=True)
    assert json.loads(process.stdout)["result"]["_meta"]["biomount/status"] == "policy_denied"
    bad = subprocess.run(cmd + ["serve"], env={**env, "BIOMOUNT_ENSEMBL_URL": "https://rest.ensembl.org"},
                         input="", capture_output=True, text=True, timeout=10)
    assert bad.returncode and "BIOMOUNT_ENSEMBL_URL" in bad.stderr
    assert "private term" not in ledger.path().read_text()


def test_redacted_snapshot_removes_inputs_from_entire_export(isolated):
    project = sample(genes=["HBB"])
    original = Snapshot(freeze(isolated / "full", project=project)["directory"])
    assert original.manifest["contains_sample_data"] and original.verify()
    data = freeze(isolated / "redacted", project=project, redact_sample=True)
    snap = Snapshot(data["directory"])
    assert snap.verify() and snap.manifest["sample_inputs_redacted"]
    assert not any(p.startswith(("sources/", "skills/")) for p in snap.files)
    for file in (isolated / "redacted").rglob("*"):
        if file.is_file():
            for marker in (b"research-group", b"12345678", b"HBB"):
                assert marker not in file.read_bytes()
                assert marker.decode() not in file.name
    assert any("annotation_status" in snap.read(p)[1].decode() for p in snap.files if p.startswith("records/"))


def test_private_mirror_ref_validation_stays_on_disk(isolated, monkeypatch):
    base = "http://127.0.0.1:5543"
    monkeypatch.setattr(CONFIG, "ensembl_url", base)
    monkeypatch.setenv("BIOMOUNT_ENSEMBL_URL", base)
    def mirror(req, outgoing):
        assert outgoing.full_url.startswith(base + "/")
        if req.url.endswith("/info/data"):
            data = {"releases": [115]}
        else:
            assert "/vep/homo_sapiens/region" in req.url
            data = []  # The controlled local adapter has no consequence for this record.
        resp = io.BytesIO(json.dumps(data).encode())
        resp.headers = {}
        return resp
    wire = Mock(side_effect=mirror)
    monkeypatch.setattr(fetch, "_open_request", wire)
    with policy.mount("private"):
        bad = server.call_tool("variant_annotate", {"variant": "11-5227002-C-A"}, None)["structuredContent"]
        assert bad["results"][0]["annotation_status"] == "ref_mismatch"
        wire.assert_not_called()
        ok = server.call_tool("variant_annotate", {"variant": "11-5227002-T-A"}, None)["structuredContent"]
        assert ok["results"][0]["annotation_status"] == "no_annotation"
    assert wire.call_count == 2
    assert ledger.report(verify=True, variant="11-5227002-T-A")["matching_decisions"]["allow"] == 1


def test_sample_gene_project_limits_otherwise_public_lookups(isolated, monkeypatch):
    forbidden = Mock(side_effect=AssertionError("unexpected network"))
    monkeypatch.setattr(fetch, "_open_request", forbidden)
    project = sample(genes=["HBB"], sample_derived=["genes"], allow_public_ids=True)
    assert server.call_tool("gene_lookup", {"gene": "HBB"}, None, project)["structuredContent"]["summary"] is None
    assert server.call_tool("compound_lookup", {"cid": 2244}, None, project)["_meta"]["biomount/status"] == "policy_denied"
    forbidden.assert_not_called()
