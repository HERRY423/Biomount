import gzip
import io
import json
from pathlib import Path
from unittest.mock import Mock

import pytest

from biomount import fetch, ledger, policy, server
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.local import active_versions, load, verify
from biomount.local import literature
from biomount.projects import Project
from biomount.snapshots import Snapshot, freeze

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "sample/vep-mane.inciteful.json"
PROJECT = ROOT / "examples/vep-mane.project.json"
VEP, MANE = "W2417483443", "W4224014283"


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger.jsonl"))
    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(CONFIG, "private", False)
    fetch.start_call(None)
    return tmp_path


def test_rank_semantics_paper_identifiers_and_scoped_exports(isolated, monkeypatch):
    meta = literature.install([SOURCE], "r1")
    monkeypatch.setattr(CONFIG, "prefer", "remote")
    project = Project.load(PROJECT)
    def query(tool, **args):
        return server.call_tool("literature_" + tool, {"network": "vep-mane", **args}, 1, project)

    result = query("network", analysis="important", limit=2)["structuredContent"]
    assert result["upstream"]["graph"]["papers"] == 9202
    assert (result["scope"], result["captured_count"], result["returned_count"]) == ("captured_results", 12, 2)
    row = result["rows"][0]
    assert row["rank"] == 1 and row["page_rank"] > 0 and "score" not in row
    assert row["num_cited_by"] != row["bibliographic_metadata"]["cited_by_count"]
    assert result["provenance"]["data_versions"]["datasets"]["inciteful"]["files"] == meta["files"]
    fast = query("network", analysis="similar")["structuredContent"]
    assert fast["upstream"]["graph"]["papers"] is None and "score" in fast["rows"][0]
    filtered = query("network", analysis="network_similar")["structuredContent"]
    assert filtered["upstream"]["filters"]["title_any"] and "similarity" in filtered["rows"][0]
    assert query("network", analysis="references")["_meta"]["biomount/status"] == "local_miss"
    for ident in ("https://doi.org/10.1186/S13059-016-0974-4", "PMID:27268795", "PMC4893825", VEP):
        assert query("paper", paper=ident)["structuredContent"]["paper"]["openalex_id"] == VEP
    unresolved = query("paper", paper="W4400114956")["structuredContent"]
    assert not unresolved["metadata_resolved"] and unresolved["paper"]["is_retracted"] is None
    assert query("export", papers=VEP+"\nW4400114956")["_meta"]["biomount/status"] == "local_miss"
    result = query("export", papers=MANE+"\n27268795\nPMC9007741", format="ris", with_provenance=True)["structuredContent"]
    assert result["text"].count("TY  - ") == 2 and result["text"].index("s41586") < result["text"].index("s13059")
    assert query("path", from_paper=VEP, to_paper="W4400114956")["_meta"]["biomount/status"] == "local_miss"
    for a, b in ((VEP, MANE), (MANE, VEP)):
        found = query("path", from_paper=a, to_paper=b)["structuredContent"]
        assert found["paths"] == [[a, b]] and found["upstream"]["hops"] == [1]
        assert found["edges"] == [{"citing": MANE, "cited": VEP}]
    assert not server.TOOLS["literature_network"].schema()["annotations"]["openWorldHint"]
    assert server.call_tool("literature_network", {"network": "other"}, 1, project)["_meta"]["biomount/status"] == "local_miss"
    assert not ledger.path().exists()


def test_project_freeze_redaction_and_offline_portability(isolated, monkeypatch):
    literature.install([SOURCE], "r1")
    project = Project.load(PROJECT)
    record = "literature/vep-mane/network.json"
    frozen = Snapshot(freeze(isolated / "snapshots", project=project)["directory"])
    frozen.verify()
    assert freeze(isolated / "snapshots", project=project)["snapshot_id"] == frozen.id
    monkeypatch.setattr(CONFIG, "data_dir", isolated / "empty")
    data = json.loads(frozen.read(record)[1])
    assert len(data["papers"]) == 54 and len(data["publication_gaps"]) == 2
    assert all("abstract" not in p for p in data["papers"])
    assert frozen.manifest["evidence"][record] and "Inciteful" in frozen.manifest["source_notices"]
    assert frozen.read("literature/vep-mane/references.bib")[1].count(b"@") == 52
    assert frozen.read("literature/vep-mane/references.ris")[1].count(b"TY  - ") == 52
    sensitive = Project.parse({**project.spec(), "sample_derived": ["literature"]})
    redacted = Snapshot(freeze(isolated / "redacted", project=sensitive, redact_sample=True)["directory"])
    redacted.verify()
    assert redacted.manifest["contains_sample_data"] and not json.loads(redacted.read("evidence.json")[1])["records"]
    assert all(b"vep-mane" not in redacted.read(p)[1] for p in redacted.files)
    assert not ledger.path().exists()


def test_atomic_install_aliases_and_incomplete_captures(isolated):
    first = literature.install([SOURCE], "r1")
    bundle = json.loads(SOURCE.read_bytes())
    net = bundle["networks"][0]
    path = isolated / "other.json.gz"
    def write():
        path.write_bytes(gzip.compress(json.dumps(bundle).encode(), mtime=0))
    net["connections"][0]["edges"].clear()
    write()
    with pytest.raises(ValueError, match="explicit citation edge"):
        literature.install([path], "invalid")
    assert active_versions() == {"inciteful": "r1"} and not (CONFIG.data_dir / "inciteful/invalid").exists()
    net["connections"][0]["paths"] = []
    net["connections"][0]["provenance"]["hops"] = []
    net["name"] = "second"
    write()
    with pytest.raises(ValueError, match="same release"):
        literature.install([path], "r1")
    assert load("inciteful", "r1").meta["files"] == first["files"]
    literature.ranking("vep-mane", "important", 1)   # pins r1 for this call
    literature.install([SOURCE, path], "r2")
    assert len(literature.available()) == 1
    fetch.start_call(None)
    verify(load("inciteful", "r2"))
    assert {n["network"] for n in literature.available()} == {"vep-mane", "second"}
    assert literature.connection("second", VEP, MANE)["paths"] == []
    with pytest.raises(ValueError, match="duplicate"):
        literature.install([SOURCE, SOURCE], "repeated")
    net["rankings"]["important"]["provenance"]["seeds"].pop()
    write()
    with pytest.raises(ValueError, match="network seeds"):
        literature.install([path], "bad-seeds")
    assert active_versions()["inciteful"] == "r2"


@pytest.mark.parametrize("mode", ["private", "offline"])
def test_capture_cannot_send_research_interests(isolated, monkeypatch, mode):
    forbidden = Mock(side_effect=AssertionError("unexpected wire or cache"))
    monkeypatch.setattr(fetch, "_open_request", forbidden)
    monkeypatch.setattr(fetch, "cache", forbidden)
    project = Project.parse({**Project.load(PROJECT).spec(), "privacy": mode, "allow_public_ids": True})
    with policy.mount(project=project):
        assert main(["data", "capture-inciteful", "--name", "demo", "--seed", VEP,
                     "--title-any", "private-term", "--output", str(isolated / "out.json")]) == 77
    forbidden.assert_not_called()
    assert not (isolated / "out.json").exists()
    assert ledger.report(verify=True)["allowed"] == 0
    assert "private-term" not in ledger.path().read_text() and VEP not in ledger.path().read_text()


def test_capture_stateless_http_contract_and_citation_rows(isolated, monkeypatch):
    # The official endpoint supports 2025 Streamable HTTP; direct references use OpenAlex's row schema.
    net = json.loads(SOURCE.read_bytes())["networks"][0]
    by_kind = {kind: {r["openalex_id"]: r for batch in net["publications"] for r in batch[kind]["rows"]}
               for kind in ("papers", "bibtex", "ris")}
    methods, splits = [], []
    def wire(req, outgoing):
        assert req.url == literature.ENDPOINT and req.source == "Inciteful" and req.input_class == "S3"
        msg = json.loads(outgoing.data)
        methods.append(msg["method"])
        assert outgoing.get_header("Accept") == "application/json, text/event-stream"
        if msg["method"] == "initialize":
            result = {"protocolVersion": "2025-11-25"}
        elif msg["method"] == "notifications/initialized":
            assert "id" not in msg
            response = io.BytesIO()
            response.headers = {}
            return response
        else:
            assert outgoing.get_header("Mcp-protocol-version") == "2025-11-25"
            args = msg["params"]["arguments"]
            tool = msg["params"]["name"]
            if tool == "find_similar_papers":
                capture_result = {**net["rankings"]["similar"], "rows": net["rankings"]["similar"]["rows"][:1]}
            elif tool == "explore_citation_network":
                header = net["rankings"]["important"]["provenance"]
                capture_result = {"analysis": "references", "provenance": {**header, "method": "global cited_by_count", "total": 116},
                                  "truncated": False, "rows": [by_kind["papers"][VEP]]}
            elif tool == "connect_papers":
                capture_result = net["connections"][0]
            else:
                kind = args.get("format", "papers")
                ids = args["ids"]
                truncated = kind == "papers" and len(ids) > 2
                if truncated:
                    splits.append(ids)
                rows = [by_kind[kind][k] for k in ids[:1] if k in by_kind[kind]] if truncated else [by_kind[kind][k] for k in ids]
                capture_result = {"rows": rows, "truncated": truncated, "unresolved": [], "format": kind}
            result = {"structuredContent": capture_result}
        body = json.dumps({"jsonrpc": "2.0", "id": msg["id"], "result": result}).encode()
        if msg["method"] == "initialize":
            response = io.BytesIO(body)
            response.headers = {"Content-Type": "application/json"}
        else:
            response = io.BytesIO(b": keepalive\r\n\r\ndata: \n\n" + b'event: message\ndata: {"jsonrpc":"2.0","method":"notifications/progress"}\n\n'
                                  + b"event: message\r\ndata: " + body + b"\r\n\r\n")
            response.headers = {"Content-Type": "text/event-stream; charset=utf-8"}
        return response
    monkeypatch.setattr(fetch, "_open_request", wire)
    dest = isolated / "captured.json"
    args = ["data", "capture-inciteful", "--name", "captured", "--seed", VEP, "--seed", MANE,
            "--connect", VEP, MANE, "--analysis", "references", "--limit", "1", "--output", str(dest)]
    assert main(args) == 0 and splits and methods[:2] == ["initialize", "notifications/initialized"]
    assert main(args) == 1  # existing validated output survives a repeated capture
    output = json.loads(dest.read_text())["networks"][0]
    assert all(not part["papers"]["truncated"] for part in output["publications"])
    assert all("abstract" not in paper for part in output["publications"] for paper in part["papers"]["rows"])
    literature.install([dest], "r1")
    assert literature.ranking("captured", "references", 1)["rows"][0]["paper_id"] == VEP
    assert ledger.report(verify=True)["allowed"] == len(methods)


def test_cross_batch_bibtex_key_collisions_and_ambiguous_doi(isolated):
    bundle = json.loads(SOURCE.read_bytes())
    net = bundle["networks"][0]
    first, second = net["publications"][:2]
    original, other = first["bibtex"]["rows"][0], second["bibtex"]["rows"][0]
    old_key = original["entry"].split("{", 1)[1].split(",", 1)[0]
    other["entry"] = other["entry"].split("{", 1)[0] + "{" + old_key + "," + other["entry"].split(",", 1)[1]
    second["papers"]["rows"][0]["doi"] = first["papers"]["rows"][0]["doi"]
    src = isolated / "collision.json"
    src.write_text(json.dumps(bundle))
    literature.install([src], "test")
    result = literature.project_files("vep-mane")["record"]
    change = result["bibtex_key_changes"][other["openalex_id"]]
    assert change == {"provider_key": old_key, "export_key": old_key + "_" + other["openalex_id"]}
    entry = literature.citations("vep-mane", [other["openalex_id"]], "bibtex")
    assert entry.startswith("@article{" + change["export_key"] + ",")
    with pytest.raises(fetch.LocalMiss, match="unique"):
        literature.paper("vep-mane", first["papers"]["rows"][0]["doi"])
