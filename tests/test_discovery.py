import hashlib
import json
import shutil

import pytest

from biomount import discovery, policy, snapshots
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.projects import Project
from biomount.snapshots import Snapshot


@pytest.fixture(autouse=True)
def offline(tmp_path, monkeypatch):
    for key, value in (("data_dir", tmp_path / "data"), ("cache_dir", tmp_path / "cache"),
                       ("ledger_path", tmp_path / "egress.jsonl"), ("reference_dir", None), ("l0_snapshot", None)):
        monkeypatch.setattr(CONFIG, key, value)
    with policy.mount("offline"):
        yield


def write_plan(tmp, data, choices, **settings):
    raw = json.dumps(data, ensure_ascii=False, indent=2).encode() + b"\n"
    (tmp / "wide.json").write_bytes(raw)
    plan = {"format": discovery.INPUT_FORMAT, "project": {"name": "case", "assembly": "GRCh38", **settings},
            "sources": [{"file": "wide.json", "providers": ["BioMCP", "NCBI PubMed"], **choices}]}
    path = tmp / "plan.json"
    path.write_text(json.dumps(plan))
    return path, raw


def test_local_identity_aliases_and_ambiguous_build(tmp_path):
    rows = [{"id": "chr11:g.5227002T>A", "genome_build": "GRCh38"},
            {"id": "NC_000011.10:5227001:T:A"}, {"id": "11-5227002-C-A", "genome_build": "GRCh38"},
            {"id": "11-5227002-T-A"}, {"id": "11-5227002-T-A", "genome_build": "GRCh37"},
            {"id": "11-5227002-T-A", "genome_build": "GRCh38", "build_ambiguous": True},
            {"id": "NC_000001.11:10000:C:T"}, {"id": "p.Glu7Val", "genome_build": "GRCh38"}]
    message = {"jsonrpc": "2.0", "id": 7, "result": {"structuredContent": {"results": rows}}}
    path, _ = write_plan(tmp_path, message, {"entity": "variant"})
    out = tmp_path / "project"
    result = discovery.ingest(path, out)
    assert (result["alleles"], result["unresolved"]) == (1, 6)
    items = json.loads((out / "discovery.json").read_bytes())["sources"][0]["candidates"]
    assert items[0]["vrs_id"] == items[1]["vrs_id"]
    assert items[0]["ref_check"] == "match" and items[0]["spdi"] == "NC_000011.10:5227001:T:A"
    assert {i.get("reason") for i in items} >= {"ref_mismatch", "local_miss", "assembly_mismatch", "ambiguous_source_assembly"}
    assert discovery.ingest(path, out) == result


def test_inline_build_cannot_override_source_or_enclosing_object(tmp_path):
    value = "GRCh38:11-5227002-T-A"
    rows = {"records": [{"build": "hg19", "variant": {"id": value}},
                        {"reference_assembly": "GRCh38", "id": "hg19:11-5227002-T-A"},
                        {"id": "NC_000011.9:5227001:T:A"}, {"id": value}]}
    pointers = ["/records/0/variant/id", "/records/1/id", "/records/2/id", "/records/3/id"]
    plan, raw = write_plan(tmp_path, rows, {"assembly": "GRCh38", "select": [
        {"kind": "variant", "pointer": p} for p in pointers]})
    result = discovery.ingest(plan, tmp_path / "project")
    assert (result["alleles"], result["unresolved"]) == (1, 3)
    source, = json.loads((tmp_path / "project/discovery.json").read_bytes())["sources"]
    assert [x["status"] for x in source["candidates"]] == ["unresolved"] * 3 + ["selected"]
    assert discovery.allele_id(value, "GRCh38", "hg38") == "11-5227002-T-A"
    with pytest.raises(ValueError, match="assembly_mismatch"):
        discovery.allele_id(value, "GRCh38", "hg19")
    # Verification independently replays even a forged candidate whose VRS is otherwise valid.
    source["candidates"] = [{**source["candidates"][-1], "pointer": pointers[0]}]
    with pytest.raises(ValueError, match="assembly"):
        discovery.verify_source(source, raw, "GRCh38")


def test_all_explicit_assembly_declarations_before_freeze(tmp_path):
    allele = "11-5227002-T-A"
    value = "hg38:" + allele
    rows = [
        {"genome_build": "GRCh37", "id": allele},
        {"genome_build": "GRCh37", "id": value},
        {"genome_build": "GRCh37", "id": "hg19:" + allele},
        {"genome_build": "GRCh38.p14", "id": value},
        {"id": value, "canonical_spdi": "NC_000011.9:5227001:T:A"},
        {"id": "hg19:" + allele, "canonical_spdi": "NC_000011.10:5227001:T:A"},
        {"id": value, "sequence_accession": "NC_000001.11"},
        {"id": value, "source_build": "hg19"}]
    choices = [{"kind": "variant", "pointer": f"/{i}/id"} for i in range(len(rows))]
    choices[5]["pointer"] = "/5/canonical_spdi"
    choices[-1]["assembly_pointer"] = "/7/source_build"
    plan, raw = write_plan(tmp_path, rows, {"select": choices})
    result = discovery.ingest(plan, tmp_path / "project")
    assert result["alleles"] == 1 and result["unresolved"] == 7
    project = Project.load(result["project"])
    snap = Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
    assert snap.verify() == snap.id
    source, = json.loads(snap.read("discovery.json")[1])["sources"]
    accepted, = [c for c in source["candidates"] if c["status"] == "selected"]
    assert accepted["pointer"] == "/3/id"
    for i in (0, 1, 2, 4, 5, 6, 7):
        source["candidates"] = [{**accepted, **choices[i]}]
        with pytest.raises(ValueError):
            discovery.verify_source(source, raw, "GRCh38")
    source["candidates"] = [{**accepted, "refget": "SQ.wrong"}]
    with pytest.raises(ValueError, match="reference"):
        discovery.verify_source(source, raw, "GRCh38")


def test_raw_bytes_portable_snapshot_and_redaction(tmp_path):
    public = {"results": [{"pmid": "1671712"}], "notes": "sensitive discovery marker"}
    body = {"jsonrpc": "2.0", "id": 2, "result": {"content": [{"type": "text", "text": json.dumps(public)}]}}
    path, raw = write_plan(tmp_path, body, {"select": [{"kind": "paper", "pointer": "/results/0/pmid"}]},
                           sample_derived=["papers"])
    bundle = tmp_path / "bundle"
    discovery.ingest(path, bundle)
    moved = tmp_path / "moved"
    bundle.rename(moved)
    project = Project.load(moved / "project.json")
    assert project.privacy == "offline"
    source = "sources/" + hashlib.sha256(raw).hexdigest() + ".bin"
    full = Snapshot(snapshots.freeze(tmp_path / "snapshots", project=project)["directory"])
    full.verify()
    assert full.read(source)[1] == raw
    assert {"BioMCP", "PubMed"} <= full.manifest["source_notices"].keys()
    links = json.loads(full.read("evidence.json")[1])["discovery_links"]
    assert [(x["pointer"], x["record"]) for x in links] == [("/results/0/pmid", "paper/1671712/record.json")]
    redacted = Snapshot(snapshots.freeze(tmp_path / "redacted", project=project, redact_sample=True)["directory"])
    assert redacted.verify()
    assert "discovery.json" not in redacted.files and source not in redacted.files
    assert all(b"1671712" not in redacted.read(p)[1] and b"sensitive discovery marker" not in redacted.read(p)[1]
               for p in redacted.files)
    (moved / source).write_bytes(raw + b" ")
    with pytest.raises(ValueError, match="source digest"):
        snapshots.freeze(tmp_path / "tampered", project=project)
    with pytest.raises(ValueError, match="damaged"):
        discovery.ingest(path, moved)
    assert not list((tmp_path / "tampered").glob("[0-9a-f]*"))


def test_direct_cli_and_provider_errors(tmp_path, capsys):
    path, _ = write_plan(tmp_path, {"symbol": "HBB"}, {"entity": "gene"})
    raw = tmp_path / "wide.json"
    out = tmp_path / "bundle"
    assert main(["project", "ingest", "--from-biomcp", "gene", str(raw), "--name", "case", "--assembly",
                 "GRCh38", "--sample-derived", "--out", str(out)]) == 0
    assert Project.load(out / "project.json").sample_derived == ("genes",)
    for value in ({"result": {"isError": True, "content": []}, "jsonrpc": "2.0"},
                  {"_meta": {"not_found": True}, "symbol": "HBB"}, {"error": {}, "symbol": "HBB"}):
        raw.write_text(json.dumps(value))
        with pytest.raises(ValueError):
            discovery.ingest(path, tmp_path / "failed")
    raw.unlink()
    raw.symlink_to(out.parent.parent)
    with pytest.raises(ValueError, match="escapes"):
        discovery.ingest(path, tmp_path / "failed")
    assert not (tmp_path / "failed").exists()


def test_retraction_from_independent_release_and_stable_baseline(tmp_path):
    pmid = "1671712"
    path, _ = write_plan(tmp_path, {"results": [{"pmid": pmid, "is_retracted": False}]}, {"entity": "article"})
    bundle = tmp_path / "case"
    discovery.ingest(path, bundle)
    project = Project.load(bundle / "project.json")

    def release(tag, correction, publication="Journal Article"):
        xml = (f"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>{pmid}</PMID><Article>"
               f"<PublicationTypeList><PublicationType>{publication}</PublicationType></PublicationTypeList></Article>"
               f"<CommentsCorrectionsList><CommentsCorrections RefType='{correction}'><PMID>12345</PMID>"
               "</CommentsCorrections></CommentsCorrectionsList></MedlineCitation></PubmedArticle></PubmedArticleSet>")
        file = tmp_path / (tag + ".xml")
        file.write_text(xml)
        assert main(["data", "install", "pubmed-records", "--input", str(file), "--release", tag,
                     "--source-url", "https://pubmed.ncbi.nlm.nih.gov/1671712/"]) == 0

    release("before", "RetractionOf", "Retraction of Publication")
    baseline = Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
    shutil.rmtree(bundle)
    release("after", "RetractionIn")
    out = tmp_path / "monitor"
    for _ in range(2):
        assert main(["recheck", str(baseline.root), "--against", "current", "--out", str(out)]) == 1
    report = json.loads((out / "drift.json").read_bytes())
    item = next(i for i in report["items"] if i["rule"] == "literature.retraction")
    assert (item["from"], item["to"], item["status"], item["material"]) == (False, True, "CONTRADICTED", True)
    assert item["versions"]["from"]["release"] == "before" and item["versions"]["to"]["release"] == "after"
    from biomount import advisory
    from biomount.advisory_audit import Index
    updated = Snapshot(out / "snapshots" / report["current"]["snapshot_id"])
    feed = advisory.build(baseline, updated, "papers", "2026-12-02", public=True)
    notice, = feed["advisories"]
    assert notice["database_specific"]["severity"] == "RETRACTED"
    assert notice["affected"][0]["package"]["name"] == "PMID:1671712"
    assert Index(feed).scan(baseline)["summary"]["matches"] == 1
    assert Index(feed).scan(updated)["summary"]["already_current"] == 1
    assert baseline.verify() == baseline.id
    assert len(list((out / "reports").iterdir())) == 1
    assert len(list((out / "receipts").glob("*.json"))) == 2
