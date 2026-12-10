import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import pytest

from biomount import fetch, projects, server, snapshots


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "hematology.project.json"


def test_live_project_path_reads_and_subscriptions_use_one_index(monkeypatch):
    from biomount.resources import subscribable
    project = projects.Project.parse({"format": projects.PROJECT_FORMAT, "name": "indexed", "assembly": "GRCh38",
                                      "genes": [f"G{i:04d}" for i in range(1800)]})
    enumerations = []
    groups = projects.Project.groups
    def count_groups(self):
        enumerations.append(self.name)
        yield from groups(self)
    monkeypatch.setattr(projects.Project, "groups", count_groups)
    monkeypatch.setattr(projects, "acquire", lambda kind, key, assembly: {"gene": {"symbol": key}})
    monkeypatch.setattr("biomount.local.catalog.current_catalog", lambda: None)
    for _ in range(3):
        for key in ("G1799", "G0000", "G0850"):
            uri = project.prefix + f"gene/{key}/record.json"
            assert subscribable(uri, project)
            assert json.loads(project.read(uri, fetch.start_call(None))[1])["gene"]["symbol"] == key
    assert not subscribable(project.prefix + "gene/NONE/record.json", project)
    assert enumerations == ["indexed"]


def test_project_listing_and_selection():
    spec = projects.Project.load(EXAMPLE).spec()
    project = projects.Project.parse({**spec, "assembly": "GRCh37", "genes": ["hbb", "HBB"],
                                      "variants": ["chr11:5227002:T:A", "11-5227002-T-A"]})
    assert project.genes == ("HBB",) and project.variants == ("11-5227002-T-A",)
    catalog = server.handle("resources/list", {}, [None], project=project)["resources"]
    assert len(catalog) == 9 and all(r["uri"].startswith(project.prefix) for r in catalog)
    assert server.handle("tools/list", {}, [None], project=project)["tools"]
    assert server.handle("skills/list", {}, [None], project=project)["skills"]
    read = lambda path: server.handle("resources/read", {"uri": project.prefix + path}, [None], project=project)["contents"][0]["text"]
    variant = "variant/GRCh37/11-5227002-T-A/annotation.json"
    with patch.object(projects, "variant_annotate", return_value={"results": []}) as query:
        assert json.loads(read(variant))["results"] == []
        query.assert_called_once_with({"variant": "11-5227002-T-A", "build": "GRCh37"})
    assert variant in [r["path"] for r in json.loads(read("evidence.json"))["records"]]
    with pytest.raises(server.RpcError):
        read("gene/UNDECLARED/record.json")
    for bad in ({"assembly": "hg19"}, {"genes": "HBB"}, {"name": "a/b"}, {"typo": []}, {"genes": ["nul"]},
                {"variants": ["rs334"]}, {"variants": ["11-0-T-A"]}, {"proteins": ["HBB"]}):
        with pytest.raises(ValueError):
            projects.Project.parse({**spec, **bad})


def test_project_freezes_fasta_and_variant_evidence(tmp_path):
    project = projects.Project.parse({**projects.Project.load(EXAMPLE).spec(), "genes": []})
    cache = fetch.Cache(tmp_path / "cache.sqlite")
    fasta = b">fixture\nAAAA\n"
    def fixture(req):
        if req.url.endswith("/info/data"):
            return b'{"releases":[113]}'
        if req.url.endswith(".fasta"):
            return fasta
        if req.url.endswith("/sequence/region/human"):
            return b'[{"seq":"C","query":"11:5227002..5227002:1"}]'
        raise AssertionError(req.url)
    with patch.object(fetch, "_cache", cache), patch.object(fetch, "_http", side_effect=fixture), \
            patch.object(projects, "_releases", return_value={}):
        frozen = snapshots.freeze(tmp_path / "store", project=project)
    cache._db.close()
    snap = snapshots.Snapshot(frozen["directory"])
    assert snap.verify() == frozen["snapshot_id"]
    assert snap.read("protein/P68871/sequence.fasta")[1] == fasta
    record = json.loads(snap.read("protein/P68871/evidence.json")[1])
    assert record["sha256"] == hashlib.sha256(fasta).hexdigest()
    annotation = json.loads(snap.read("variant/GRCh38/11-5227002-T-A/annotation.json")[1])
    assert annotation["results"][0]["annotation_status"] == "ref_mismatch"
    sources = annotation["provenance"]["sources"]
    assert any(s["url"].endswith("/info/data") for s in sources)
    assert any(s["input_class"] == "S2" and "body" not in s and s["payload_mac"] for s in sources)
    assert annotation["provenance"]["data_versions"]["ensembl_release"] == 113
