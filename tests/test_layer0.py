import hashlib
import json
import socket
import time
from unittest.mock import Mock

import pytest

from benchmarks import fixture
from biomount import fetch, local_knowledge, server
from biomount.config import CONFIG, privacy_mode
from biomount.projects import Project
from biomount.snapshots import Snapshot, freeze


def private(monkeypatch, tmp_path):
    monkeypatch.setattr(CONFIG, "private", True)
    for name in ("l0_snapshot", "l0_snapshot_id", "reference_dir", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, name, None)
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "absent-cache")
    forbidden = Mock(side_effect=AssertionError("private query crossed the network/cache boundary"))
    monkeypatch.setattr(fetch, "cache", forbidden)
    monkeypatch.setattr(fetch, "_http", forbidden)
    monkeypatch.setattr(socket, "getaddrinfo", forbidden)
    return forbidden


def test_cold_private_hits_and_misses(monkeypatch, tmp_path, capsys):
    forbidden = private(monkeypatch, tmp_path)
    from biomount.__main__ import main
    cases = {"gene_lookup": {"gene": "HGNC:4827"}, "gene_search": {"query": "hemoglobin"},
             "region_sequence": {"region": "11:5227002-5227002:-1"}, "protein_lookup": {"protein": "P68871"},
             "variant_annotate": {"variant": "11-5227002-T-A"}, "variant_normalize": {"variant": "11-5227002-T-A"},
             "protein_sequence": {"protein": "P68871"}, "clinvar_search": {"query": "confidential-test-term"},
             "gnomad_variant": {"variant": "rs334"}, "gnomad_constraint": {"gene": "HBB"},
             "structure_search": {"protein": "P68871"}, "pathways": {"protein": "P68871"},
             "compound_lookup": {"cid": 1}, "pubmed_search": {"query": "confidential-test-term"},
             **{k: {"study": "absent"} for k in ("rna_qc", "rna_expression", "scrna_cells", "scrna_composition",
                                                "rna_differential", "pathway_enrichment")},
             "spatial_qc": {"section": "absent"}, "spatial_spots": {"section": "absent"},
             "spatial_neighbors": {"section": "absent", "barcode": "confidential-test-term"},
             "spatial_expression": {"section": "absent", "gene": "confidential-test-term"},
             "spatial_autocorrelation": {"section": "absent", "gene": "confidential-test-term"},
             "literature_network": {"network": "absent"}, "literature_paper": {"network": "absent", "paper": "W1"},
             "literature_path": {"network": "absent", "from_paper": "W1", "to_paper": "W2"},
             "literature_export": {"network": "absent", "papers": "W1"}}
    assert cases.keys() == server.TOOLS.keys()
    for tool, args in cases.items():
        before = time.monotonic()
        reply = server.call_tool(tool, args, 4)
        assert time.monotonic()-before < 5
        assert reply.get("_meta", {}).get("biomount/status") != "pending"
        if tool in {"gene_lookup", "gene_search", "region_sequence", "variant_normalize", "variant_annotate"}:
            assert not reply.get("isError")
        else:
            assert reply["_meta"]["biomount/status"] == "local_miss"
    assert len(local_knowledge.catalog()[0]) == 40
    assert main(["check"]) == 0
    assert main(["read", "bio://about/status.json"]) == 0
    assert main(["warm", "HBB"]) == 0
    assert "confidential-test-term" not in capsys.readouterr().err
    with pytest.raises(server.RpcError) as exc:
        server.handle("resources/read", {"uri": "bio://gene/UNLISTED/record.json"}, [None])
    assert exc.value.data["status"] == "local_miss"
    assert not CONFIG.cache_dir.exists()
    forbidden.assert_not_called()
    with pytest.raises(ValueError):
        privacy_mode("locla")


def test_custom_hgnc_tsv(monkeypatch, tmp_path):
    private(monkeypatch, tmp_path)
    file = tmp_path / "complete-set.tsv"
    data = ("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\talias_symbol\tstatus\n"
            "SYN\tExample\tHGNC:123\t987\tENSG001\tSPECIAL\tApproved\n"
            "OLD\tWithdrawn\tHGNC:987\t\t\t\tEntry Withdrawn\n").encode()
    file.write_bytes(data)
    monkeypatch.setattr(CONFIG, "hgnc_tsv", str(file))
    s = server.call_tool("gene_search", {"query": "SPECIAL"}, 4)["structuredContent"]
    assert [r["symbol"] for r in s["results"]] == ["SYN"]
    assert s["provenance"]["data_versions"]["local_gene_catalog_sha256"] == hashlib.sha256(data).hexdigest()
    assert server.call_tool("gene_lookup", {"gene": "HGNC:987"}, 4)["_meta"]["biomount/status"] == "local_miss"


def test_explicit_frozen_knowledge_and_refreeze(monkeypatch, tmp_path):
    run = fixture.build(tmp_path / "synthetic", tmp_path / "fixture.sqlite")
    forbidden = private(monkeypatch, tmp_path)
    monkeypatch.setattr(CONFIG, "l0_snapshot", run["directory"])
    monkeypatch.setattr(CONFIG, "l0_snapshot_id", run["snapshot_id"])
    r = server.call_tool("variant_annotate", {"variant": "NC_000011.10:5227001:T:A"}, 4)["structuredContent"]
    assert r["results"][0]["existing_ids"] == ["fixture_matched"]
    assert r["provenance"]["data_versions"]["layer0_data_origin"] == "synthetic-fixture"
    assert r["provenance"]["data_versions"]["layer0_snapshot_id"] == run["snapshot_id"]
    assert "GATPQKLY" in server.call_tool("protein_sequence", {"protein": "HBB"}, 4)["content"][0]["text"]
    assert server.call_tool("variant_annotate", {"variant": "11-5227002-T-A", "build": "GRCh37"}, 4
                            )["structuredContent"]["results"][0]["annotation_status"] == "local_miss"
    project = Project.parse({"format": "biomount.project.v1", "name": "refreeze", "assembly": "GRCh38",
                             "genes": ["HBB"], "variants": ["11-5227002-T-A"], "proteins": ["P68871"]})
    new = Snapshot(freeze(tmp_path / "copy", project=project)["directory"])
    new.verify()
    assert new.manifest["data_origin"] == "local-knowledge"
    row = json.loads(new.read("gene/HBB/record.json")[1])
    assert row["gene"]["name"] == "SIMULATED HBB"
    assert row["provenance"]["data_versions"]["layer0_snapshot_id"] == run["snapshot_id"]
    forbidden.assert_not_called()
    monkeypatch.setattr(CONFIG, "l0_snapshot_id", "0"*64)
    with pytest.raises(ValueError, match="digest mismatch"):
        local_knowledge.prepare()
