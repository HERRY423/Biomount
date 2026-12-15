"""The lazy mcpfs contract, exercised without a kernel mount or network."""

import hashlib
import json
import os
import subprocess
import sys
from unittest.mock import Mock

import pytest

from biomount import clinvar_variants, fetch, local, reference, resources, server
from biomount.config import CONFIG
from biomount.local import catalog
from biomount.projects import PROJECT_FORMAT, Project


@pytest.fixture(autouse=True)
def offline(tmp_path, monkeypatch):
    for key, value in dict(mode="offline", private=False, data_dir=tmp_path / "db", cache_dir=tmp_path / "cache",
                           ledger_path=str(tmp_path / "ledger"), reference_dir=None, l0_snapshot=None,
                           hgnc_tsv=None, clinvar_index=None, genes=("HBB",)).items():
        monkeypatch.setattr(CONFIG, key, value)
    http = Mock(side_effect=AssertionError("unexpected HTTP"))
    monkeypatch.setattr(fetch, "_http", http)
    yield
    http.assert_not_called()


def install(path, dataset, tsv, release="r1"):
    path.write_text(tsv)
    local._install(dataset, release, path, "https://example.org/release", None, False)


def rpc(method, *, dynamic=True, **params):
    return server.handle(method, params, [None], dynamic=dynamic)


def read(uri, **kwargs):
    return rpc("resources/read", uri=uri, **kwargs)


def test_stdio_templates_work_with_no_installed_releases(tmp_path):
    requests = [("resources/list", {}), ("resources/templates/list", {}),
                ("resources/read", {"uri": "bio://gene/TP53/record.json"}),
                ("resources/read", {"uri": "bio://region/GRCh38/chr11:5227001-5227003.fa"})]
    wire = "".join(json.dumps(dict(jsonrpc="2.0", id=n, method=m, params=p)) + "\n"
                   for n, (m, p) in enumerate(requests))
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_DATA_DIR=str(tmp_path / "db"), BIOMOUNT_CACHE_DIR=str(tmp_path / "cache"),
               BIOMOUNT_GENES="HBB", HOME=str(tmp_path))
    proc = subprocess.run([sys.executable, "-m", "biomount", "--mode", "offline", "serve", "--dynamic"],
                          env=env, input=wire, text=True, capture_output=True, timeout=30, check=True)
    replies = {row["id"]: row["result"] for row in map(json.loads, proc.stdout.splitlines())}
    assert len(replies[0]["resources"]) == 3 and "nextCursor" not in replies[0]
    assert {t["uriTemplate"] for t in replies[1]["resourceTemplates"]} == {
        "bio://gene/{symbol}/summary.md", "bio://gene/{symbol}/record.json",
        "bio://clinvar/{accession}", "bio://region/GRCh38/{interval}.fa"}
    assert json.loads(replies[2]["contents"][0]["text"])["gene"]["symbol"] == "TP53"
    assert replies[3]["contents"][0]["text"] == ">NC_000011.10:5227001-5227003:1\nCTC\n"
    assert replies[3]["_meta"]["biomount"] == {"assembly": "GRCh38", "privacy_class": "private"}


def test_no_enumeration_and_static_catalog_metadata(tmp_path, monkeypatch):
    install(tmp_path / "hgnc", "hgnc", "symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\n"
            "TP53\tTumor protein\tHGNC:11998\t7157\tENSG00000141510\tprotein-coding gene\n")
    catalog.build()
    uri = "bio://gene/TP53/summary.md"
    with local.pin_sources(("GRCh38",)):
        static = next(d for d in rpc("resources/list", dynamic=False)["resources"] if d["uri"] == uri)
        assert static["_meta"]["biomount"] == {"assembly": "GRCh38", "privacy_class": "private",
                                              "release": "gene-catalog:" + catalog.current_catalog().stem}
        for obj, name in ((catalog, "entries"), (catalog, "index_resources"), (resources, "_panel_tsv"),
                          (resources, "_panel_resources"), (resources, "gene_dossier")):
            monkeypatch.setattr(obj, name, Mock(side_effect=AssertionError(name)))
        page = rpc("resources/list")
        assert all(d["uri"].startswith("bio://about/") for d in page["resources"])
        assert "nextCursor" not in page
        assert not rpc("initialize")["capabilities"]["resources"]["subscribe"]
        assert read(uri)["_meta"] == static["_meta"] == read(uri, dynamic=False)["_meta"]
        assert read(uri)["contents"][0]["text"].startswith("# TP53")
        with pytest.raises(server.RpcError) as error:
            rpc("resources/list", cursor="bad")
        assert error.value.code == -32602
        with pytest.raises(server.RpcError):
            rpc("resources/subscribe", uri=uri)


def test_clinvar_exact_key_revision_and_pinned_release(tmp_path):
    # A second row with a gene resembling a VCV must never be picked by a text search.
    simple = "VariationID\tGeneSymbol\tClinicalSignificance\n2\tVCV000000003\tBenign\n"
    install(tmp_path / "summary", "clinvar", simple, "old")
    uri = "bio://clinvar/VCV000000002"
    assert read(uri)["_meta"]["biomount"] == {"privacy_class": "private", "release": "old"}
    with pytest.raises(server.RpcError):
        read("bio://clinvar/VCV000000003")
    vrs = "ga4gh:VA." + "a" * 32
    header = "\t".join((*clinvar_variants.COLUMNS, "VCV", "VRS_ID")) + "\n"
    row = f"1\t44\tGRCh38\t11\t5227002\tT\tA\tBenign\t-\t1\t-\tHBB\tVCV000000001.3\t{vrs}\n"
    install(tmp_path / "variants", "clinvar-variants", header + row)
    with local.pin_sources(("GRCh38",)):
        install(tmp_path / "variants", "clinvar-variants", header + row + row.replace("GRCh38", "GRCh37"), "r2")
        response = read("bio://clinvar/VCV000000001")
        assert response["_meta"]["biomount"] == {"privacy_class": "private", "release": "r1",
                                                  "assembly": "GRCh38", "vrs_id": vrs}
        payload = json.loads(response["contents"][0]["text"])
        assert payload["vcv"] == "VCV000000001.3" and payload["rows"][0]["genes"] == ["HBB"]
        assert payload["provenance"]["dataset"] == "clinvar-variants"
        with pytest.raises(server.RpcError) as error:
            read(uri)
        assert error.value.code == -32002 and error.value.data["status"] == "local_miss"
    response = read("bio://clinvar/VCV000000001")
    assert response["_meta"]["biomount"] == {"privacy_class": "private", "release": "r2"}
    assert len(json.loads(response["contents"][0]["text"])["rows"]) == 2


def test_conflicting_placements_have_no_inferred_allele_or_revision(tmp_path):
    header = "\t".join((*clinvar_variants.COLUMNS, "VRS_ID")) + "\n"
    rows = "".join(f"7\t44\tGRCh38\t11\t5227002\tT\t{alt}\tBenign\t-\t1\t-\tHBB\tga4gh:VA.{alt * 32}\n"
                   for alt in ("A", "G"))
    install(tmp_path / "variants", "clinvar-variants", header + rows)
    response = read("bio://clinvar/VCV000000007")
    payload = json.loads(response["contents"][0]["text"])
    assert "vrs_id" not in response["_meta"]["biomount"] and "vcv" not in payload
    assert {row["alt_vcf"] for row in payload["rows"][0]["source_rows"]} == {"A", "G"}


def test_only_verified_installed_bases_get_a_release(tmp_path, monkeypatch):
    bases = "N" * 10_001
    refget = "SQ." + reference.truncated(hashlib.sha512(bases.encode()))
    contig = reference.Contig("GRCh38", "7", "fixture", len(bases), refget)
    monkeypatch.setitem(reference.CONTIGS, ("GRCh38", "7"), contig)
    install(tmp_path / "fixture.fa", "reference:GRCh38", f">chr7\n{bases}\n")
    with local.pin_sources(("GRCh38",)):
        uri = "bio://region/GRCh38/chr7:2-10001.fa"
        assert read(uri)["_meta"]["biomount"]["release"] == "r1"
        assert "release" not in read("bio://region/GRCh38/chr11:5227001-5227003.fa")["_meta"]["biomount"]
        with pytest.raises(server.RpcError) as too_long:
            read("bio://region/GRCh38/chr7:1-10001.fa")
        assert too_long.value.code == -32002
        path = local.selected("reference:GRCh38").directory / "sequences" / refget
        path.write_text("corrupt")
        with pytest.raises(server.RpcError) as corrupt:
            read(uri)
        assert corrupt.value.code == -32603


def test_strict_local_only_paths_and_legacy_defaults(monkeypatch):
    assert rpc("resources/templates/list", dynamic=False)["resourceTemplates"] == resources.TEMPLATES
    assert any(d["uri"] == "bio://gene/HBB/record.json" for d in rpc("resources/list", dynamic=False)["resources"])
    uri = "bio://region/GRCh38/chr11:5227001-5227003.fa"
    with pytest.raises(server.RpcError):
        read(uri, dynamic=False)
    with pytest.raises(server.RpcError) as error:
        read("bio://region/GRCh38/chr7:140753300-140753400.fa")
    assert error.value.code == -32002 and error.value.data["status"] == "local_miss"
    assert read("bio://region/GRCh38/chr11:5227002-5227002.fa")["contents"][0]["text"].endswith("\nT\n")
    monkeypatch.setattr(CONFIG, "max_region_bp", 2)
    with pytest.raises(server.RpcError):
        read(uri)
    for path in ("gene/tp53/record.json", "gene/../summary.md", "gene/TP53/summary.md\n", "gene/%2F/summary.md",
                 "gene/" + "A"*65 + "/summary.md", "index/genes.tsv", "panel/genes.tsv", "clinvar/VCV000000000",
                 "clinvar/VCV000000001.1", "clinvar/VCV000001", "region/GRCh37/chr11:1-2.fa", "region/GRCh38/chr23:1-2.fa",
                 "region/GRCh38/chr1:01-2.fa", "region/GRCh38/chr1:1-10001.fa", "region/GRCh38/chr1:2-1.fa",
                 "region/GRCh38/chrMT:999999999-999999999.fa"):
        with pytest.raises(server.RpcError) as error:
            read("bio://" + path)
        assert error.value.code == -32002 and error.value.data is None
    with pytest.raises(server.RpcError) as error:
        read(["bio://about/status.json"])
    assert error.value.code == -32602


def test_dynamic_is_mount_scoped(monkeypatch):
    project = Project.parse({"format": PROJECT_FORMAT, "name": "local", "assembly": "GRCh38", "genes": ["HBB"]})
    reply = server.handle("resources/read", {"uri": project.prefix + "project.json"}, [None], project=project)
    assert reply["_meta"] == {"biomount": {"privacy_class": "private"}}
    for kwargs in ({"snapshot": object()}, {"project": project, "snapshot": object()}):
        with pytest.raises(ValueError, match="dynamic"):
            server.serve_stdio(dynamic=True, **kwargs)
    with monkeypatch.context() as scoped:
        scoped.setattr(CONFIG, "l0_snapshot", "unused")
        with pytest.raises(ValueError, match="dynamic"):
            server.serve_stdio(dynamic=True)
    for mode in ("open", "private"):
        monkeypatch.setattr(CONFIG, "mode", mode)
        with pytest.raises(ValueError, match="offline"):
            server.serve_stdio(dynamic=True)
        with pytest.raises(ValueError, match="offline"):
            rpc("resources/list")
        reply = server.handle("resources/templates/list", {"dynamic": True}, [None])
        assert reply["resourceTemplates"] == resources.TEMPLATES

def test_scoped_templates_never_query_an_ambient_gene(tmp_path, monkeypatch):
    from biomount import snapshots, workspace
    project = Project.parse({"format": PROJECT_FORMAT, "name": "panel", "assembly": "GRCh38", "genes": ["HBB"]})
    before = snapshots.freeze(tmp_path / "frozen", ["TP53"])["directory"]
    now = snapshots.freeze(tmp_path / "frozen", ["HBB"])["directory"]
    view = tmp_path / "comparison"
    workspace.build(before, now, view)
    snapshot = snapshots.Snapshot(now)
    compare = workspace.Workspace(view)
    blocked = Mock(side_effect=AssertionError("escaped scoped resource reader"))
    monkeypatch.setattr(server, "read_dynamic_resource", blocked)
    for scope in ({"project": project}, {"snapshot": snapshot}, {"snapshot": compare}):
        def query(method, **params):
            return server.handle("resources/" + method, params, [None], dynamic=True, **scope)
        assert len(query("list")["resources"]) == 1
        assert {t["uriTemplate"] for t in query("templates/list")["resourceTemplates"]} == {
            "bio://gene/{symbol}/summary.md", "bio://gene/{symbol}/record.json"}
        uri = "bio://gene/HBB/record.json"
        result = query("read", uri=uri)
        item, = result["contents"]
        assert item["uri"] == uri and "HBB" in item["text"]
        if "snapshot" in scope:
            assert item["text"].encode() == snapshot.read("gene/HBB/record.json")[1]
        assert result["_meta"]["biomount"] == {"privacy_class": "private"}
        for extra in ("gene/TP53/record.json", "gene/../record.json", "clinvar/VCV000000001",
                      "region/GRCh38/chr11:5227001-5227003.fa"):
            with pytest.raises(server.RpcError) as exc:
                query("read", uri="bio://" + extra)
            assert exc.value.code == -32002
    blocked.assert_not_called()


def test_live_templates_do_not_pin_mutable_aliases():
    with catalog.pin(follow_updates=True):
        for uri in ("bio://gene/HBB/record.json", "bio://clinvar/VCV000000001",
                    "bio://region/GRCh38/chr11:5227001-5227003.fa"):
            assert resources.resource_kind(uri) == "live"
