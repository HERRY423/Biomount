import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from unittest.mock import Mock

import pytest

from biomount import fetch, policy, server
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.local import ADAPTERS, active_versions, load
from biomount.projects import PROJECT_FORMAT, Project
from biomount.snapshots import Snapshot, freeze


@pytest.fixture
def store(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "datasets")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "egress.jsonl"))
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "private", False)
    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(CONFIG, "prefer", "local")
    return tmp_path


def install(root, name, text, release="fixture-1"):
    raw = root / (name + "-" + release + ".tsv")
    raw.write_bytes(text.encode())
    return main(["data", "install", name, "--input", str(raw), "--release", release,
                 "--source-url", f"https://example.invalid/releases/{name}"])


HGNC = ("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tprev_symbol\tuniprot_ids\n"
        "HBB\tHemoglobin beta\tHGNC:4827\t3043\tENSG00000244734\tOLDHB\tP68871\n")


def test_database_adapters_and_offline_snapshot(store, monkeypatch):
    blocked = Mock(side_effect=AssertionError("local query reached transport"))
    monkeypatch.setattr(fetch, "_http", blocked)
    assert install(store, "hgnc", HGNC) == 0
    assert install(store, "mane", "symbol\tHGNC_ID\tEnsembl_nuc\tRefSeq_nuc\tMANE_status\n"
                   "HBB\tHGNC:4827\tENST00000335295.4\tNM_000518.5\tMANE Select\n") == 0
    columns = ADAPTERS["gnomad-constraint"][1]
    assert install(store, "gnomad-constraint", "\t".join(columns) + "\n" +
                   "HBB\tENSG00000244734\tTX1\ttrue\t0.2\t0.3\t0.1\t0.5\t3\t10\t0.8\t1.2\t0.9\n") == 0
    assert install(store, "uniprot-human", "\t".join(ADAPTERS["uniprot-human"][1]) + "\n" +
                   "P68871\treviewed\tHBB_HUMAN\tHemoglobin subunit beta\tHBB\t9606\t4\tMVHL\n") == 0
    assert install(store, "reactome", "P68871\tR-HSA-1\thttps://example.invalid/1\tExample pathway\tTAS\tHomo sapiens\n") == 0
    assert install(store, "clinvar", "VariationID\tGeneSymbol\tClinicalSignificance\tRS# (dbSNP)\tAssembly\tChromosome\tStart\tStop\n"
                   "123\tHBB\tPathogenic\t334\tGRCh37\t11\t2\t2\n123\tHBB\tPathogenic\t334\tGRCh38\t11\t3\t3\n") == 0
    assert main(["data", "verify"]) == 0
    def call(name, **args):
        return server.call_tool(name, args, None)["structuredContent"]

    for mode in ("open", "private", "offline"):
        with policy.mount(mode):
            gene = call("gene_lookup", gene="HGNC:4827")
            assert gene["mane"][0]["refseq_transcript"] == "NM_000518.5"
            assert set(gene["provenance"]["data_versions"]["datasets"]) == {"mane", "hgnc"}
            assert gene["provenance"]["backend"] == "local"
            assert not call("gene_lookup", gene="HBB", build="GRCh37")["mane"]
            assert call("gene_search", query="OLDHB")["results"][0]["symbol"] == "HBB"
            assert call("protein_lookup", protein="HBB")["length"] == 4
            assert "MVHL" in call("protein_sequence", protein="P68871", with_provenance=True)["text"]
            assert call("pathways", protein="HBB")["results"][0]["st_id"] == "R-HSA-1"
            assert call("gnomad_constraint", gene="HBB")["LOEUF"] == 0.5
            for term in ("HBB[gene]", "rs334", "123", "VCV000000123"):
                result = call("clinvar_search", query=term)
                assert result["total_matches"] == 1 and result["results"][0]["grch38_location"] == "11:3-3"
    project = Project.parse({"format": PROJECT_FORMAT, "assembly": "GRCh38", "genes": ["HBB"], "name": "panel",
                             "privacy": "offline", "proteins": ["P68871"]})
    snap = Snapshot(freeze(store / "snapshot", project=project)["directory"])
    assert snap.verify() and not any(p.endswith(".sqlite") for p in snap.files)
    gene = json.loads(snap.read("gene/HBB/record.json")[1])
    assert gene["clinvar_counts"]["pathogenic"] == 1
    assert all(entry["status"] == "ok" for entry in gene["components"].values())
    assert "gnomad-constraint" in snap.manifest["data_versions"]["by_record"]["gene/HBB/record.json"]["datasets"]
    blocked.assert_not_called()


def test_version_switch_failure_and_independent_rebuild(store):
    assert install(store, "hgnc", HGNC, "first") == 0
    first = load("hgnc", "first")
    assert install(store, "hgnc", HGNC, "identical") == 0
    assert load("hgnc", "identical").version["index_sha256"] == first.version["index_sha256"]
    assert install(store, "hgnc", "broken header", "new") == 1
    assert install(store, "hgnc", HGNC.replace("beta", "different"), "first") == 1
    assert active_versions() == {"hgnc": "identical"}
    assert main(["data", "use", "hgnc", "first"]) == 0
    first.index.write_bytes(b"damaged")
    assert main(["data", "verify", "hgnc"]) == 1


def test_concurrent_installs_keep_both_versions_and_pin_each_query(store):
    mane = "symbol\tHGNC_ID\tEnsembl_nuc\tRefSeq_nuc\tMANE_status\nHBB\tHGNC:4827\tTX1\tNM_1\tMANE Select\n"
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(install, store, "hgnc", HGNC), pool.submit(install, store, "mane", mane)]
        assert all(j.result() == 0 for j in jobs)
    assert set(active_versions()) == {"mane", "hgnc"}
    from biomount.local import selected
    fetch.start_call(None)
    assert selected("hgnc").meta["release"] == "fixture-1"
    assert install(store, "hgnc", HGNC, "second") == 0
    assert selected("hgnc").meta["release"] == "fixture-1"
    fetch.start_call(None)
    assert selected("hgnc").meta["release"] == "second"


def test_pull_requires_terms_offline_and_compressed_import(store, monkeypatch):
    blocked = Mock(side_effect=AssertionError("unexpected HTTP request"))
    monkeypatch.setattr(fetch, "_open_request", blocked)
    assert main(["data", "pull", "hgnc", "--release", "fixture"]) == 1
    assert main(["--mode", "offline", "data", "pull", "hgnc", "--release", "fixture", "--accept-terms"]) == 77
    assert not CONFIG.data_dir.exists()
    path = store / "input.data"
    path.write_bytes(gzip.compress(HGNC.encode(), mtime=0))
    assert main(["data", "install", "hgnc", "--release", "compressed", "--input", str(path),
                 "--source-url", "https://example.invalid/hgnc.gz"]) == 0
    assert main(["data", "verify", "hgnc"]) == 0
    blocked.assert_not_called()


def test_managed_reference_checks_entire_chromosome_and_versions(store, monkeypatch):
    import hashlib
    from biomount import reference
    dna = "ACGGTACG"
    contig = reference.Contig("GRCh38", "22", "TEST.1", len(dna),
                             "SQ." + reference.truncated(hashlib.sha512(dna.encode())))
    for key in ("22", "TEST.1"):
        monkeypatch.setitem(reference.CONTIGS, ("GRCh38", key), contig)
    name = "reference:GRCh38"
    assert install(store, name, ">TEST.1\n" + dna + "\n", "r1") == 0
    assert install(store, name, ">TEST.1\nAAAAAAAA\n", "bad") == 1
    assert main(["data", "verify", name]) == 0
    with policy.mount("offline"):
        r = server.call_tool("region_sequence", {"region": "22:2-4", "with_provenance": True}, None)["structuredContent"]
        assert r["text"].splitlines()[1] == "CGG"
        assert r["provenance"]["data_versions"]["datasets"][name]["release"] == "r1"


def test_public_identifiers_in_bulk_files(store):
    # A current approved symbol takes precedence over a previous symbol in another record.
    source = HGNC + "OLDHB\tExample approved name\tHGNC:2\t2\tENSG00000000002\t\t\n"
    assert install(store, "hgnc", source) == 0
    with policy.mount("private"):
        assert server.call_tool("gene_lookup", {"gene": "OLDHB"}, None)["structuredContent"]["hgnc_id"] == "HGNC:2"
    fields = "\t".join(ADAPTERS["uniprot-human"][1])
    assert install(store, "uniprot-human", fields + "\ninvalid accession\treviewed\tEX\tExample\tHBB\t9606\t1\tM\n") == 1
    assert "uniprot-human" not in active_versions()
