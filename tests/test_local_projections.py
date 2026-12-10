"""Local population slices, materialized gene files and the offline VEP protocol."""
import gzip
import csv
import json
import shutil
import sqlite3
from concurrent.futures import ThreadPoolExecutor
from contextvars import copy_context
import sys
import subprocess
from unittest.mock import Mock

import pytest

from biomount import fetch, policy, resources, server, tools
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.local import active_versions, catalog, vep
from biomount.projects import PROJECT_FORMAT, Project
from biomount.snapshots import Snapshot, freeze


@pytest.fixture
def store(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "db")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "egress.jsonl"))
    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(CONFIG, "private", False)
    monkeypatch.setattr(CONFIG, "prefer", "local")
    monkeypatch.setattr(fetch, "_http", Mock(side_effect=AssertionError("unexpected network request")))
    fetch.start_call(None)
    return tmp_path


def install(tmp, name, src, release="test-1"):
    raw = tmp / "input"
    raw.write_text(src)
    assert main(["data", "install", name, "--input", str(raw), "--source-url", "https://example.org/release",
                 "--release", release]) == 0


VCF = """##fileformat=VCFv4.2
##reference=GRCh38
##INFO=<ID=AC,Number=A,Type=Integer,Description="count">
##INFO=<ID=AN,Number=1,Type=Integer,Description="number">
##INFO=<ID=AF,Number=A,Type=Float,Description="frequency">
##INFO=<ID=nhomalt,Number=A,Type=Integer,Description="homozygotes">
#CHROM POS ID REF ALT QUAL FILTER INFO
chr11 5227001 . C G . PASS AC=7;AN=100;AF=.07
chr11 5227002 rs123456 T A,C . PASS AC=1,2;AN=100;AF=.01,.02;nhomalt=0,1
chr11 5227003 rs234567 C A . . AC=3;AN=100;AF=.03
"""


def slice_data(store, *, content=VCF, release="panel", stratum="exome", region=None, extra=()):
    source = store / "sites.gz"
    with gzip.open(source, "wt") as out:
        out.write("\n".join(line if line.startswith("##") else line.replace(" ", "\t") for line in content.splitlines()) + "\n")
    if region is None:
        bed = store / "panel.bed"
        bed.write_text("chr11\t5227001\t5227003\n")
        region = ["--bed", str(bed)]
    return main(["data", "slice", "gnomad", "--input", str(source), "--release", release, "--dataset", "gnomad_r4",
                 "--stratum", stratum, "--source-url", "https://example.org/sites.vcf", *region, *extra])


def freq(variant):
    return server.call_tool("gnomad_variant", {"variant": variant}, None)


def test_population_projection_is_allele_specific_and_coverage_aware(store):
    assert slice_data(store) == 0
    with policy.mount("offline"):
        value = freq("11-5227002-T-C")["structuredContent"]
        assert value["exome"]["ac"] == 2 and value["exome"]["homozygote_count"] == 1
        assert value["exome"]["filters"] == [] and value["genome"] is None
        assert value["combined"] == dict(ac=None, an=None, af=None, method="not_local")
        assert value["provenance"]["backend"] == "local" and value["gnomad_sites_release"] == "panel"
        assert "ambiguous" in freq("rs123456")["content"][0]["text"]
        assert freq("rs234567")["structuredContent"]["exome"]["filters"] is None
        assert freq("11-5227001-C-G")["_meta"]["biomount/status"] == "local_miss"
    assert main(["data", "verify", "gnomad-sites:gnomad_r4:exome"]) == 0
    assert slice_data(store, release="bad", content=VCF.replace("AC=1,2;", "AC=1;")) == 1
    assert slice_data(store, release="samples", content=VCF.replace("#CHROM POS ID REF ALT QUAL FILTER INFO",
                              "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT sample")) == 1
    assert slice_data(store, release="wrong-build", content=VCF.replace("GRCh38", "GRCh37")) == 1
    assert active_versions()["gnomad-sites:gnomad_r4:exome"] == "panel"
    assert slice_data(store, release="other-release", stratum="genome") == 0
    with policy.mount("private"):
        assert "different provider releases" in freq("11-5227002-T-C")["content"][0]["text"]


def test_equivalent_repeat_alleles_at_import_query_and_freeze(store):
    from biomount.drift_capture import enrich
    head = VCF[:VCF.index("chr11")]
    shifted = "chr1 40819441 rs201 C CCTC . PASS AC=3;AN=100;AF=.03\n"
    left = "chr1 40819438 rs202 T TCTC . PASS AC=3;AN=100;AF=.03\n"
    other = "chr1 40819441 rs203 CCTC C . PASS AC=4;AN=100;AF=.04\n"
    bed = store / "repeat.bed"
    # Neither shifted VCF starts in this BED. The justified alleles overlap it.
    bed.write_text("chr1\t40819437\t40819438\n")
    opts = {"region": ["--bed", str(bed)], "extra": ["--complete-regions"], "stratum": "joint"}
    assert slice_data(store, content=head + shifted + left + other, **opts) == 0
    with policy.mount("offline"):
        results = [freq(s)["structuredContent"] for s in (
            "rs201", "rs202", "1-40819438-T-TCTC", "1-40819441-C-CCTC", "NC_000001.11:40819441::CTC")]
        assert {r["vrs_id"] for r in results} == {results[-1]["vrs_id"]}
        assert all(r["rsids"] == ["rs201", "rs202"] and r["combined"]["ac"] == 3 for r in results)
        assert freq("NC_000001.11:40819438:CTC:")["structuredContent"]["combined"]["ac"] == 4
        record = enrich("variant", "1-40819441-C-CCTC", "GRCh38", {"results": [results[-1]]})
        assert record["population_frequency"]["combined"]["ac"] == 3
    assert slice_data(store, release="conflict", content=head + shifted + left.replace("AC=3", "AC=5"), **opts) == 1
    assert active_versions()["gnomad-sites:gnomad_r4:joint"] == "panel"


def test_negative_requires_reference_whole_region_and_no_unknown_allele(store):
    from biomount.local import sites
    from biomount.drift_compare import _af
    bed = store / "coverage.bed"
    bed.write_text("chr11\t5227001\t5227002\nchr1\t40819437\t40819438\nchr1\t1000\t1010\n")
    head = VCF[:VCF.index("chr11")]
    opts = {"region": ["--bed", str(bed)], "extra": ["--complete-regions"], "stratum": "joint"}
    assert slice_data(store, content=head, **opts) == 0
    with policy.mount("offline"):
        def find(vid):
            return sites.lookup(sites.installed("gnomad_r4"), {"dataset": "gnomad_r4", "reference_assembly": "GRCh38"},
                                vid, None, partial=True)
        assert freq("11-5227002-T-G")["structuredContent"]["found"] is False
        for vid in ("1-40819438-T-TCTC", "11-5227001-CT-C", "1-1002-A-G"):
            assert find(vid)["found"] is None and _af(find(vid), "joint") is None
        bed.write_text("chr1\t40819437\t40819447\n")
        assert slice_data(store, release="wide", content=head, **opts) == 0
        fetch.start_call(None)
        assert _af(find("1-40819441-C-CCTC"), "joint") == "absent"
        # An unresolved symbolic record whose END crosses the BED precludes a negative.
        assert slice_data(store, release="symbolic", content=head +
                          "chr1 40000000 . C <DEL> . PASS AC=1;AN=50;END=40819447\n", **opts) == 0
        fetch.start_call(None)
        assert find("1-40819441-C-CCTC")["found"] is None


def test_legacy_slice_recovers_shifted_hits_and_abstains_on_unproven_absence(store):
    from biomount.local import _install, load, verify
    meta = {"assembly": "GRCh38", "dataset": "gnomad_r4", "stratum": "joint", "complete_regions": True,
            "regions": {"1": [[40819435, 40819455]]}, "input_sha256": "sha256:" + "1" * 64, "data_version": "r4"}
    pop = {"ac": 4, "an": 100, "af": .04}
    source = store / "legacy.jsonl"
    source.write_text(json.dumps(meta) + "\n" + json.dumps(["1-40819441-C-CCTC", ["rs201"], pop, None]) + "\n")
    name = "gnomad-sites:gnomad_r4:joint"
    _install(name, "old", source, "https://example.org/sites", None, False)
    verify(load(name, "old"))
    with policy.mount("offline"):
        assert freq("1-40819438-T-TCTC")["structuredContent"]["combined"]["ac"] == 4
        assert freq("rs201")["structuredContent"]["variant"] == "1-40819438-T-TCTC"
        assert freq("1-40819438-TCTC-T")["_meta"]["biomount/status"] == "local_miss"


def test_project_regions_and_authoritative_joint_counts(store):
    install(store, "gene-spans:GRCh38", '#!genome-build GRCh38\n11\tEnsembl\tgene\t5227002\t5227003\t.\t-\t.\tgene_id "ENSG00000244734.2"; gene_name "HBB";\n')
    spec = store / "project.json"
    spec.write_text(json.dumps({"format": PROJECT_FORMAT, "name": "blood", "assembly": "GRCh38", "genes": ["HBB"]}))
    args = ["--project", str(spec)]
    assert slice_data(store, stratum="joint", region=args, extra=["--complete-regions"]) == 0
    with policy.mount("offline"):
        assert freq("11-5227002-T-C")["structuredContent"]["combined"] == dict(ac=2, an=100, af=.02, method="gnomad_joint")
        assert freq("11-5227002-T-G")["structuredContent"]["found"] is False
        assert freq("11-5227001-C-G")["_meta"]["biomount/status"] == "local_miss"
    assert slice_data(store, content=VCF.replace("GRCh38", "GRCh37"), region=args) == 1


def test_stale_catalog_is_reported_and_live_reads_follow_active_source(store):
    fields = "symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\n"
    def hgnc(name):
        return fields + f"HBB\t{name}\tHGNC:4827\t3043\tENSG00000244734\tprotein-coding gene\n"
    install(store, "hgnc", hgnc("First"), "a")
    catalog.build()
    project = Project.parse({"format": PROJECT_FORMAT, "name": "test", "assembly": "GRCh38", "genes": ["HBB"]})
    with policy.mount("offline"), catalog.pin(follow_updates=True):
        assert catalog.current_catalog()
        install(store, "hgnc", hgnc("Second"), "b")
        assert catalog.current_catalog() is None
        assert resources._status()["gene_catalog"]["release_mismatches"] == {"hgnc": {"catalog": "a", "selected": "b"}}
        assert main(["data", "verify", "gene-catalog"]) == 1
        uri = project.prefix + "gene/HBB/record.json"
        assert json.loads(project.read(uri, fetch.start_call(None))[1])["gene"]["name"] == "Second"
        assert not project.has_resource(project.prefix + "gene/HBB/live.json")
        catalog.build()
        assert catalog.current_catalog() and main(["data", "verify", "gene-catalog"]) == 0
        assert project.has_resource(project.prefix + "gene/HBB/live.json")


def test_project_freeze_holds_release_across_registry_switch(store, monkeypatch):
    from biomount import snapshots
    header = "symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\n"
    for version in ("a", "b"):
        rows = (f"{symbol}\t{version}-{symbol}\tHGNC:{i}\t{i}\t\tprotein-coding gene\n"
                for i, symbol in enumerate(["HBB", "MYH7"], 1))
        install(store, "hgnc", header + "".join(rows), version)
    assert main(["data", "use", "hgnc", "a"]) == 0
    catalog.build()
    project = Project.parse({"format": PROJECT_FORMAT, "name": "lock", "assembly": "GRCh38", "genes": ["HBB", "MYH7"]})
    capture = snapshots._capture_record
    def switch_after_hbb(kind, key, assembly, allow_miss):
        value = capture(kind, key, assembly, allow_miss)
        if key == "HBB":
            with ThreadPoolExecutor(1) as operator:
                assert operator.submit(main, ["data", "use", "hgnc", "b"]).result() == 0
        return value
    monkeypatch.setattr(snapshots, "_capture_record", switch_after_hbb)
    with policy.mount("offline"):
        for expected in ("a", "b"):
            snap = Snapshot(freeze(store / "snapshots", project=project)["directory"])
            assert snap.verify() == snap.id
            lock = snap.manifest["release_lock"]
            assert (lock["gene_catalog_sha256"] is not None) == (expected == "a")
            for symbol in project.genes:
                record = json.loads(snap.read(f"gene/{symbol}/record.json")[1])
                assert record["gene"]["name"] == f"{expected}-{symbol}"
                assert record["provenance"]["data_versions"]["datasets"]["hgnc"] == lock["datasets"]["hgnc"]


def test_catalog_files_are_local_size_exact_and_mount_pinned(store):
    rows = ["symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\tmane_select"]
    rows += [f"G{i:03d}\tSample {i}\tHGNC:{i+1}\t{i+1}\t\tprotein-coding gene\t" for i in range(512)]
    rows += ["HBB\tHémoglobine\tHGNC:4827\t3043\tENSG00000244734\tprotein-coding gene\tENST00000335295.4|NM_000518.5",
             "NONCODING\tRNA\tHGNC:801\t801\t\tnon-coding RNA\t", "PCDH@\tGene\tHGNC:802\t802\t\tprotein-coding gene\t"]
    install(store, "hgnc", "\n".join(rows) + "\n")
    assert main(["data", "build-catalog"]) == 0
    with catalog.pin(), policy.mount("open"):
        page = server.handle("resources/list", {}, [None])
        page2 = server.handle("resources/list", {"cursor": page["nextCursor"]}, [None])
        all_rows = page["resources"] + page2["resources"]
        assert len({v["uri"] for v in all_rows}) == 2*514 + 4 + len(catalog.INDEX_COLUMNS) and "nextCursor" not in page2
        for name in catalog.INDEX_COLUMNS:
            uri = "bio://index/" + name
            listing = next(r for r in page["resources"] if r["uri"] == uri)
            value = server.handle("resources/read", {"uri": uri}, [None])
            content, = value["contents"]
            assert value["ttlMs"] > 30_000 and content["mimeType"] == catalog.TSV
            assert listing["size"] == len(content["text"].encode())
            table = list(csv.DictReader(content["text"].splitlines(), delimiter="\t"))
            assert len(table) == 514 and [r["symbol"] for r in table] == sorted(r["symbol"] for r in table)
            row = next(r for r in table if r["symbol"] == "HBB")
            if name == "genes.tsv":
                assert row["mane_ensembl"] == "ENST00000335295.4" and row["start"] == ""
            else:
                assert row["status"] == "not_local"
                if name == "clinvar_counts.tsv":
                    assert row["pathogenic"] == ""
        for name in ("record.json", "summary.md"):
            uri = "bio://gene/HBB/" + name
            text = resources.read_resource(uri, fetch.start_call(None))[1]
            assert len(text.encode()) == next(r["size"] for r in all_rows if r["uri"] == uri)
        record = json.loads(resources.read_resource("bio://gene/HBB/record.json", fetch.start_call(None))[1])
        assert record["gene"]["mane"][0]["refseq_transcript"] == "NM_000518.5"
        assert record["components"]["protein"]["status"] == "not_local"
        assert json.loads(resources.read_resource("bio://about/releases.json", fetch.start_call(None))[1])["scope"] == "local_gene_catalog"
        assert resources.read_resource("bio://gene/PCDH@/summary.md", fetch.start_call(None))[1].startswith("# PCDH@")
        with pytest.raises(resources.ResourceNotFound):
            resources.read_resource("bio://gene/NONCODING/record.json", fetch.start_call(None))
        p = Project.parse({"format": PROJECT_FORMAT, "name": "p", "assembly": "GRCh38", "genes": ["HBB"], "privacy": "offline"})
        assert len([r for r in p.list_resources() if r["uri"].endswith("/live.json")]) == 1
        with pytest.raises(resources.ResourceNotFound):
            p.read(p.prefix+"gene/G001/live.json", fetch.start_call(None))
        snap = Snapshot(freeze(store / "snapshots", project=p)["directory"])
        snap.verify()
        data = json.loads(snap.read("gene/HBB/record.json")[1])
        assert data["gene"] == record["gene"]
        assert data["provenance"]["data_versions"]["gene_catalog_sha256"] == catalog.current_catalog().stem
        first = catalog.current_catalog()
        install(store, "hgnc", "\n".join(rows).replace("Hémoglobine", "Hemoglobin") + "\n", "test-2")
        assert main(["data", "build-catalog"]) == 0
        assert catalog.current_catalog() == first
    with pytest.raises(server.RpcError):
        server.handle("resources/list", {"cursor": page["nextCursor"]}, [None])
    assert catalog.current_catalog() != first
    assert main(["data", "verify", "gene-catalog"]) == 0


def test_legacy_catalog_views_and_session_reader(store, monkeypatch):
    install(store, "hgnc", "symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\n"
            "HBB\tBeta\tHGNC:4827\t3043\tENSG00000244734\tprotein-coding gene\n")
    catalog.build()
    path = catalog.current_catalog()
    expected = {name: catalog.read_index(path, name) for name in catalog.INDEX_COLUMNS}
    # Old installations have exactly the genes table. Preserve their pointer and bytes on read.
    old = path.with_name("legacy.tmp")
    shutil.copyfile(path, old)
    with sqlite3.connect(old) as db:
        db.execute("DROP TABLE views")
    db.close()
    digest = catalog._hash(old).split(":")[1]
    old.rename(path.parent / (digest + ".sqlite"))
    (path.parent / "active.json").write_text(json.dumps({"sha256": digest}))
    opened = Mock(wraps=catalog._connect)
    monkeypatch.setattr(catalog, "_connect", opened)
    monkeypatch.setenv("BIOMOUNT_CATALOG_MMAP_MIB", "8")
    with catalog.pin(), ThreadPoolExecutor(4) as pool:
        old = catalog.current_catalog()
        jobs = [pool.submit(copy_context().run, catalog.read, old, "HBB", "record.json") for _ in range(12)]
        assert all(json.loads(job.result()[1])["gene"]["hgnc_id"] == "HGNC:4827" for job in jobs)
        # All four threads must be able to hold and query different connections at the same time.
        from threading import Barrier
        gate = Barrier(4, timeout=3)
        def concurrent_read():
            with catalog._connection(old) as db:
                gate.wait()
                assert db.execute("SELECT count(*) FROM genes").fetchone() == (1,)
                return id(db), db.execute("PRAGMA mmap_size").fetchone()[0]
        readers = [pool.submit(copy_context().run, concurrent_read) for _ in range(4)]
        mappings = dict(job.result() for job in readers)
        assert len(mappings) == 4 and 0 < sum(mappings.values()) <= 8 * 1024**2
        workers = opened.call_count
        assert 1 <= workers <= 4
        with catalog._connection(old) as db:
            with pytest.raises(sqlite3.OperationalError, match="readonly"):
                db.execute("DELETE FROM genes")
        assert {name: catalog.read_index(old, name) for name in catalog.INDEX_COLUMNS} == expected
        assert opened.call_count == workers + 1
        assert catalog._hash(old) == "sha256:" + digest
    with pytest.raises(sqlite3.ProgrammingError):
        db.execute("SELECT 1")
    monkeypatch.setenv("BIOMOUNT_CATALOG_MMAP_MIB", "0")
    with catalog._connection(old) as unmapped:
        assert unmapped.execute("PRAGMA mmap_size").fetchone() == (0,)
    monkeypatch.setenv("BIOMOUNT_CATALOG_MMAP_MIB", "-1")
    with pytest.raises(ValueError, match="BIOMOUNT_CATALOG_MMAP_MIB"):
        with catalog.pin():
            pass


def test_vep_local_and_rest_share_projection_and_verify_each_alt(store, monkeypatch):
    args = {"variant": "11-5227002-T-A,11-5227002-G-A", "all_transcripts": True}
    result = {"id": "biomount_0", "input": "11 5227002 biomount_0 T A . . .", "assembly_name": "GRCh38",
              "seq_region_name": "11", "start": 5227002, "end": 5227002, "allele_string": "T/A/G",
              "transcript_consequences": [{"transcript_id": "ENST1", "variant_allele": "A", "mane_select": "NM_1.1",
                                          "hgvsc": "ENST1:c.20A>T", "hgvsp": "ENSP1:p.Glu7Val",
                                          "consequence_terms": ["missense_variant"]},
                                         {"transcript_id": "ENST2", "variant_allele": "G", "mane_select": "NM_2.2"}]}
    def remote(reqs):
        data = json.loads(reqs[0].body)
        return [[{"query": r, "seq": "T"} for r in data["regions"]]] if "regions" in data else [[result]]

    monkeypatch.setattr(tools, "fetch_many", remote)
    live = server.call_tool("variant_annotate", args, None)["structuredContent"]["results"]
    monkeypatch.setattr(vep, "configured", lambda assembly: {"assembly": assembly})
    local_batch = Mock(return_value=[{**result, "input": result["input"].replace(" ", "\t")}])
    monkeypatch.setattr(vep, "annotate", local_batch)
    monkeypatch.setattr(tools, "fetch_many", Mock(side_effect=AssertionError("local worker called HTTP")))
    with policy.mount("offline"):
        local = server.call_tool("variant_annotate", args, None)["structuredContent"]["results"]
    assert local == live
    assert [r["annotation_status"] for r in local] == ["annotated", "ref_mismatch"]
    assert [tx["allele"] for tx in local[0]["transcripts"]] == ["A"]
    assert len(local_batch.call_args.args[1]) == 1
    with policy.mount("private"):
        limited = server.call_tool("variant_annotate", {"variant": "rs123,NM_000518.5:c.20A>T"}, None)
    assert [r["annotation_status"] for r in limited["structuredContent"]["results"]] == ["local_miss"] * 2


def test_worker_coalesces_slow_retries_and_preserves_batch_boundaries(store):
    script = store / "framed.py"
    script.write_text("import json, os, sys, time\nfor line in sys.stdin:\n time.sleep(.12)\n print(json.dumps([{'pid':os.getpid(), 'batch':json.loads(line)}]), flush=True)\n")
    engine = vep.Engine({})
    engine.start = lambda: setattr(engine, "proc", subprocess.Popen([sys.executable, "-u", str(script)],
                                   stdin=subprocess.PIPE, stdout=subprocess.PIPE))
    def batch(lines):
        return engine.result(lines, engine.submit(lines))

    try:
        fetch.start_call(.01)
        with pytest.raises(fetch.Pending):
            batch(["one"])
        fetch.start_call(None)
        a = batch(["one"])[0]
        b = batch(["two"])[0]
        assert a["pid"] == b["pid"] and (a["batch"], b["batch"]) == (["one"], ["two"])
        assert batch(["one"])[0] == a
    finally:
        engine.pool.shutdown()
        engine.stop()


def test_vep_resolves_only_local_coordinate_aliases(store, monkeypatch):
    assert slice_data(store) == 0
    monkeypatch.setattr(vep, "configured", lambda build: {"assembly": build})
    worker = Mock(return_value=[])
    monkeypatch.setattr(vep, "annotate", worker)
    with policy.mount("private"):
        r = server.call_tool("variant_annotate", {"variant": "rs123456,rs234567,NC_000011.10:g.5227002T>A"}, None)
    rows = r["structuredContent"]["results"]
    assert [r["annotation_status"] for r in rows] == ["ambiguous_rsid", "local_miss", "local_miss"]
    assert rows[1]["input_resolution"]["coordinate"] == "11-5227003-C-A"
    assert rows[2]["input_resolution"]["spdi_input"] == "NC_000011.10:5227001:T:A"
    assert len(worker.call_args.args[1]) == 2


def test_joint_fields_are_read_from_the_matching_alt(store):
    content = VCF.replace("#CHROM", '##INFO=<ID=AC_joint,Number=A,Type=Integer,Description="joint">\n'
                                    '##INFO=<ID=AN_joint,Number=1,Type=Integer,Description="joint">\n#CHROM')
    content = content.replace("nhomalt=0,1", "nhomalt=0,1;AC_joint=4,6;AN_joint=150")
    assert slice_data(store, content=content) == 0
    with policy.mount("offline"):
        r = freq("11-5227002-T-C")["structuredContent"]
    assert r["exome"]["ac"] == 2 and r["genome"] is None
    assert r["combined"] == {"ac": 6, "an": 150, "af": .04, "method": "gnomad_joint"}
    assert r["coverage"]["joint"] == "reported_in_exome"


def test_uncovered_vep_cache_retains_verified_allele_identity(store, monkeypatch):
    monkeypatch.setattr(vep, "configured", lambda build: {"transcript_regions": {"21": [[25000001, 26000000]]}})
    worker = Mock(side_effect=AssertionError("uncovered coordinates reached VEP"))
    monkeypatch.setattr(vep, "annotate", worker)
    with policy.mount("offline"):
        r = server.call_tool("variant_annotate", {"variant": "11-5227002-T-A"}, None)["structuredContent"]["results"][0]
    assert (r["annotation_status"], r["ref_check"], r["normalization_status"]) == ("local_miss", "ok", "normalized")
    worker.assert_not_called()
