"""Projection tests keep input bytes, selected rows, and signed context distinct."""

from hashlib import sha256
import json
from pathlib import Path
import shutil

import pytest

import biomount as bm
from biomount import linked_study, selected_reader, session_review
from biomount.brief_cli import main


def _prepare(folder, filename, expressions, *, key="id", **declaration):
    data = dict(name="slice", public=True, claims=expressions, tables={
        "record": dict(role="source", path=filename, key=key, **declaration)})
    (folder / "plan.json").write_text(json.dumps(data))
    linked_study.command(["--root", str(folder), "--plan", "plan.json"])
    path = folder / "biomount.lock"
    return bm.open_session(path, expect_lock=sha256(path.read_bytes()).hexdigest())


def _check_small(review):
    assert all(row["current"] == "supported" for row in review.rows.values())
    table = review.doc["sources"]["tables"]["record"]
    assert table["projected"]
    return (review.path.parent / ".biomount/objects" / review.events[0]["current"]).read_bytes()


def test_unmodified_upstream_projection_and_cache_alias(upstream, tmp_path):
    path = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    source = tmp_path / "de.tsv"
    shutil.copyfile(path, source)
    selector = ["record", "ENSMUSG00000076613", "padj"]
    original = _prepare(tmp_path, source.name, {"test": ["<", selector, .05]}, key="gene_id", project=True)
    raw = _check_small(original)
    assert len(raw.splitlines()) == 2 and b"baseMean" not in raw and b"pvalue" in raw
    assert original.doc["sources"]["tables"]["record"]["current"] == sha256(path.read_bytes()).hexdigest()
    with bm.evidence_cache(tmp_path / "index.db") as cache:
        pin = cache.index(original.path, expect_lock=original.pin)["snapshot_sha256"]
        match = cache.query(pin, ["<", selector, .1])
        assert match["level"] == "L2" and match["state"] == "supported"
        evidence, = match["proofs"]
        assert evidence["source_sha256"] == sha256(source.read_bytes()).hexdigest()
        assert evidence["projection_sha256"] == sha256(raw).hexdigest()
    # Change a row that was never projected. Live verification must still fail.
    source.write_bytes(path.read_bytes().replace(b"309.50335903", b"309.50335902"))
    with pytest.raises(ValueError):
        bm.open_session(original.path, expect_lock=original.pin)


def test_preflight_points_back_to_raw_edition_without_unselected_fields(tmp_path):
    source = tmp_path / "scores.tsv"
    source.write_text("id\tv\tother\nunused\t2\tX\nA\t1\tignore-this\nB\t-2\tY\nC\tNA\tZ\n")
    tests = {k: [">", ["record", k, "v"], 0] for k in "ABC"}
    review = _prepare(tmp_path, source.name, {"decision": ["merge", tests["A"], tests["B"]],
                                              "unknown": tests["C"]}, project=True)
    raw = sha256(source.read_bytes()).hexdigest()
    result = review.triage()
    pair, = result["conflicts"]
    locators = [pair[side][0]["locations"][0] for side in ("support", "refute")]
    locators.extend(result["proceed"][0]["targets"])
    assert [item["path"][0] for item in locators] == list("ABC")
    for item in locators:
        assert item["source_sha256"] == raw and item["projection_sha256"] == review.events[0]["current"] != raw
    assert "ignore-this" not in json.dumps(result)
    with bm.evidence_cache(tmp_path / "db") as cache:
        pin = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
        source.rename(tmp_path / "moved.tsv")
        assert cache.triage(pin) == dict(result, snapshot_sha256=pin)


def test_unmodified_site_only_vep_and_clinvar(upstream, tmp_path):
    vep, human = upstream("split-vep.2.vcf"), upstream("clinvar_20261208_papu.vcf.gz")
    for edition, path, allele, targets in [
            ("GRCh37", vep, "GRCh37:1-14469-C-T", {"INFO.AF": .5, "INFO.CSQ.SYMBOL": "WASH7P,DDX11L1"}),
            ("GRCh38", human, "GRCh38:Y-284151-T-A", {"INFO.ALLELEID": 4588422, "INFO.GENEINFO": "PLCXD1:55344"})]:
        folder = tmp_path / edition
        folder.mkdir()
        shutil.copyfile(path, folder / path.name)
        tests = {field: ["==", ["record", allele, field], value] for field, value in targets.items()}
        review = _prepare(folder, path.name, tests, key="allele", assembly=edition)
        assert len(_check_small(review).splitlines()) == 2


VCF = """##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description="per alt">
##INFO=<ID=RVAL,Number=R,Type=Integer,Description="values">
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="classification">
##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|SYMBOL|ALLELE_NUM">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
1\t15\tsite\tA\tC,G\t.\tPASS\tAF=0.2,0.8;RVAL=0,1,2;CLNSIG=X,Y;CSQ=G|B|2,C|A|1
"""
SITE = "GRCh38:1-15-A-G"


def test_multiallelic_cardinality_info_and_no_genotype_leakage(tmp_path):
    p = tmp_path / "sample.vcf"
    p.write_text(VCF)
    review = _prepare(tmp_path, p.name, {
        "af": ["==", ["record", SITE, "INFO.AF"], .8],
        "rval": ["==", ["record", SITE, "INFO.RVAL"], 2],
        "gene": ["==", ["record", SITE, "INFO.CSQ.SYMBOL"], "B"],
        "other": ["==", ["record", "GRCh38:1-15-A-C", "INFO.CSQ.SYMBOL"], "A"]},
        key="allele", assembly="GRCh38")
    assert len(_check_small(review).splitlines()) == 3
    opts = dict(assembly="GRCh38", key="allele")
    for bad, col in [(VCF, "INFO.CLNSIG"), (VCF, "INFO.NOT_A_FIELD"),
                     (VCF.replace("0.2,0.8", "0.2"), "INFO.AF"), (VCF.replace("0.8", "1.2"), "INFO.AF"),
                     (VCF.replace("FILTER\tINFO", "FILTER\tINFO\tFORMAT\tperson"), "INFO.AF")]:
        p.write_text(bad)
        with pytest.raises(ValueError):
            selected_reader.project(tmp_path, opts, p, [(SITE, col)], True)
    with pytest.raises(ValueError):
        selected_reader.project(tmp_path, opts, p, [(SITE.replace("38:", "37:"), "ID")], True)


def test_tabix_projection_and_index_tamper(tmp_path):
    pysam = pytest.importorskip("pysam")
    p = tmp_path / "sample.vcf"
    p.write_text(VCF)
    path = Path(pysam.tabix_index(str(p), preset="vcf", keep_original=True))
    review = _prepare(tmp_path, path.name, {"af": ["==", ["record", SITE, "INFO.AF"], .8]},
                      key="allele", assembly="GRCh38", tabix=True)
    _check_small(review)
    index = Path(str(path)+".tbi")
    table = review.doc["sources"]["tables"]["record"]
    assert table["current_index"] == sha256(index.read_bytes()).hexdigest()
    index.write_bytes(index.read_bytes()+b"X")
    with pytest.raises(ValueError):
        bm.open_session(review.path, expect_lock=review.pin)


@pytest.mark.parametrize("extension,engine", [("parquet", "arrow"), ("arrow", "arrow"), ("parquet", "duckdb")])
def test_registered_arrow_table_and_local_lamin_digest(tmp_path, extension, engine):
    pa = pytest.importorskip("pyarrow")
    if engine == "duckdb":
        pytest.importorskip("duckdb")
    import pyarrow.parquet as pq
    path = tmp_path / ("table." + extension)
    table = pa.table({"id": ["X", "Y"], "score": [8, 7], "unused": ["off", "off"]})
    if extension == "parquet":
        pq.write_table(table, path)
    else:
        with pa.ipc.new_file(str(path), table.schema) as st:
            st.write_table(table)
    uri = "lamin://owner/instance/artifact/xyz0001"
    local = {uri: {"path": path.name, "sha256": sha256(path.read_bytes()).hexdigest()}}
    review = _prepare(tmp_path, uri, {"value": [">", ["record", "X", "score"], 7]},
                      local=local, engine=engine)
    assert _check_small(review) == b"id\tscore\nX\t8\n"
    path.write_bytes(path.read_bytes()+b"\x00")
    with pytest.raises(ValueError):
        bm.open_session(review.path, expect_lock=review.pin)


def test_no_full_file_read_or_hidden_fallback(tmp_path, monkeypatch):
    path = tmp_path / "summary.tsv"
    path.write_text("id\tvalue\tunused\nX\t7\t" + ("A"*3000) + "\n")
    from biomount import evidence_session
    monkeypatch.setattr(evidence_session, "MAX_OBJECT", 1024)
    review = _prepare(tmp_path, path.name, {"check": [">", ["record", "X", "value"], 6]})
    assert _check_small(review) == b"id\tvalue\nX\t7\n"
    q = tmp_path / "escape.tsv"
    try:
        q.symlink_to(path)
    except OSError:
        return
    with pytest.raises(ValueError):
        selected_reader.fingerprint(q)


@pytest.mark.parametrize("extension", ["h5ad", "zarr"])
def test_feature_metadata_only(tmp_path, extension):
    ad = pytest.importorskip("anndata")
    import numpy as np
    import pandas as pd
    data = ad.AnnData(X=np.eye(3), var=pd.DataFrame({"v": [1, 3, 5], "category": pd.Categorical(["a","b","c"])},
                                                    index=pd.Index(["E1","E2","E3"], name="id")))
    data.obs["private"] = ["a", "b", "c"]
    path = tmp_path / ("matrix." + extension)
    if extension == "zarr":
        data.write_zarr(path)
    else:
        data.write_h5ad(path)
    view = _prepare(tmp_path, path.name, {"feature": ["==", ["record", "E2", "category"], "b"],
                                          "value": ["==", ["record", "E2", "v"], 3]})
    projected = _check_small(view)
    assert projected == b"category\tid\tv\nb\tE2\t3\n" and b"private" not in projected
    with pytest.raises(ValueError):
        selected_reader.project(tmp_path, {"key": "id"}, path, [("E2", "private")], True)


def test_complete_site_info_and_ambiguous_annotations(tmp_path):
    raw = "AF=0.2,0.8;RVAL=0,1,2;CLNSIG=X,Y;CSQ=G|B|2,C|A|1;FLAG;NOTE=" + "A"*1100
    p = tmp_path / "extended.vcf"
    src = VCF.replace("#CHROM", '##INFO=<ID=FLAG,Number=0,Type=Flag,Description="present">\n#CHROM')
    p.write_text(src.split("AF=0.2")[0] + raw + "\n")
    view = _prepare(tmp_path, p.name, {"raw": ["==", ["record", SITE, "INFO"], raw],
                                       "flag": ["==", ["record", SITE, "INFO.FLAG"], "true"]},
                    key="allele", assembly="GRCh38")
    assert raw.encode() in _check_small(view)
    for v, col in [(src.replace("AF=0.2", "FLAG=1;AF=0.2"), "INFO.FLAG"),
                   (src.replace("G|B|2", "G|B|3"), "INFO.CSQ.SYMBOL"),
                   (src.replace("G|B|2", "G|B"), "INFO.CSQ.SYMBOL"),
                   (src.replace("|ALLELE_NUM", "").replace("G|B|2", "-|B"), "INFO.CSQ.SYMBOL")]:
        p.write_text(v)
        with pytest.raises(ValueError):
            selected_reader.project(tmp_path, dict(key="allele", assembly="GRCh38"), p, [(SITE, col)], True)


def test_two_identical_projections_do_not_merge_distinct_raw_sources(tmp_path):
    tables, claims = {}, {}
    for name, edition in (("x", 1), ("y", 2)):
        (tmp_path / (name+".tsv")).write_text(f"id\tvalue\nA\tNA\nB\t{edition}\n")
        tables[name] = dict(role="source", path=name+".tsv", key="id", project=True)
        claims[name] = [">", [name, "A", "value"], 1]
    plan = dict(name="projection", public=True, tables=tables, claims=claims)
    (tmp_path / "plan.json").write_text(json.dumps(plan))
    assert main(["lock", "--root", str(tmp_path), "--plan", "plan.json"]) == 0
    lock = tmp_path / "biomount.lock"
    view = bm.open_session(lock, expect_lock=sha256(lock.read_bytes()).hexdigest())
    assert view.events[0]["current"] == view.events[1]["current"]
    assert len(view.gaps()["ranking"]) == 2
    with bm.evidence_cache(tmp_path / "cache") as cache:
        pin = cache.index(lock, expect_lock=view.pin)["snapshot_sha256"]
        assert cache.triage(pin, limit=2)["actions"] == 2
