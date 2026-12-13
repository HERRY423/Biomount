"""Parquet projections from the actual local SQLite importers, with no upstream requests."""

import argparse
import hashlib
import json
import sys

import pytest

from biomount import columnar, local
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.execution import digest
from biomount.projects import json_bytes


@pytest.fixture(autouse=True)
def offline(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "registry")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr("biomount.fetch._http", lambda *_: pytest.fail("unexpected network access"))


@pytest.fixture
def parquet():
    pytest.importorskip("duckdb")
    return pytest.importorskip("pyarrow.parquet")


def run(*argv):
    parser = argparse.ArgumentParser()
    columnar.add_parser(parser.add_subparsers(required=True))
    return columnar.run(parser.parse_args(["columnar", *map(str, argv)]))


def export(dest, name="clinvar-variants", release="old", assembly="GRCh38"):
    return run("export", "--out", dest, "--dataset", name, "--release", release, "--assembly", assembly)


def query(dest, *args):
    return run("query", dest, "--chrom", "chr11", "--start", 5227002, "--end", 5227002, *args)


def install(root, release="old", label="Pathogenic"):
    table = root / "selection.tsv"
    table.write_text(
        "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
        "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\tVCV\n"
        f"101\t1\tHBB\tGRCh38\t11\t5227002\tT\tA\t{label}\treviewed by expert panel\t2\t-\tVCV000000001.3\n"
        "101\t1\tHBB\tGRCh37\t11\t5227002\tT\tA\tBenign\tunknown\t2\t-\tVCV000000001.3\n"
        "102\t2\tHBB\tGRCh38\t11\t5227003\tC\tA\tBenign\tunknown\t2\t-\tVCV000000002.3\n"
    )
    return local._install("clinvar-variants", release, table, local.URLS["clinvar-variants"], None, False)


def test_optional_dependencies_are_lazy(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "pyarrow", None)
    with pytest.raises(ValueError, match="optional"):
        export(tmp_path / "projection")
    with pytest.raises(ValueError, match="optional"):
        columnar.write_delta(tmp_path / "delta.parquet", [])
    # Existing stdlib operations continue to work.
    install(tmp_path)
    local.verify(local.load("clinvar-variants", "old"), rebuild=False)


def test_clinvar_projection_and_source_binding(tmp_path, parquet, monkeypatch):
    monkeypatch.setattr(columnar, "BATCH", 1)
    source = install(tmp_path)
    install(tmp_path, "new", "Benign")
    out = tmp_path / "projection"
    result = export(out)
    assert result["source"]["files"] == source["files"]
    assert result["source"]["index_sha256"] == source["index"]["sha256"]
    assert result["table"]["rows"] == 2 and not result["source"]["complete_release"]
    assert parquet.read_metadata(out / "records.parquet").num_row_groups == 2
    assert run("verify", out, "--expect", result["projection_id"]) == result
    match, = query(out, "--expect", result["projection_id"])["records"]
    assert match["variation_id"] == 1 and match["stars"] == 3 and match["clnsig_class"] == "P"
    assert match["vcv"] == "VCV000000001.3"
    assert query(out, "--chrom", "1")["records"] == []
    assert local.active_versions()["clinvar-variants"] == "new"
    for extra in (["--start", 0], ["--end", 1], ["--limit", 1001], ["--chrom", "unknown"]):
        with pytest.raises(ValueError):
            query(out, *extra)
    with pytest.raises(ValueError, match="digest"):
        query(out, "--expect", "0" * 64)
    with pytest.raises(ValueError, match="new private"):
        export(out)
    with pytest.raises(ValueError, match="new private"):
        export(CONFIG.data_dir / "drift" / "public")
    (local.load("clinvar-variants", "old").directory / "source.tsv").write_bytes(b"damaged")
    with pytest.raises(ValueError, match="dataset digest"):
        query(out)
    with pytest.raises(ValueError, match="dataset digest"):
        export(tmp_path / "failed")
    assert not (tmp_path / "failed").exists()


def test_sites_slice_preserves_multi_alt_counts_and_limits(tmp_path, parquet, capsys):
    src, bed = tmp_path / "test.vcf", tmp_path / "sites.bed"
    src.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="count">\n'
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="number">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="frequency">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr11\t5227002\trs123456\tT\tA,C\t.\tPASS\tAC=1,2;AN=100;AF=.01,.02\n"
        "chr11\t5227003\t.\tC\tG\t.\t.\tAC=0;AN=0;AF=.\n")
    bed.write_text("11\t5227001\t5227003\n")
    assert main(["data", "slice", "gnomad", "--input", str(src), "--bed", str(bed),
                 "--source-url", "https://example.org/sites.vcf", "--release", "panel",
                 "--stratum", "exome", "--dataset", "gnomad_r4"]) == 0
    capsys.readouterr()
    out, name = tmp_path / "sites", "gnomad-sites:gnomad_r4:exome"
    result = export(out, name, "panel")
    assert result["source"]["input_sha256"] == local._hash(src)
    assert columnar.command(["verify", str(out)]) == 0
    assert json.loads(capsys.readouterr().out) == result
    records = query(out)["records"]
    assert [(r["allele"], r["ac"], r["an"], r["af"]) for r in records] == [
        ("11-5227002-T-A", 1, 100, .01), ("11-5227002-T-C", 2, 100, .02)]
    assert all(r["filters"] == [] and r["rsids"] == ["rs123456"] and r["vrs_id"] for r in records)
    assert query(out, "--limit", 1)["truncated"]
    last = query(out, "--end", 5227003)["records"][-1]
    assert last["af"] is None and last["filters"] is None
    with pytest.raises(ValueError, match="incompatible"):
        export(tmp_path / "wrong", name, "panel", "GRCh37")


def test_verify_replays_rows_even_after_rehashing(tmp_path, parquet):
    install(tmp_path)
    out = tmp_path / "projection"
    manifest = export(out)
    table = out / "records.parquet"
    table.write_bytes(table.read_bytes() + b"x")
    with pytest.raises(ValueError, match="Parquet digest"):
        query(out)
    # A second, well-formed projection with different data cannot stand in for the declared release.
    install(tmp_path, "new", "Benign")
    replacement = tmp_path / "new"
    manifest["table"] = export(replacement, release="new")["table"]
    table.write_bytes((replacement / "records.parquet").read_bytes())
    manifest.pop("projection_id")
    manifest["projection_id"] = digest(manifest)
    (out / "manifest.json").write_bytes(json_bytes(manifest))
    with pytest.raises(ValueError, match="rows differ"):
        run("verify", out)
    (out / "unlisted").touch()
    with pytest.raises(ValueError, match="inventory"):
        run("verify", out)


def test_delta_schema_empty_or_nullable_and_failed_stream(tmp_path, parquet, monkeypatch):
    monkeypatch.setattr(columnar, "BATCH", 1)
    row = dict(source="clinvar", key="VCV000000001", change="added", before=None, after='{"stars":2}')
    for n in (0, 3):
        target = tmp_path / f"{n}.parquet"
        stats = columnar.write_delta(target, (row for _ in range(n)))
        assert stats == {"rows": n, "sha256": hashlib.sha256(target.read_bytes()).hexdigest()}
        data = parquet.read_table(target)
        assert data.schema.names == list(columnar.DELTA)
        assert all(str(f.type) == "string" for f in data.schema)
        assert data.to_pylist() == [row] * n
        with pytest.raises(FileExistsError):
            columnar.write_delta(target, [])
    broken = tmp_path / "broken.parquet"
    with pytest.raises(ValueError, match="string or null"):
        columnar.write_delta(broken, [row, {**row, "after": {}}])
    assert not broken.exists()
