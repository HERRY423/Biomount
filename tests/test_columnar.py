"""Parquet projections from the actual local SQLite importers, with no upstream requests."""

import argparse
import hashlib
import json
import os
import sys

import pytest

from biomount import columnar, columnar_blocks, local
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
    monkeypatch.setattr(columnar, "ROW_GROUP", 1)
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
    limited = query(out, "--limit", 1, "--pinned", "--expect", result["projection_id"])
    assert limited["truncated"] and limited["records"] == records[:1]
    last = query(out, "--end", 5227003)["records"][-1]
    assert last["af"] is None and last["filters"] is None
    with pytest.raises(ValueError, match="incompatible"):
        export(tmp_path / "wrong", name, "panel", "GRCh37")


def test_verify_replays_rows_even_after_rehashing(tmp_path, parquet):
    install(tmp_path)
    out = tmp_path / "projection"
    manifest = export(out)
    original = manifest["projection_id"]
    table = out / "records.parquet"
    table.write_bytes(table.read_bytes() + b"x")
    with pytest.raises(ValueError, match="Parquet digest"):
        query(out)
    # A second, well-formed projection with different data cannot stand in for the declared release.
    install(tmp_path, "new", "Benign")
    replacement = tmp_path / "new"
    manifest["table"] = export(replacement, release="new")["table"]
    table.write_bytes((replacement / "records.parquet").read_bytes())
    (out / "records.merkle").write_bytes((replacement / "records.merkle").read_bytes())
    manifest.pop("projection_id")
    manifest["projection_id"] = digest(manifest)
    (out / "manifest.json").write_bytes(json_bytes(manifest))
    with pytest.raises(ValueError, match="digest"):
        query(out, "--pinned", "--expect", original)
    with pytest.raises(ValueError, match="rows differ"):
        run("verify", out)
    (out / "unlisted").touch()
    with pytest.raises(ValueError, match="inventory"):
        run("verify", out)


def test_delta_schema_empty_or_nullable_and_failed_stream(tmp_path, parquet, monkeypatch):
    monkeypatch.setattr(columnar, "SCAN_BATCH", 1)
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


def _flip(path, offset):
    """Mutate a file without changing either its size or modification time."""
    stat = path.stat()
    with path.open("r+b") as stream:
        stream.seek(offset)
        old = stream.read(1)
        stream.seek(offset)
        stream.write(bytes([old[0] ^ 1]))
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))


def test_merkle_random_access_and_three_level_authentication(tmp_path, monkeypatch):
    # Shrink the leaves so we can exercise three levels without building a 1 GiB fixture.
    monkeypatch.setattr(columnar_blocks, "BLOCK", 17)
    raw = bytes(range(256)) * 1090
    path, side = tmp_path / "data", tmp_path / "proof"
    path.write_bytes(raw)
    table = columnar_blocks.build(path, side)
    assert table["sha256"] == hashlib.sha256(raw).hexdigest()
    with path.open("rb", buffering=0) as data, side.open("rb", buffering=0) as proof:
        with columnar_blocks.VerifiedFile(data, proof, table) as reader:
            reader.seek(-91, os.SEEK_END)
            assert reader.read(200) == raw[-91:] and reader.read() == b""
            assert reader.proof_bytes < side.stat().st_size
            reader.seek(17 * 128 - 3)
            assert reader.read(6) == raw[17 * 128 - 3:17 * 128 + 3]
            reader.check_all(table["sha256"])
            _flip(side, 0)
            reader.seek(0)
            with pytest.raises(ValueError, match="Merkle proof"):
                reader.read(1)
            _flip(side, 0)
            reader.reset()
            _flip(path, 7)
            with pytest.raises(ValueError, match="digest mismatch"):
                reader.check_all(table["sha256"])


def test_pinned_requires_external_trust_and_never_reads_current_source(tmp_path, parquet, monkeypatch):
    install(tmp_path)
    out = tmp_path / "projection"
    pin = export(out)["projection_id"]
    expected = query(out)["records"]
    with pytest.raises(ValueError, match="--expect"):
        query(out, "--pinned")
    with pytest.raises(ValueError, match="digest"):
        query(out, "--pinned", "--expect", "a" * 64)
    (local.load("clinvar-variants", "old").directory / "source.tsv").write_bytes(b"changed")
    with pytest.raises(ValueError, match="dataset digest"):
        query(out, "--expect", pin)
    monkeypatch.setattr(local, "load", lambda *_: pytest.fail("installed release consulted"))
    monkeypatch.setattr(local, "_hash", lambda *_: pytest.fail("full hash requested"))
    result = query(out, "--pinned", "--expect", pin)
    assert result["records"] == expected and result["verification"]["source_rechecked"] is False
    with columnar.open_pinned(out, expect=pin) as handle:
        assert handle("11", 5227002, 5227002)["records"] == expected
        assert handle("11", 1, 2)["records"] == []
        assert handle("11", 5227002, 5227002)["records"] == expected
    with pytest.raises(ValueError, match="closed"):
        handle("11", 1, 2)
    _flip(out / "records.merkle", 0)
    with pytest.raises(ValueError, match="Merkle"):
        query(out, "--pinned", "--expect", pin)


def test_authenticated_payload_pruning_reuse_and_full_audit(tmp_path, parquet, monkeypatch):
    monkeypatch.setattr(columnar, "ROW_GROUP", 1024)
    src = tmp_path / "synthetic.tsv"
    with src.open("w") as stream:
        stream.write("\t".join(columnar.clinvar_variants.COLUMNS) + "\tVRS_ID\n")
        for i in range(1, 12001):
            label = hashlib.sha256(str(i).encode()).hexdigest()[:32]
            stream.write(f"{i}\t{i}\tGRCh38\t11\t{i}\tA\tT\t-\t-\t1\t-\t-\tga4gh:VA.{label}\n")
    local._install(columnar.CLINVAR, "old", src, local.URLS[columnar.CLINVAR], None, False)
    out = tmp_path / "projection"
    m = export(out)
    assert run("verify", out) == m
    with columnar.open_pinned(out, expect=m["projection_id"]) as handle:
        first = handle("11", 1, 1)
        check = first["verification"]
        assert check["groups_read"] == 1 < check["groups_total"]
        assert 0 < check["data_bytes_read"] < check["table_bytes"]
        assert first["records"][0]["variation_id"] == 1
        _flip(out / "records.parquet", 100)
        # A changed block outside the visited group is never read, or declared healthy.
        assert handle("11", 12000, 12000)["records"][0]["variation_id"] == 12000
        with pytest.raises(ValueError, match="digest mismatch"):
            handle("11", 1, 1)
    with pytest.raises(ValueError, match="digest mismatch"):
        run("verify", out)


def test_pinned_handle_reads_only_the_original_verified_descriptor(tmp_path, parquet):
    install(tmp_path)
    out = tmp_path / "projection"
    pin = export(out)["projection_id"]
    install(tmp_path, "new", "Benign")
    replacement = tmp_path / "replacement"
    export(replacement, release="new")
    if os.name == "nt":
        pytest.skip("Windows locks open files against replacement")
    with columnar.open_pinned(out, expect=pin) as handle:
        for name in ("records.parquet", "records.merkle"):
            (replacement / name).replace(out / name)
        assert handle("11", 5227002, 5227002)["records"][0]["clnsig_class"] == "P"
    with pytest.raises(ValueError, match="digest"):
        query(out, "--pinned", "--expect", pin)


def test_legacy_projection_stays_on_full_verification_path(tmp_path, parquet):
    install(tmp_path)
    out = tmp_path / "projection"
    manifest = export(out)
    (out / "records.merkle").unlink()
    manifest["format"] = columnar.LEGACY
    manifest["table"] = {key: manifest["table"][key] for key in ("rows", "sha256")}
    manifest.pop("projection_id")
    manifest["projection_id"] = digest(manifest)
    (out / "manifest.json").write_bytes(json_bytes(manifest))
    assert run("verify", out) == manifest
    assert query(out)["records"][0]["variation_id"] == 1
    with pytest.raises(ValueError, match="v2"):
        query(out, "--pinned", "--expect", manifest["projection_id"])


def test_full_replay_validates_bounds_used_for_pruning(tmp_path, parquet, monkeypatch):
    install(tmp_path)
    out = tmp_path / "projection"
    export(out)
    monkeypatch.setattr(columnar, "_ranges", lambda _: iter([(("11", "11"), (1, 2))]))
    with pytest.raises(ValueError, match="statistics exclude"):
        run("verify", out)
    monkeypatch.setattr(columnar, "_ranges", lambda _: iter([(None, None)]))
    assert query(out)["records"][0]["variation_id"] == 1


def test_typed_streaming_predicates_arent_pushed_as_null(parquet, tmp_path):
    """Exercise the DuckDB 1.2 / Arrow 17 boundary on an unprunable group."""
    import pyarrow as pa
    schema = columnar._schema(columnar.CLINVAR)
    path = tmp_path / "mixed.parquet"
    rows = [{"chrom": c, "position": pos, "variation_id": i}
            for i, (c, pos) in enumerate([("11", 5), (None, 3), ("1", 3), ("11", None),
                                          ("11", 4), ("11", 3), ("11", 2), ("11", 4)])]
    parquet.write_table(pa.Table.from_pylist(rows, schema=schema), path, write_statistics=False)
    meta = {"assembly": "GRCh38", "dataset": columnar.CLINVAR, "projection_id": "x", "source": {"release": "a"}}
    with parquet.ParquetFile(path) as table, columnar._connection() as conn:
        def select(start, end, limit=10):
            return columnar._query(conn, table, list(columnar._ranges(table)), meta, "11", start, end, limit)
        assert [r["variation_id"] for r in select(3, 4)["records"]] == [5, 4, 7]
        assert select(3, 4, 2)["truncated"]
        assert not select(9, 10)["records"]


def test_scan_batch_size_does_not_fragment_row_groups(tmp_path, parquet, monkeypatch):
    monkeypatch.setattr(columnar, "SCAN_BATCH", 1907)
    row = dict(source="clinvar", key="VCV000000001", change="added", before=None, after="{}")
    target = tmp_path / "many.parquet"
    columnar.write_delta(target, (row for _ in range(131073)))
    meta = parquet.read_metadata(target)
    assert [meta.row_group(i).num_rows for i in range(meta.num_row_groups)] == [65536, 65536, 1]
