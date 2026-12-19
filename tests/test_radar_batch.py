"""Differential checks of the optional, borrowed-buffer VCF prefilter."""

import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import random

import pytest

from biomount import delta_shards, radar

NATIVE = os.environ.get("BIOMOUNT_TEST_RADAR_BATCH")
HEADER = b"##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
MISS = b"1\t1\t.\tA\tG\t.\t.\t.\n"
HIT = b"1\t110064634\t.\tG\tA\t.\tPASS\t.\n"


def test_scale_probes_bundled_catalog_before_comparing_lookups(monkeypatch, tmp_path):
    from benchmarks.bioclaimbench import clinical_scale as scale

    site = b"3\t10149921\t.\tC\tT"
    ids = b"17271\t2232\tHGNC:12687\t"
    pairs = [(site, ids + b"Conflicting classifications of pathogenicity")]
    control = scale.project(pairs, [(site, ids + b"Benign")], 1, tmp_path / "sites.vcf")
    (tmp_path / "control.json").write_text(json.dumps(control))
    if NATIVE:
        batch = Path(NATIVE)
    else:
        batch = tmp_path / "probe"
        batch.write_bytes(b"stdlib fallback")

        def probe(path, codec):
            assert path == batch and codec == "bz2"
            return delta_shards._find, lambda *_: None

        monkeypatch.setattr(delta_shards, "_native", probe)
    report = scale.compare(tmp_path, batch, count=1)
    assert report["reference"]["correct"] == 1
    assert report["reference"]["release"]["manifest_sha256"] == delta_shards.BUNDLED_PIN
    assert [len(v) for v in report["times_ns"].values()] == [6, 6]
    with pytest.raises(ValueError, match="lookup capability"):
        scale.compare(tmp_path, batch, scalar=batch, count=1)


def _probe(monkeypatch):
    """Exercise the streaming path in stdlib CI. Rust CI also checks the actual native function."""
    seen = []
    real = delta_shards.Shards._open

    def wrapped(db, *args):
        real(db, *args)
        batch = db.candidates

        def run(buf, prefix, data, end, rows):
            if NATIVE:
                keep = batch(buf, prefix, data, end, rows)
            else:
                # Stand-in accepts exactly one known miss. All other rows reach the parser.
                keep, offset = [], 0
                for i, row in enumerate(data[:end].split(b"\n")[:-1]):
                    if row.rstrip(b"\r") != MISS[:-1]:
                        keep.append((i, offset, offset + len(row)))
                    offset += len(row) + 1
            seen.append(0 if keep is None else rows - len(keep))
            return keep
        db.candidates = run

    monkeypatch.setattr(delta_shards.Shards, "_open", wrapped)
    return seen


@pytest.mark.parametrize("compressed,baseline", [(True, None), (False, "2026-11")])
def test_batch_matches_every_receipt_field_across_blocks(compressed, baseline, tmp_path, monkeypatch):
    path = tmp_path / ("input.vcf.gz" if compressed else "input.vcf")
    hit = HIT if not baseline else b"chr13\t109782071\trs92\tT\tC\t.\t.\t.\n"
    annotated = b"1\t110064634\t.\tG\tA,C\t.\t.\tVCV=VCV000001234\n"
    large = b"3\t52\t.\tA\tG\t.\tPASS\tTEXT=" + b"x" * (530 << 10) + b"\n"
    data = HEADER + MISS * 14949 + hit + large + annotated + MISS * 21527 + hit + MISS + hit[:-1]
    if compressed:
        data = data.replace(b"\n", b"\r\n")
    path.write_bytes(gzip.compress(data) if compressed else data)
    ref = radar.scan([path], clinvar_from=baseline)
    assert ref["inputs"][0]["decoded_sha256"] == sha256(data).hexdigest()
    assert len(ref["findings"]) >= 3
    seen = _probe(monkeypatch)
    result = radar.scan([path], clinvar_from=baseline, native=Path(NATIVE) if NATIVE else None)
    if NATIVE:
        assert result["release"]["native"]
        ref["release"]["native"] = True
    assert sum(seen) >= 36476 and result == ref


@pytest.mark.parametrize("bad", [
    b"1\t0\t.\tG\tA\t.\t.\t.\n", b"1\t1\t.\tA\tG\t.\t.\t\xff\n",
    b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", b"2\t777\t.\n",
    b"##reference=GRCh37\n", b"1\t1\t.\tG\tA,A\t.\t.\t.\n",
])
def test_filter_cannot_suppress_parser_errors(tmp_path, monkeypatch, bad):
    path = tmp_path / "bad.vcf"
    path.write_bytes(HEADER + MISS * 16384 + bad)
    seen = _probe(monkeypatch)
    with pytest.raises(ValueError):
        radar.scan([path], native=Path(NATIVE) if NATIVE else None)
    assert sum(seen) > 10000


def test_unknown_assembly_or_sample_columns_use_regular_parser(tmp_path, monkeypatch):
    seen = _probe(monkeypatch)
    for i, data in enumerate((HEADER.replace(b"##reference=GRCh38\n", b"") + MISS,
                              HEADER[:-1] + b"\tFORMAT\tsample\n" + MISS[:-1] + b"\tGT\t0/1\n")):
        path = tmp_path / f"{i}.vcf"
        path.write_bytes(data)
        report = radar.scan([path], native=Path(NATIVE) if NATIVE else None)
        assert report["inputs"][0]["decoded_sha256"] == sha256(data).hexdigest()
    assert not seen


@pytest.mark.skipif(not NATIVE, reason="supply BIOMOUNT_TEST_RADAR_BATCH")
def test_numeric_clinvar_false_negative_guard_and_whole_receipt(tmp_path, monkeypatch):
    source = Path(__file__).with_name("upstream") / "clinvar_20261215_grch38_window.vcf"
    lines = source.read_bytes().splitlines(keepends=True)
    header = b"".join(line for line in lines if line.startswith(b"#"))
    data = b"".join(line for line in lines if not line.startswith(b"#"))
    assert len(data.splitlines()) == 55
    # At a matching site, a contradictory primary ID must remain visible.
    hit = b"1\t110064634\t1\tG\tA\t.\tPASS\tALLELEID=12;CLNSIG=Benign\n"
    path = tmp_path / "clinvar.vcf.gz"
    raw = (header + data * 25 + hit + data + hit[:-1]).replace(b"\n", b"\r\n")
    path.write_bytes(gzip.compress(raw))
    ref = radar.scan([path])
    assert ref["counts"]["identity_mismatch"] >= 2
    with monkeypatch.context() as native_patch:
        seen = _probe(native_patch)
        observed = radar.scan([path], native=Path(NATIVE))
    ref["release"]["native"] = True
    assert sum(seen) >= 1000 and observed == ref
    assert observed["inputs"][0]["decoded_sha256"] == sha256(raw).hexdigest()
    for bad in [b"CLNSIG=x;CLNSIG=y", b"CLNHGVS=x;CLNHGVS=y", b"ALLELEID=12", b"CLNDN=\xff"]:
        path.write_bytes(gzip.compress(header + data + b"1\t1\t432\tC\tA\t.\t.\tALLELEID=33;" + bad + b"\n"))
        for engine in (None, Path(NATIVE)):
            with pytest.raises(ValueError):
                radar.scan([path], native=engine)


@pytest.mark.skipif(not NATIVE, reason="supply BIOMOUNT_TEST_RADAR_BATCH")
def test_native_clinical_aliases_are_global_even_in_a_dated_catalog():
    with delta_shards.Shards(native=Path(NATIVE), clinvar_from="2026-11") as db:
        marker = (db.prefix + "GRCh38:").encode()
        row = bytearray(b"1\t42\t432\tA\tT\t.\t.\tALLELEID=81;CLNHGVS=NC_000001.11:g.42A>T\n")
        assert db.candidates(bytearray(8), marker, row, len(row), 1) == []
        for key in ("ALLELEID:81", "CLNHGVS:NC_000001.11:g.42A>T", db.prefix + "GRCh38:1-42-A-T"):
            index = bytearray(delta_shards.ordered(key).to_bytes(8, "big"))
            assert db.candidates(index, marker, row, len(row), 1) == [(0, 0, len(row) - 1)]


@pytest.mark.skipif(not NATIVE, reason="supply the optional batch cdylib as BIOMOUNT_TEST_RADAR_BATCH")
def test_index_screen_retains_unknown_rows_and_all_positive_oracles():
    rng = random.Random(21487)
    for build, baseline in (("GRCh37", None), ("GRCh38", "2026-11")):
        with delta_shards.Shards(native=Path(NATIVE), clinvar_from=baseline) as db:
            marker = (db.prefix + build + ":").encode("ascii")
            assert db.candidates is not None
            rows = [HIT, MISS, b"\n", b"\xff\n", b"chr13\t109782071\trs92\tT\tC\t.\t.\t.\r\n"]
            for _ in range(3000):
                chrom = rng.choice(["chr1", "chrX", "MT", "23", "22", "02", "2", "chrMT", "chrM"])
                pos = rng.choice(["0", "01", "42", "999999999", "1000000000"])
                alt = rng.choice(["A", "G", "C", "G,T", "G"*200, "A"*201, "<DEL>", "N"])
                rows.append(f"{chrom}\t{pos}\t.\tA\t{alt}\t.\t.\t.\n".encode())
            data = bytearray(b"".join(rows))
            actual = db.candidates(db.buf, marker, data, len(data), len(rows))
            retained = {i: bytes(data[a:b]) for i, a, b in actual}
            standard = radar._Sites(build)
            for i, raw in enumerate(rows):
                tokens = standard.literal(raw[:-1].rstrip(b"\r").decode("ascii", "replace"))
                if i in retained:
                    assert retained[i] == raw[:-1]
                else:
                    assert tokens and not db.contains(tokens[0])
            blanks = bytearray(b"\n" * 32769)
            assert db.candidates(db.buf, marker, blanks, len(blanks), len(blanks)) is None
