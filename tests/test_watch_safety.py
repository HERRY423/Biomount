"""Offline coverage and assembly checks for genome-free VCF review."""

from contextlib import closing
import hashlib
import sqlite3

import pytest

from biomount import advisory_audit, local_knowledge, observatory, observatory_sources, reference
from biomount.watch_vcf import DeltaAlleles


HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
RELEASE = {"observed": "2026-12-08", "release_id": "1" * 64}


@pytest.fixture
def leads(upstream):
    path = upstream("VCV000018088.62.xml.gz")
    (key, data), = observatory_sources.iter_records("clinvar", path)
    with closing(sqlite3.connect(":memory:")) as db:
        index = observatory._Leads(db, {"allele_projection": True})
        index.add(dict(source="clinvar", key=key, change="current_only", before=None, after=data), RELEASE)
        yield index


def audit(leads, path, assembly=None):
    resolver = DeltaAlleles(assembly, leads)
    index = advisory_audit.Index({"feed_id": RELEASE["release_id"]}, observations=leads)
    return index.mentions(path, vcf=True, resolver=resolver)


@pytest.mark.parametrize("ref,alt", [
    ("T", "T"), ("T", "G" * 2001), ("T" * 2001, "G"), ("TN", "G"), ("T", "<DEL>"),
], ids=["no-change", "long-alt", "long-ref", "ambiguous-ref", "symbolic"])
def test_probe_precedes_allele_filters_and_numeric_shortcuts(leads, tmp_path, ref, alt):
    path = tmp_path / "private.vcf"
    path.write_text("##source=ClinVar\n##assembly=GRCh38\n" + HEADER +
                    f"chr21\t25891784\t18088\t{ref}\t{alt}\t.\t.\t.\n")
    with pytest.raises(ValueError, match="^assembly_mismatch_suspected") as error:
        audit(leads, path)
    assert "25891784" not in str(error.value) and "private" not in str(error.value)


def test_missing_probe_rows_cannot_disable_assembly_guard(leads, monkeypatch, tmp_path):
    path = tmp_path / "assembly-probes.tsv"
    path.write_text("chrom\tpos\tGRCh37\tGRCh38\n")
    monkeypatch.setattr(local_knowledge, "data_file", lambda name: path)
    with pytest.raises(ValueError, match="probe integrity"):
        DeltaAlleles(None, leads).select_assembly("GRCh38")


@pytest.mark.parametrize("header", [
    "##contig=<ID=NC_000021.8>", "##contig=<ID=chr021,length=48129895>",
    "##REFERENCE = GRCh37", "##contig=<ID=21,bad,assembly=GRCh38>",
])
def test_aliased_or_malformed_contig_cannot_hide_build_conflict(leads, tmp_path, header):
    path = tmp_path / "case.vcf"
    path.write_text(header + "\n" + HEADER + "21\t25891784\t.\tC\tT\t.\t.\t.\n")
    with pytest.raises(ValueError, match="VCF"):
        audit(leads, path, "GRCh38")


def test_one_probe_per_row_and_no_false_negatives_for_old_deltas(leads, tmp_path):
    path = tmp_path / "case.vcf"
    path.write_text("##contig=<ID=NC_000021.9>\n" + HEADER +
                    "NC_000021.9\t25891784\t.\tc\tt,g,<DEL>\t.\t.\t.\n")
    result = audit(leads, path)
    stats = result["normalization"]
    assert stats["assembly"] == "GRCh38" and stats["probe_overlaps"] == 1
    assert stats["literal_links"] == stats["no_delta_match"] == stats["partial_records"] == 1
    assert stats["failures"] == {"symbolic_sv": 1}
    assert result["summary"]["unassessed_records"] == result["summary"]["review"] == 1
    assert result["summary"]["unchanged"] == 0
    leads.info["allele_projection"] = False
    stats = audit(leads, path)["normalization"]
    assert stats["failures"] == {"allele_projection_missing": 2, "symbolic_sv": 1}
    assert stats["literal_links"] == stats["partial_records"] == 1 and not stats["no_delta_match"]


def test_unusable_ref_and_duplicate_alt_stay_unassessed(leads, tmp_path):
    path = tmp_path / "case.vcf"
    path.write_text(HEADER + "21\t25891784\t.\tN\tT\t.\t.\t.\n"
                    "21\t25891784\t.\tC\tT,G,g\t.\t.\t.\n")
    result = audit(leads, path, "GRCh38")
    stats = result["normalization"]
    assert stats["failures"] == {"uncovered_requires_fasta": 1, "duplicate_alternate": 2}
    assert stats["literal_links"] == 1 and stats["no_delta_match"] == 0
    assert result["summary"]["unassessed_records"] == 2


def test_versioned_primary_row_conflicts_even_without_header_hint(leads, tmp_path):
    path = tmp_path / "case.vcf"
    path.write_text(HEADER + "NC_000021.8\t27264096\t.\tC\tT\t.\t.\t.\n")
    with pytest.raises(ValueError, match="assembly_mismatch_suspected"):
        audit(leads, path, "GRCh38")
    assert audit(leads, path, "GRCh37")["normalization"]["literal_links"] == 1


def test_upstream_vep_annotations_cannot_clear_coordinate_misses(leads, upstream):
    result = audit(leads, upstream("split-vep.2.vcf"))
    stats = result["normalization"]
    assert stats["negative_scope"] == "ref_unverified_genomewide"
    assert stats["no_delta_match"] == stats["partial_records"] == 3
    assert result["vcf_annotations"]["coordinate_gaps"] == result["summary"]["unassessed_records"] == 3
    assert result["summary"]["unchanged"] == 0


def test_upstream_clinvar_numeric_ids_do_not_bypass_allele_review(leads, upstream, monkeypatch, tmp_path):
    import gzip
    import sys

    # A materialized index needs no Parquet reader to decode the VCF.
    monkeypatch.setitem(sys.modules, "pyarrow", None)
    original = upstream("clinvar_20261208_papu.vcf.gz")
    damaged = tmp_path / "damaged.vcf.gz"
    damaged.write_bytes(original.read_bytes()[:-100])
    with pytest.raises((gzip.BadGzipFile, EOFError)):
        audit(leads, damaged)
    result = audit(leads, original)
    stats = result["normalization"]
    assert stats["assembly"] == "GRCh38" and stats["provided_identifiers"] == stats["records"] == 2406
    assert result["vcf_annotations"]["ALLELEID"] == 2404
    assert stats["no_delta_match"] == 2310 and stats["failures"]["uncovered_requires_fasta"] == 92
    assert stats["no_delta_match"] + sum(stats["failures"].values()) == stats["alleles"]
    assert result["summary"]["unassessed_records"] == 2406 and result["summary"]["unchanged"] == 0


def add_window(leads, monkeypatch, bases, ref, alt, *, gap=None):
    # The artificial chromosome's first window base is at the last position
    # of the first 64 KiB block. No file or network lookup.
    start = 65535
    seq = "T" * start + bases + "C"
    refget = "SQ." + reference.truncated(hashlib.sha512(seq.encode()))
    contig = reference.Contig("GRCh38", "1", "NC_000001.11", len(seq), refget)
    monkeypatch.setitem(reference.CONTIGS, ("GRCh38", "1"), contig)
    w = dict(start=start, bases=bases)
    window = observatory_sources._Window(contig, w)
    w.update(observatory_sources._identify(window, start + 1, ref, alt))
    site = dict(assembly="GRCh38", chrom="1", pos_vcf=start + 1, ref_vcf=ref, alt_vcf=alt, window=w)
    assert observatory_sources._valid_window(site, contig)
    data = {"coordinates": [site]}
    if gap:
        data["requires_full_fasta"] = [dict(assembly="GRCh38", chrom="1", start=gap, end=gap)]
    leads.add(dict(source="clinvar", key="VCV000000001", change="current_only", before=None, after=data), RELEASE)


def test_padded_substitution_and_wrong_ref_on_flank(leads, monkeypatch, tmp_path):
    add_window(leads, monkeypatch, "ACG", "AC", "AT")
    path = tmp_path / "padded.vcf"
    path.write_text(HEADER + "1\t65537\t.\tC\tT\t.\t.\t.\n"
                    "1\t65538\t.\tT\tG\t.\t.\t.\n")
    result = audit(leads, path, "GRCh38")
    stats = result["normalization"]
    assert stats["normalized"] == stats["clinvar_links"] == result["summary"]["review"] == 1
    assert not stats["literal_links"] and not stats["no_delta_match"]
    assert stats["failures"] == {"ref_mismatch": 1} and result["summary"]["unassessed_records"] == 1


def test_verified_padding_preserves_older_literal_substitution(leads, monkeypatch, tmp_path):
    add_window(leads, monkeypatch, "ACG", "AC", "AT")
    literal = dict(assembly="GRCh38", chrom="1", pos_vcf=65537, ref_vcf="C", alt_vcf="G")
    leads.add(dict(source="clinvar", key="VCV000000002", change="current_only",
                   before=None, after={"coordinates": [literal]}), RELEASE)
    path = tmp_path / "padded.vcf"
    path.write_text(HEADER + "1\t65536\t.\tAC\tAG\t.\t.\t.\n")
    result = audit(leads, path, "GRCh38")
    assert result["summary"]["review"] == result["normalization"]["normalized"] == 1
    assert not result["normalization"]["no_delta_match"]


def test_repeat_gap_applies_to_entire_expansion_even_for_nonmatches(leads, monkeypatch, tmp_path):
    add_window(leads, monkeypatch, "C" + "A" * 350 + "G", "C", "CA", gap=65537)
    path = tmp_path / "shifted.vcf"
    path.write_text(HEADER + "1\t65886\t.\tA\tAA,AAA\t.\t.\t.\n"
                    "1\t65887\t.\tG\tGG\t.\t.\tALLELEID=33127\n")
    result = audit(leads, path, "GRCh38")
    stats = result["normalization"]
    assert stats["normalized"] == 2 and stats["clinvar_links"] == 1
    assert stats["failures"] == {"uncovered_requires_fasta": 3} and stats["no_delta_match"] == 0
    assert stats["partial_records"] == result["summary"]["unassessed_records"] == 2
    assert [row["reason"] for row in result["findings"]] == ["coordinate_lead", "identifier_only"]


def test_every_packaged_probe_rejects_the_other_build_once_per_record(leads):
    from biomount.watch_vcf import assembly_probes

    tables = {}
    for assembly in ("GRCh37", "GRCh38"):
        rows = assembly_probes(assembly)
        tables[assembly] = {(chrom, str(pos)): base for chrom, values in rows.items() for pos, base in values}
        assert len(tables[assembly]) == 250
    for assembly, other in (("GRCh37", "GRCh38"), ("GRCh38", "GRCh37")):
        check = DeltaAlleles(assembly, leads)
        for locus, base in tables[assembly].items():
            wrong = tables[other][locus]
            assert wrong != base
            record = [*locus, ".", base, wrong + ",<DEL>", ".", ".", "."]
            check.resolve(record, [])
            record[3] = wrong
            with pytest.raises(ValueError, match="^assembly_mismatch_suspected"):
                check.resolve(record, [])
        assert check.stats["probe_overlaps"] == 500
