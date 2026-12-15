"""Offline first-run exercises and private VCF checks through both CLI front ends."""

import gzip
import io
import json
import socket
import zipfile

import pytest

from biomount import advisory, advisory_store, brief_cli, execution, fetch, local, policy, watch_demo
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.projects import Project, json_bytes
from biomount.snapshots import Snapshot, freeze

HEADER = ("##fileformat=VCFv4.3\n##reference=GRCh38\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprivate-sample\n")
VCF = HEADER + (
    "11\t5227002\t.\tT\tA\t.\t.\t.\tGT\t0/1\n"  # bundled reference, mapped via local ClinVar
    "11\t5227002\t.\tG\tA\t.\t.\t.\tGT\t0/1\n"  # mismatching REF
    "11\t1234567\t.\tG\tA\t.\t.\t.\tGT\tVCV000000002\n"  # no reference here, ignore sample
    "11\t5227002\t.\tT\tA,C\t.\t.\t.\tGT\t0/1\n"
    "11\t5227002\t.\tT\tC\t.\t.\t.\tGT\t0/1\n"  # normalized but no notice
    "11\t5227002\t.\tT\tA\t.\t.\tVariationID=2\tGT\t0/1\n"
    "chrUn\tprivate-sample\n"
)


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    for key, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                       "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                       "reference_dir": None, "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, key, value)
    monkeypatch.setattr(fetch, "_http", lambda *_: pytest.fail("unexpected upstream call"))
    monkeypatch.setattr(socket.socket, "connect", lambda *_: pytest.fail("unexpected socket"))


@pytest.fixture
def installed(tmp_path):
    def capture(tag, review):
        src = tmp_path / (tag + ".tsv")
        src.write_text(
            "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
            "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
            f"102\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tUncertain significance\tcriteria provided, {review}\t1\t-\n")
        with policy.mount("offline"):
            local._install("clinvar-variants", tag, src, local.URLS["clinvar-variants"], None, False)
            project = Project.parse({"format": "biomount.project.v1", "name": "panel", "genes": ["HBB"],
                                     "assembly": "GRCh38"})
            return Snapshot(freeze(tmp_path / "frozen", project=project)["directory"])

    old = capture("v1", "single submitter")
    new = capture("v2", "multiple submitters, no conflicts")

    def add(name):
        feed = advisory.build(old, new, name, "2026-12-01", public=True)
        advisory_store.publish(tmp_path / name, feed)
        advisory_store.install(tmp_path / name, name, expected=feed["feed_id"])
        return feed["feed_id"]

    return add("local"), add


def test_demo_verifies_and_isolates_bundled_snapshot(tmp_path, capsys, monkeypatch):
    out = tmp_path / "audit"
    assert main(["watch", "--demo", "--out", str(out)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["demo"]["archive_sha256"] == watch_demo.ARCHIVE
    assert result["summary"]["matches"] == 3 and result["summary"]["uncovered"] == 4
    assert "1 -> 2" in (out / "SUMMARY.txt").read_text()
    audit = json.loads((out / "audit.json").read_bytes())
    assert audit.pop("audit_id") == execution.digest(audit)
    assert not any((tmp_path / k).exists() for k in ("data", "cache", "ledger"))
    assert brief_cli.main(["watch", "--demo", "--text", "--fail-on", "incomplete"]) == 1
    output = capsys.readouterr().out
    assert "VCV000598618.1" in output and "no publisher signature" in output
    assert main(["watch", "--demo", "--out", str(out)]) == 2
    for args in (["--stream", "clinvar"], ["study.vcf"], ["--vcf", "study.vcf"], ["--revision", "latest"]):
        with pytest.raises(SystemExit):
            main(["watch", "--demo", *args])
    with pytest.raises(ValueError, match="package pin"):
        watch_demo._replay(b"changed", tmp_path)
    monkeypatch.setattr(watch_demo, "FEED", "0" * 64)
    assert main(["watch", "--demo"]) == 2


def test_local_vcf_cannot_use_demo_even_if_extracted_and_pinned(tmp_path, capsys):
    command = ["watch", str(tmp_path / "private-sample.vcf"), "--assembly", "GRCh38"]
    assert brief_cli.main(command) == 2
    error = capsys.readouterr().err
    assert "--demo" in error and "private-sample" not in error
    raw = watch_demo.resources.files("biomount").joinpath("data").joinpath("watch-demo.zip").read_bytes()
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        folder = tmp_path / "feed"
        folder.mkdir()
        (folder / "feed.json").write_bytes(archive.read("feed.json"))
    with pytest.raises(ValueError, match="trusted signature"):
        advisory_store.install(folder, "watch-demo")
    advisory_store.install(folder, "watch-demo", expected=watch_demo.FEED)
    assert brief_cli.main(command) == 2
    assert "exercise" in capsys.readouterr().err


def test_coordinate_fallback_uses_local_reference_and_limits_disclosure(tmp_path, installed, capsys):
    ident, _ = installed
    path = tmp_path / "private-sample.vcf.gz"
    path.write_bytes(gzip.compress(VCF.encode()))
    ledger = tmp_path / "ledger"
    before = ledger.read_bytes() if ledger.exists() else b""
    args = ["watch", str(path), "--assembly", "GRCh38", "--expect", ident]
    assert brief_cli.main([*args, "--fail-on", "review"]) == 1
    raw = capsys.readouterr().out
    assert all(s not in raw for s in ("private-sample", "5227002", "VCV000000002", "ga4gh:", "0/1"))
    result = json.loads(raw)
    assert result.pop("audit_id") == execution.digest(result)
    assert result["summary"]["matches"] == 0 and result["summary"]["review"] == 3
    assert result["summary"]["unassessed_records"] == 3 and result["summary"]["uncovered"] == 2
    info = result["normalization"]
    assert (info["records"], info["provided_identifiers"], info["normalized"], info["clinvar_links"]) == (7, 1, 4, 2)
    assert info["failures"] == {"ref_mismatch": 1, "local_miss": 1, "malformed_row": 1}
    assert info["clinvar_unmapped"] == 2 and info["clinvar_index_missing"] == 0
    out = tmp_path / "local-output"
    assert main([*args, "--show-local-labels", "--text", "--out", str(out), "--fail-on", "incomplete"]) == 1
    assert "VCV000000002" not in capsys.readouterr().out
    assert "VCV000000002" in (out / "audit.json").read_text()
    assert (ledger.read_bytes() if ledger.exists() else b"") == before
    assert main(["watch", str(path), "--assembly", "GRCh37"]) == 2
    assert "must agree" in capsys.readouterr().err
    path.write_bytes(gzip.compress(("##contig=<ID=11,assembly=GRCh37>\n" + VCF).encode()))
    assert main(args) == 2
    assert "must agree" in capsys.readouterr().err


def test_stream_choice_and_tamper_fail_closed(tmp_path, installed, capsys):
    digest, add = installed
    path = tmp_path / "private-sample.vcf"
    path.write_text(HEADER + "11\t5227002\t.\tT\tA\t.\t.\t.\tGT\tVCV000000002\n")
    assert main(["watch", str(path)]) == 0
    assert json.loads(capsys.readouterr().out)["summary"]["unassessed_records"] == 1
    assert main(["watch", str(path), "--expect", "0" * 64]) == 2
    add("other")
    assert main(["watch", str(path)]) == 2
    assert "--stream" in capsys.readouterr().err
    args = ["watch", "--stream", "local", "--assembly", "GRCh38", str(path)]
    assert main(args) == 0
    assert json.loads(capsys.readouterr().out)["feed_id"] == digest
    path.write_bytes(b"\xffprivate-sample")
    assert main(args) == 2
    assert "private-sample" not in capsys.readouterr().err
    path.write_text(VCF)
    registry = advisory_store._root()
    trusted_index = (registry / "index.json").read_bytes()
    index = advisory_store.catalog()
    index["streams"]["local"][0].pop("trust")
    (registry / "index.json").write_bytes(json_bytes(advisory_store._catalog(index["streams"])))
    assert main(args) == 2
    assert "installation record" in capsys.readouterr().err
    (registry / "index.json").write_bytes(trusted_index)
    (registry / (digest + ".json")).write_bytes(b"tampered")
    assert main(args) == 2


def test_vrs_lead_without_external_query_or_clinvar_index(tmp_path, capsys):
    # One synthetic gnomAD field keyed by an independently fixed local VRS identity.
    vrs = "ga4gh:VA.JGrSjQEcYOJ14vlkvm7sIyYSgHfpC5UG"
    row = {"keys": [vrs], "field": "gnomad.af", "rule": "gnomad.af.value",
           "scope": {"assembly": "GRCh38", "stratum": "exome", "dataset": "gnomad_r4"},
           "before": 0.001, "after": 0.002, "direction": "up", "status": "CHANGED",
           "versions": {"from": {"release": "1", "sha256": "a" * 64},
                        "to": {"release": "2", "sha256": "b" * 64}}}
    feed = advisory._envelope("example", "2026-01-01", "1" * 64, "2" * 64, "3" * 64, "4" * 64, [row])
    advisory_store.publish(tmp_path / "candidate", feed)
    advisory_store.install(tmp_path / "candidate", "example", expected=feed["feed_id"])
    path = tmp_path / "unannotated.vcf"
    path.write_text(HEADER.replace("##reference=GRCh38\n", "") + "chr11\t5227002\t.\tT\tA\t.\t.\t.\tGT\t0/1\n")
    assert main(["watch", str(path), "--assembly", "GRCh38", "--fail-on", "review"]) == 1
    raw = capsys.readouterr().out
    assert vrs not in raw and "5227002" not in raw
    result = json.loads(raw)
    assert result["summary"]["review"] == result["normalization"]["normalized"] == 1
    assert result["summary"]["matches"] == result["summary"]["uncovered"] == 0


def test_nonunique_or_missing_clinvar_mapping_is_a_gap(tmp_path, installed, monkeypatch, capsys):
    ident, _ = installed
    path = tmp_path / "raw.vcf"
    path.write_text(HEADER + "11\t5227002\t.\tT\tA\t.\t.\t.\tGT\t0/1\n")
    table = tmp_path / "ambiguous.tsv"
    original = (tmp_path / "v2.tsv").read_text()
    table.write_text(original + original.splitlines()[1].replace("102\t2\t", "103\t3\t") + "\n")
    with policy.mount("offline"):
        local._install("clinvar-variants", "ambiguous", table, local.URLS["clinvar-variants"], None, False)
    command = ["watch", str(path), "--assembly", "GRCh38", "--fail-on", "incomplete"]
    assert main(command) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["normalization"]["failures"] == {"ambiguous_variation": 1}
    assert not result["findings"] and result["summary"]["unassessed_records"] == 1
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "empty-data")
    advisory_store.install(tmp_path / "local", "local", expected=ident)
    assert main(command) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["normalization"]["clinvar_index_missing"] == 1
    assert not result["findings"] and result["summary"]["uncovered"] == 1


def test_incomplete_gate_covers_explicit_feed_gaps(tmp_path, capsys):
    row = {"field": "clinvar.review_status", "keys": ["VCV000000002"],
           "scope": {"assembly": "GRCh38"}, "value_sha256": None}
    feed = advisory._envelope("gap", "2026-01-01", "1" * 64, "2" * 64, "3" * 64, "4" * 64, [row])
    advisory_store.publish(tmp_path / "candidate", feed)
    advisory_store.install(tmp_path / "candidate", "gap", expected=feed["feed_id"])
    path = tmp_path / "draft.md"
    path.write_text("VCV000000002")
    assert brief_cli.main(["watch", str(path), "--fail-on", "incomplete"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["findings"][0]["reason"] == "coverage_gap"


@pytest.mark.parametrize("name,records,multiple", [
    ("Strelka_1234N_variants.vcf.gz", 50, 2),
    ("1000G_phase1.indels.b37.small.vcf.gz", 201, 0),
    ("test_nist.b37_chr20_100kbp_at_10mb.vcf.gz", 221, 1),
    ("golden.postprocess_single_site_output.vcf.gz", 78, 2),
])
def test_upstream_vcf_preserves_gaps(installed, upstream, name, records, multiple, capsys):
    path = upstream(name)
    args = ["watch", str(path), "--expect", installed[0], "--assembly", "GRCh37", "--fail-on", "incomplete"]
    assert brief_cli.main(args) == 1
    result = json.loads(capsys.readouterr().out)
    info = result["normalization"]
    assert info["records"] == records and info["multiallelic_records"] == multiple
    assert info["alleles"] >= records + multiple
    assert not result["findings"] and result["summary"]["unassessed_records"] == records
    assert info["failures"]["local_miss"] > 0
    assert name not in json.dumps(result)


@pytest.mark.parametrize("name,assembly,records,failures", [
    ("NA12878.AS.NON_REF_remap_check.chr20snippet.g.vcf", "GRCh37", 4, {"non_ref": 4}),
    ("spanningDeletionBaseExtensionTestExpected.g.vcf", "GRCh37", 14, {"spanning_deletion": 5, "non_ref": 14}),
    ("SVContext.vcf.gz", "GRCh38", 159, {"symbolic_sv": 159}),
])
def test_gatk_reference_blocks_and_sv_are_not_negative_results(installed, upstream, name, assembly,
                                                               records, failures, capsys):
    path = upstream(name)
    args = ["watch", str(path), "--expect", installed[0], "--fail-on", "incomplete", "--assembly"]
    assert brief_cli.main([*args, assembly]) == 1
    audit = json.loads(capsys.readouterr().out)
    info = audit["normalization"]
    assert info["assembly"] == assembly and info["records"] == records
    assert all(info["failures"][k] == v for k, v in failures.items())
    assert audit["summary"]["unassessed_records"] + info["partial_records"] == records
    assert not audit["findings"] and name not in json.dumps(audit)
    other = "GRCh37" if assembly == "GRCh38" else "GRCh38"
    assert brief_cli.main([*args, other]) == 2
    assert "VCF reference and contig" in capsys.readouterr().err


def test_repeated_dragen_header_is_rejected(installed, upstream, capsys):
    path = upstream("chrY_haploid_dragen.g.vcf")
    assert brief_cli.main(["watch", str(path), "--assembly", "GRCh38", "--expect", installed[0]]) == 2
    refusal = capsys.readouterr()
    assert not refusal.out and "repeated VCF header" in refusal.err


def test_opaque_index_needs_independent_contigs(installed, upstream, tmp_path, capsys):
    # A DRAGEN index location is not a build name. Test the unedited upstream
    # VCF above and vary only the location and declarations in this control.
    raw = gzip.decompress(upstream("SVContext.vcf.gz").read_bytes())
    first, rest = raw.split(b"\n", 1)
    location = b"##reference=file:///ephemeral/reference/index\n"
    path = tmp_path / "test.vcf"
    args = ["watch", str(path), "--assembly", "GRCh38", "--expect", installed[0], "--fail-on", "incomplete"]
    for body in (location + rest, rest.replace(b"#CHROM", location + b"#CHROM")):
        path.write_bytes(first + b"\n" + body)
        assert brief_cli.main(args) == 1
        result = json.loads(capsys.readouterr().out)
        assert result["normalization"]["failures"]["symbolic_sv"] == 159
        assert "ephemeral" not in json.dumps(result)
    chr1 = b"##contig=<ID=chr1,length=248956422>\n"
    chr2 = b"##contig=<ID=chr2,length=242193529>\n"
    for body in (b"", chr1, chr1 * 2, chr1 + chr2 + b"##contig=<ID=chr3,length=42>\n",
                 chr1 + chr2 + b"##contig=<ID=chr1,length=42>\n",
                 chr1 + chr2 + b"##assembly=unsupported\n", chr1 + chr2 + b"##assembly=GRCh37\n",
                 chr1 + chr2 + b"##reference=file:///ref/GRCm39/index\n"):
        path.write_bytes(first + b"\n" + location + body + b"#CHROM" + rest.split(b"#CHROM", 1)[1])
        assert brief_cli.main(args) == 2
        refusal = capsys.readouterr()
        assert not refusal.out and "assembly" in refusal.err and "ephemeral" not in refusal.err


@pytest.mark.parametrize("declaration", [
    "##reference=file:///vol/hg38/Homo_sapiens_assembly38.fasta",
    '##contig=<ID=11,assembly="38">', "##assembly=38", "##reference=GRCh38.p14", "##reference=hs38DH.fa.gz", "##assembly=hg38",
    '##contig=<ID=11,length=135086622,assembly="human_GRCh38_no_alt_analysis_set.fasta">',
])
def test_reference_path_and_canonical_aliases(tmp_path, installed, capsys, declaration):
    path = tmp_path / "private.vcf"
    path.write_text(HEADER.replace("##reference=GRCh38", declaration) + "11\t5227002\t.\tT\tA\t.\t.\t.\n")
    assert main(["watch", str(path), "--assembly", "GRCh38"]) == 0
    assert json.loads(capsys.readouterr().out)["normalization"]["clinvar_links"] == 1


@pytest.mark.parametrize("conflict", [
    "##reference=file:///hg38/private-sample/hs37d5.fa", "##reference=hg19",
    "##contig=<ID=11,assembly=b37>", "##contig=<ID=11,assembly=GRCh38,assembly=hg19>",
    "##assembly=37", "##contig=<ID=1,assembly=380>", "##reference=file:///run/38/reference.fa",
    "##reference=Homo_sapiens_assembly19.fasta", "##reference=GRCh39", "##assembly=unsupported", "##reference=hg380",
    "##contig=<ID=1,length=249250621>", "##reference=GRCm39", "##reference=file:///hg19/hg38.fa",
])
def test_assembly_conflicts_are_never_silent(tmp_path, installed, capsys, conflict):
    path = tmp_path / "private-sample.vcf"
    path.write_text(conflict + "\n" + VCF)
    assert main(["watch", str(path), "--assembly", "GRCh38"]) == 2
    out = capsys.readouterr()
    assert "private-sample" not in out.err and not out.out and "assembly" in out.err


def test_partially_resolved_mixed_alt_still_fails_incomplete(tmp_path, installed, capsys):
    path = tmp_path / "mixture.vcf"
    path.write_text(HEADER + "11\t5227002\t.\tT\tA,*,<NON_REF>,<DEL>,<DUP>,T[2:23[,.\t.\t.\t.\n")
    assert main(["watch", str(path), "--assembly", "GRCh38", "--fail-on", "incomplete"]) == 1
    audit = json.loads(capsys.readouterr().out)
    info = audit["normalization"]
    assert info["records"] == 1 and info["alleles"] == 7 and info["normalized"] == 1
    assert info["failures"] == {"spanning_deletion": 1, "non_ref": 1, "symbolic_sv": 2,
                                "breakend": 1, "no_alternate": 1}
    assert info["partial_records"] == 1 and audit["summary"]["review"] == 1
    assert audit["summary"]["matches"] == 0


def test_scan_pins_one_index_and_sequence_per_chromosome(tmp_path, installed, monkeypatch, upstream):
    import hashlib
    import sqlite3

    from biomount import advisory_audit, reference, watch_vcf

    conns, selected, pinned = [], [], []
    connect, select, initialize = local.Dataset.connect, local.selected, reference.Sequence.__init__

    def track_db(self):
        conns.append(connect(self))
        return conns[-1]

    def track_load(name, **kwargs):
        selected.append(name)
        return select(name, **kwargs)

    def track_contig(self, *args, **kwargs):
        pinned.append(self)
        initialize(self, *args, **kwargs)

    monkeypatch.setattr(local.Dataset, "connect", track_db)
    monkeypatch.setattr(local, "selected", track_load)
    monkeypatch.setattr(reference.Sequence, "__init__", track_contig)
    path = upstream("test_nist.b37_chr20_100kbp_at_10mb.vcf.gz")
    seq = b"A" * 10_200_000
    c = reference.Contig("GRCh37", "20", "NC_000020.10", len(seq),
                         "SQ." + reference.truncated(hashlib.sha512(seq)))
    monkeypatch.setitem(reference.CONTIGS, ("GRCh37", "20"), c)
    monkeypatch.setattr(CONFIG, "reference_dir", tmp_path)
    (tmp_path / c.refget).write_bytes(seq)
    with local.pin_releases({}), watch_vcf.LocalAlleles("GRCh37", {"clinvar"}) as resolver:
        rows = list(advisory_audit._references(path, True, hashlib.sha256(), resolver))
        assert len(rows) == 221 and resolver.stats["normalized"] > 0
        assert len(pinned) == len(conns) == 1
        assert selected == ["reference:GRCh37", "clinvar-variants"]
        assert not pinned[0]._stream.closed
    assert pinned[0]._stream.closed
    with pytest.raises(sqlite3.ProgrammingError):
        conns[0].execute("SELECT 1")


def test_pinned_files_reject_mutation_before_audit(tmp_path, installed, monkeypatch):
    import hashlib

    from biomount import reference, watch_vcf

    c = reference.Contig("GRCh38", "1", "NC_000001.11", 4,
                         "SQ." + reference.truncated(hashlib.sha512(b"ACGT")))
    monkeypatch.setattr(CONFIG, "reference_dir", tmp_path)
    fasta = tmp_path / c.refget
    fasta.write_bytes(b"ACGT")
    with pytest.raises(ValueError, match="reference changed"):
        with reference.Sequence.pinned(c, None) as seq:
            assert seq.read(0, 4) == "ACGT"
            fasta.write_bytes(b"CGT")
    assert seq._stream.closed
    with local.pin_releases({}), pytest.raises(ValueError, match="index changed"):
        with watch_vcf.LocalAlleles("GRCh38", {"clinvar"}) as resolver:
            assert resolver.resolve("11 5227002 . T A . . .".split(), []) == ["VCV000000002"]
            # Windows may prohibit renaming an open SQLite file.
            import os
            os.utime(resolver.dataset.index, (1_700_000_000, 1_700_000_000))


def test_mixed_annotated_allele_preserves_gap_and_privacy(tmp_path, installed, capsys):
    path = tmp_path / "private.vcf"
    path.write_text(HEADER + "11\t5227002\t.\tT\tA,*\t.\t.\tVariationID=2\tGT\tVCV000000003\n")
    target, page = tmp_path / "audit", tmp_path / "index.html"
    assert main(["watch", str(path), "--assembly", "GRCh38", "--fail-on", "incomplete", "--out", str(target)]) == 1
    raw = capsys.readouterr().out
    assert "private" not in raw and "VCV000000003" not in raw
    result = json.loads(raw)
    assert result["normalization"]["partial_records"] == 1
    assert result["summary"]["review"] == 1 and result["summary"]["uncovered"] == 0
    assert brief_cli.main(["report", "build", str(target), "--out", str(page), "--expect", result["audit_id"]]) == 0
    assert "Partially assessed records · 1 of 1." in page.read_text(encoding="utf-8")
