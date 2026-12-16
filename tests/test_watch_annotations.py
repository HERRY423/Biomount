"""Only explicit, allele-bound VCF annotations may become local review leads."""

from collections import Counter
from hashlib import sha256
import gzip
import json

import pytest

from biomount import brief_cli
from biomount.advisory_audit import _Annotations, _references
from test_watch import installed, isolated

HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def test_vep_public_named_columns_and_alleles(upstream):
    vcf = upstream("split-vep.2.vcf")
    digest, counts = sha256(), Counter()
    rows = list(_references(vcf, True, digest, annotation_counts=counts))
    assert digest.hexdigest() == sha256(vcf.read_bytes()).hexdigest()
    assert counts == {"CSQ": 18} and len(rows) == 3
    for n, (number, assembly, refs) in enumerate(rows, 8):
        assert (number, assembly) == (n, "GRCh37")
        assert len(refs) == 10 and {"ENST00000438504", "ENSG00000227232", "HGNC:38034"} <= set(refs)
        assert not any(ref.startswith("VCV") for ref in refs)


def test_snpeff_upstream_multiallelic_example(upstream):
    vcf = upstream("variants_2.ann.vcf")
    # The upstream example omits the required #CHROM line. Exercise its
    # original annotations directly without relaxing the file-level guard.
    with pytest.raises(ValueError, match="eight required columns"):
        list(_references(vcf, True, sha256()))
    tags = _Annotations(Counter())
    *metadata, variant = vcf.read_text().splitlines()
    for line in metadata:
        tags.header(line)
    grouped = tags.parse(variant.split("\t"), "GRCh37")
    assert tags.counts == {"ANN": 8}
    assert set(grouped) == {1, 2}
    assert grouped[1] == grouped[2] == {"ENSG00000188976", "ENST00000327044", "ENST00000487214",
                                         "ENST00000469563", "ENST00000477976"}


def test_clinvar_namespaces_are_distinct(upstream):
    tags = _Annotations(Counter())
    with gzip.open(upstream("clinvar_20261208_papu.vcf.gz"), "rt") as stream:
        for line in stream:
            if line.startswith("##"):
                tags.header(line.rstrip())
            elif not line.startswith("#"):
                cols = line.rstrip().split("\t")
                break
    assert cols[2] == "4484081" and tags.headers["ALLELEID"] == "1"
    assert tags.parse(cols, "GRCh38") == {1: {"ALLELEID:4588422", "CLNHGVS:NC_000024.10:g.284151T>A"}}
    assert tags.parse(cols, "GRCh37") == {1: {"ALLELEID:4588422"}}


def test_wrong_or_ambiguous_csq_is_not_a_lead(tmp_path):
    path = tmp_path / "mixed.vcf"
    path.write_text(
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Feature|ALLELE_NUM|Existing_variation|PUBMED|Note">\n'
        + HEADER + "11\t1\t.\tT\tA,G\t.\t.\tCSQ="
        "G|ENST000001.2|2|VCV000000002&rs4|134&135|VCV000000003,"
        "G|NM_1.1|1|VCV000000004|12|x,C|NM_1.2|2|VCV000000005|13|y,A|NM_1.3|1|VCV000000006\n"
        "11\t2\t.\tT\tA\t.\t.\tALLELEID=22;CLNHGVS=NC_000011.10:g.2T%3EA;CLNSIG=Likely_benign\n"
        "11\t3\t.\tT\tA,C\t.\t.\tALLELEID=2,3;CLNSIG=Pathogenic\n"
        "11\t4\t.\tT\tG\t.\t.\tCLNSIG=Pathogenic;CLNHGVS=NC_000011.10:g.4T>A\n"
        "11\t5\t.\tT\t*\t.\t.\tALLELEID=2\n"
        "11\t6\t.\tT\tA\t.\t.\tCLNHGVS=NC_000011.10:g.5del;VCV=PMID:123;VRS_ID=VCV000000003\n")
    counts = Counter()
    rows = [refs for _, _, refs in _references(path, True, sha256(), annotation_counts=counts)]
    assert rows == [["ENST000001.2", "PMID:134", "PMID:135", "VCV000000002"],
                    ["ALLELEID:22", "CLNHGVS:NC_000011.10:g.2T>A"], [], [], [], []]
    assert counts == {"CSQ": 1, "ALLELEID": 1, "CLNHGVS": 1, "CLNSIG": 2, "partial_records": 1}
    path.write_text('##INFO=<ID=ALLELEID,Number=A,Type=Integer,Description="Alleles">\n' + path.read_text())
    assert list(_references(path, True, sha256()))[2][2] == ["ALLELEID:2", "ALLELEID:3"]


def test_ambiguous_trimmed_consequence_uses_the_declared_allele_number(tmp_path):
    path = tmp_path / "repeat.vcf"
    for extra, number, expected in [("", "", []), ("|ALLELE_NUM", "|2", ["NM_123.4"])]:
        path.write_text('##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Feature' + extra + '">\n'
                        + HEADER + "11\t1\t.\tA\tT,AT\t.\t.\tCSQ=T|NM_123.4" + number + "\n")
        assert list(_references(path, True, sha256()))[0][2] == expected


def test_partial_annotations_preserve_coordinate_gaps_and_privacy(tmp_path, installed, capsys):
    path = tmp_path / "private.vcf"
    path.write_text('##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: '
                    "'Allele | Annotation | Feature_ID' \">\n"
                    + HEADER + "11\t1234567\t.\tT\tG\t.\t.\tANN=G|VCV000000002|NM_123.4;CLNSIG=Pathogenic\n"
                    "11\t5227002\t.\tT\tA\t.\t.\tALLELEID=102;CLNSIG=Likely_benign\tGT\tVCV000000003\n")
    args = ["watch", str(path), "--assembly", "GRCh38", "--expect", installed[0], "--fail-on", "incomplete"]
    assert brief_cli.main(args) == 1
    raw = capsys.readouterr().out
    assert not any(s in raw for s in ("private", "NM_123", "VCV000000", "Pathogenic", "Likely_benign", "1234567"))
    audit = json.loads(raw)
    assert audit["summary"]["unassessed_records"] == audit["summary"]["review"] == 1
    assert audit["normalization"]["records"] == 2 and audit["normalization"]["clinvar_links"] == 1
    assert audit["vcf_annotations"] == {"CLNSIG": 2, "ANN": 1, "ALLELEID": 1, "coordinate_gaps": 1}


def test_annotation_leads_use_verified_aliases_without_inferred_clinical_status(tmp_path, capsys):
    from biomount import observatory as obs
    from examples.observatory.demo import inputs

    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    bundle, vcf = tmp_path / "release", tmp_path / "private.vcf"
    pin = obs.build(tmp_path / "baseline", tmp_path / "current", "2026-12-01", bundle)["release_id"]
    # Clinical annotations are review leads only, even with a matching ID.
    # No genome assembly is being inferred for the unannotated sites here.
    vcf.write_text('##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Feature|MANE_SELECT">\n'
                   + HEADER + "21\t25891784\t.\tC\tT\t.\t.\tALLELEID=33127;CLNSIG=Benign\n"
                   "21\t25891784\t.\tC\tT\t.\t.\tCLNHGVS=NC_000021.9:g.25891784C>T\n"
                   "21\t25891784\t.\tC\tT\t.\t.\tCSQ=T|ENST00000000001.1|NM_000001.2\n"
                   "21\t25891784\t.\tC\tT\t.\t.\tCLNSIG=Pathogenic\n"
                   "21\t25891784\t.\tC\tT\t.\t.\tALLELEID=18088\n")
    args = ["watch", str(vcf), "--observatory", str(bundle), "--expect", pin, "--allow-sample"]
    assert brief_cli.main([*args, "--fail-on", "incomplete"]) == 1
    raw = capsys.readouterr().out
    assert all(s not in raw for s in ("ALLELEID:33127", "VCV000018088", "Benign", "Pathogenic", "ENST", "25891784"))
    report = json.loads(raw)
    assert report["summary"]["matches"] == report["summary"]["unchanged"] == 0
    assert [f["field"] for f in report["findings"]] == ["clinvar.vcv", "clinvar.vcv", "mane.transcript"]


@pytest.mark.parametrize("opaque", ["##assembly=mm10", "##reference=file:///mm10/GRCh38.fasta"])
def test_automatic_build_rejects_mixed_unsupported_reference(tmp_path, opaque):
    class Auto:
        assembly = None

        def select_assembly(self, assembly):
            self.assembly = assembly

        def resolve(self, columns, refs):
            return refs

    path = tmp_path / "mixed.vcf"
    path.write_text(opaque + "\n##contig=<ID=1,length=248956422>\n" + HEADER
                    + "1\t1\t.\tT\tA\t.\t.\tVCV=VCV000018088\n")
    auto = Auto()
    assert list(_references(path, True, sha256(), auto)) == [(4, None, ["VCV000018088"])]
    assert auto.assembly is None
