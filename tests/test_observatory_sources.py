import gzip
import json
from pathlib import Path

import pytest

from biomount.observatory_sources import iter_records, validate_record


def records(tmp_path, source, raw, compressed=False):
    path = tmp_path / "input"
    data = raw.encode() if isinstance(raw, str) else raw
    path.write_bytes(gzip.compress(data) if compressed else data)
    return iter_records(source, path)


def vcv(number, body, tag="ClassifiedRecord"):
    return (f'<VariationArchive Accession="VCV{number:09d}" VariationID="{number}" Version="2">'
            f'<RecordStatus>current</RecordStatus><{tag}>{body}</{tag}></VariationArchive>')


def test_vcv_revisions():
    folder = Path(__file__).resolve().parents[1] / "examples" / "hybrid-discovery" / "local"
    for version, stars in ((2, 1), (62, 2)):
        (key, row), = iter_records("clinvar", folder / f"clinvar-{version}.xml.gz")
        assert key == "VCV000018088" and row["vcv"] == key + "." + str(version)
        assert row["classification"] == "Pathogenic" and row["review_stars"] == stars
        assert row["germline_submitters"] == row["vcv_submitters"] == (4 if version == 2 else 12)
        for bad in ({"version": True}, {"review_stars": -1}, {"classification": "private notes"},
                    {"variation_id": 1}, {"review_status": ["invalid"]}):
            with pytest.raises(ValueError):
                validate_record("clinvar", key, {**row, **bad})


def test_weekly_vcv_optional_classifications_and_legacy(tmp_path):
    raw = '<ClinVarVariationRelease xmlns="urn:fixture">'
    raw += vcv(1, "<SimpleAllele/><Classifications/>", "IncludedRecord")
    raw += vcv(2, "<Haplotype/><Classifications><NoClassification>"
               "<ReviewStatus>no classification provided</ReviewStatus></NoClassification></Classifications>")
    raw += vcv(3, "<Genotype/><Classifications><SomaticClinicalImpact><ReviewStatus>practice guideline"
               "</ReviewStatus><Description>not germline</Description></SomaticClinicalImpact></Classifications>"
               "<ClinicalAssertionList><ClinicalAssertion><GermlineClassification>Pathogenic"
               "</GermlineClassification></ClinicalAssertion></ClinicalAssertionList>")
    raw += vcv(4, "<ReviewStatus>no assertion provided</ReviewStatus><Interpretations>"
               '<Interpretation Type="Clinical significance"><Description>Benign</Description></Interpretation>'
               "</Interpretations>", "InterpretedRecord")
    raw += vcv(5, '<Classifications><GermlineClassification NumberOfSubmitters="3"><ReviewStatus>new review vocabulary'
               "</ReviewStatus></GermlineClassification></Classifications>").replace(
                   'Version="2"', 'Version="2" NumberOfSubmitters="9"')
    raw += "</ClinVarVariationRelease>"
    rows = [item for _, item in records(tmp_path, "clinvar", raw, True)]
    assert [r["variation_id"] for r in rows] == [1, 2, 3, 4, 5]
    assert [r["review_stars"] for r in rows] == [None, None, None, 0, None]
    assert [r["classification"] for r in rows] == [None, None, None, "Benign", None]
    assert rows[0]["record_type"] == "included"
    assert rows[2]["other_classifications_sha256"] and "not germline" not in json.dumps(rows)
    assert rows[4]["review_status"].startswith("sha256:")
    assert rows[4]["vcv_submitters"] == 9 and rows[4]["germline_submitters"] == 3


MANE = "#NCBI_GeneID\tsymbol\tHGNC_ID\tRefSeq_nuc\tEnsembl_nuc\tMANE_status\n"
HGNC = "hgnc_id\tsymbol\tname\tstatus\tensembl_gene_id\n"
WATCH = "Record ID,Title,OriginalPaperDOI,OriginalPaperPubMedID,RetractionNature,RetractionDate,Notes,\r\n"


def test_tables_keep_distinct_keys_and_exclude_text(tmp_path):
    mane = MANE + "1\tABC\tHGNC:1\tNM_123.4\tENST123.5\tMANE Select\n"
    mane += "1\tABC\tHGNC:1\tNR_456.1\tENST456.2\tMANE_Plus_Clinical\n"
    transcripts = dict(records(tmp_path, "mane", mane, True))
    assert transcripts["NM_123"]["refseq_nuc"] == "NM_123.4"
    assert transcripts["NR_456"]["mane_status"] == "MANE Plus Clinical"
    hgnc = "\ufeff" + HGNC + "HGNC:1\tABC\tprivate notes\tEntry Withdrawn\t\n"
    (key, gene), = records(tmp_path, "hgnc", hgnc)
    assert key == "HGNC:1" and gene["status"] == "Entry Withdrawn" and "private notes" not in str(gene)
    watch = WATCH + '1,"extra, title",Unavailable,0,Expression of concern,10/13/2020 0:00,"private\nnotes",\r\n'
    watch += "2,title,https://doi.org/10.1234/ABC,12345,Reinstatement,2025-01-01,,\r\n"
    events = dict(records(tmp_path, "retractions", watch))
    assert events["1"]["nature"] == "Expression of Concern" and events["1"]["notice_date"] == "2020-10-13"
    assert events["1"]["original_pmid"] is None and events["1"]["original_doi"] is None
    assert events["2"]["nature"] == "Reinstatement" and events["2"]["original_doi"] == "10.1234/abc"
    assert "title" not in str(events) and "notes" not in str(events)
    for source, key, row, field in (("hgnc", "HGNC:1", gene, "symbol"), ("mane", "NM_123", transcripts["NM_123"], "refseq_nuc"),
                                    ("retractions", "1", events["1"], "original_doi")):
        for bad in ({**row, "extra": "x"}, {**row, field: "private notes"}):
            with pytest.raises(ValueError):
                validate_record(source, key, bad)


@pytest.mark.parametrize("source,raw", [
    ("clinvar", "<ClinVarVariationRelease/>"),
    ("clinvar", vcv(1, "<SimpleAllele/>")),
    ("clinvar", vcv(1, "<SimpleAllele/><Classifications/>").replace("VCV000000001", "VCV000000002")),
    ("clinvar", vcv(1, "<Classifications><GermlineClassification/></Classifications>")),
    ("clinvar", "<ClinVarVCVRelease>" + vcv(1, "<Genotype/><Classifications/>")),
    ("mane", MANE),
    ("hgnc", HGNC + "HGNC:1\tABC\tshort\n"),
    ("hgnc", HGNC.rstrip() + "\tstatus\n"),
    ("retractions", WATCH + '1,"truncated'),
    ("retractions", WATCH + "1,title,Unavailable,0,Correction,2026-01-02,,unexpected\n"),
    ("unknown", ""),
])
def test_incomplete_or_invalid_inputs(tmp_path, source, raw):
    with pytest.raises(ValueError):
        list(records(tmp_path, source, raw))


def test_trailing_error_invalidates_whole_stream(tmp_path):
    good = HGNC + "HGNC:1\tABC\tname\tApproved\t\n"
    stream = records(tmp_path, "hgnc", good + "broken\n")
    assert next(stream)[0] == "HGNC:1"
    with pytest.raises(ValueError):
        next(stream)
    with pytest.raises(ValueError):
        list(records(tmp_path, "hgnc", gzip.compress(good.encode())[:-5]))


def test_upstream_vcv_coordinates_and_tumor_axes(upstream):
    # Same VCV, different kinds of evidence. Neither the SCVs nor the
    # disease-specific RCVs determine the aggregate VCV classification.
    (key, row), = iter_records("clinvar", upstream("VCV000013961.143.gz"))
    assert key == "VCV000013961" and row["allele_id"] == 29000
    assert row["classification"] == "Conflicting classifications of pathogenicity"
    assert row["somatic_clinical_impact"] == "Tier I - Strong"
    assert row["somatic_clinical_impact_review_status"] == "criteria provided, multiple submitters"
    assert row["oncogenicity_classification"] == "Oncogenic"
    assert row["oncogenicity_classification_review_status"] == "criteria provided, single submitter"
    assert row["coordinates"] == [
        dict(assembly="GRCh38", chrom="7", pos_vcf=140753336, ref_vcf="A", alt_vcf="T"),
        dict(assembly="GRCh37", chrom="7", pos_vcf=140453136, ref_vcf="A", alt_vcf="T"),
    ]
    assert row["canonical_spdi"] == "NC_000007.14:140753335:A:T"
    assert "NM_004333.6:c.1799T>A" in row["hgvs"] and "NC_000007.14:g.140753336A>T" in row["hgvs"]
    for invalid in ({"oncogenicity_classification": "untrusted"}, {"somatic_clinical_impact": "Pathogenic"},
                    {"allele_id": True}, {"canonical_spdi": "private"}, {"hgvs": ["private"]},
                    {"coordinates": [dict(row["coordinates"][0], extra="private")]},
                    {"requires_full_fasta": [dict(assembly="GRCh38", chrom="7", start=7, end=1)]}):
        with pytest.raises(ValueError):
            validate_record("clinvar", key, dict(row, **invalid))
    (key, row), = iter_records("clinvar", upstream("VCV000018088.62.xml.gz"))
    assert row["coordinates"][0]["pos_vcf"] == 25891784 and row["allele_id"] == 33127
    assert "somatic_clinical_impact" not in row and row["requires_full_fasta"] == []
    # Old signed release shards have no placement fields.
    for field in ("coordinates", "requires_full_fasta", "canonical_spdi", "hgvs", "allele_id"):
        row.pop(field)
    validate_record("clinvar", key, row)
    sample = upstream("VCV000018088.62.xml.gz")
    assert list(iter_records("clinvar", sample, legacy_clinvar=True)) == [(key, row)]


def simple(pos=1, ref="C", alt="CA", chrom="1", attrs=""):
    return ('<SimpleAllele VariationID="1" AlleleID="77"><Location>'
            f'<SequenceLocation Assembly="GRCh38" Chr="{chrom}" positionVCF="{pos}" '
            f'referenceAlleleVCF="{ref}" alternateAlleleVCF="{alt}" {attrs}/>'
            '</Location></SimpleAllele>')


def test_no_component_or_misbound_coordinates(tmp_path):
    def read(body):
        return next(records(tmp_path, "clinvar", vcv(1, body + "<Classifications/>")))[1]
    for tag in ("Haplotype", "Genotype", "ClinicalAssertion", "RCVList"):
        item = read("<Haplotype/>" + f"<{tag}>{simple()}</{tag}>")
        assert "allele_id" not in item and "coordinates" not in item
    for body in (simple() + simple(), simple() + "<Genotype/>", simple().replace('VariationID="1"', 'VariationID="2"')):
        with pytest.raises(ValueError, match="ClinVar allele"):
            read(body)
    # Alternate contigs are not primary chromosome placements.
    assert read(simple(attrs='Accession="NT_000123.4"'))["coordinates"] == []
    assert read(simple(attrs='Accession="NC_000001.10"'))["coordinates"] == []
    row = read(simple(8, "C" + "A" * 2001, "C"))
    assert row["coordinates"] == [] and row["requires_full_fasta"] == [
        dict(assembly="GRCh38", chrom="1", start=8, end=2009)]
    assert read(simple(8, "N", "A", attrs='stop="1234"'))["requires_full_fasta"][0]["end"] == 1234


def publisher(tmp_path, monkeypatch, template, allele, chrom="1", *, installed=True):
    # Exercise the actual RefGet file verifier with a short test chromosome.
    import hashlib
    from biomount import local, reference, observatory_sources as sources
    seq = template.encode()
    refget = "SQ." + reference.truncated(hashlib.sha512(seq))
    c = reference.Contig("GRCh38", chrom, reference.chromosome("GRCh38", chrom).accession, len(seq), refget)
    monkeypatch.setitem(reference.CONTIGS, ("GRCh38", chrom), c)
    monkeypatch.setattr(reference.CONFIG, "reference_dir", str(tmp_path))
    monkeypatch.setattr(local, "selected", lambda name, *, local_only: None)
    if installed:
        (tmp_path / refget).write_bytes(seq)
    key, item = next(records(tmp_path, "clinvar", vcv(1, allele + "<Classifications/>")))
    source = {"source": "clinvar", "key": key, "before": None, "after": json.dumps(item)}
    result, = sources.with_reference_windows([source])
    fields = json.loads(result["after"])
    validate_record("clinvar", key, fields)
    return fields


def test_window_replays_both_placements_and_detects_missing_terminators(tmp_path, monkeypatch):
    from biomount.observatory_sources import window_vrs
    sequence = "TTC" + "A" * 350 + "GT"
    row = publisher(tmp_path, monkeypatch, sequence, simple(3))
    coord, = row["coordinates"]
    window = coord["window"]
    assert window["start"] == 2 and window["bases"] == sequence[2:-1]
    assert (window["vrs_start"], window["vrs_end"]) == (3, 353)
    assert window_vrs(coord, 3, "C", "CA") == window_vrs(coord, 353, "A", "AA") == window["vrs_id"]
    for pos, ref, alt in ((2, "T", "A"), (3, "G", "A"), (354, "G", "GT"), (3, "C", "CN")):
        assert window_vrs(coord, pos, ref, alt) is None
    for invalid in ({"vrs_start": True}, {"vrs_id": "ga4gh:VA." + "z"*32}, {"start": 3},
                    {"bases": window["bases"][:-1]}, {"bases": window["bases"][:-1] + "A"},
                    {"bases": "N" + window["bases"][1:]}, {"extra": "private"}):
        bad = dict(coord, window=dict(window, **invalid))
        with pytest.raises(ValueError, match="allele"):
            validate_record("clinvar", "VCV000000001", dict(row, coordinates=[bad]))
    truncated = dict(coord, window=dict(window, bases=window["bases"][:-1]))
    assert window_vrs(truncated, 3, "C", "CA") is None


@pytest.mark.parametrize("sequence,chrom,allele", [
    ("C" + "A" * 2000 + "G", "1", simple()),
    ("CAAAN", "1", simple()),
    ("CAAAG", "1", simple(ref="G", alt="GA")),
    ("AAAAG", "MT", simple(ref="A", alt="AA", chrom="MT")),
    ("CAAAA", "1", simple()),
])
def test_normalization_failures_report_intervals(tmp_path, monkeypatch, sequence, chrom, allele):
    row = publisher(tmp_path, monkeypatch, sequence, allele, chrom)
    assert not row["coordinates"]
    gap, = row["requires_full_fasta"]
    assert gap["start"] == 1 and gap["chrom"] == chrom
    if len(sequence) > 2000:
        assert gap["end"] == len(sequence)


def test_explicit_windows_require_a_matching_real_file(tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="matching local RefGet"):
        publisher(tmp_path, monkeypatch, "CAAAG", simple(), installed=False)


def test_shifted_indel_matches_after_parquet_replay_without_local_fasta(tmp_path, monkeypatch, capsys):
    pytest.importorskip("pyarrow")
    from biomount import brief_cli, observatory as obs, reference
    from examples.observatory.demo import inputs

    sequence = "TTC" + "A" * 350 + "GT"
    publisher(tmp_path, monkeypatch, sequence, simple(3))
    inputs(tmp_path)
    old, new = tmp_path / "baseline", tmp_path / "current"
    for directory, allele in ((old, "<Haplotype/>"), (new, simple(3))):
        (directory / "clinvar.xml.gz").write_text(vcv(1, allele + "<Classifications/>"))
    bundle = tmp_path / "bundle"
    pin = obs.build(old, new, "2026-12-12", bundle, reference_windows=True)["release_id"]
    assert obs.verify(bundle, expect=pin, baseline=old, current=new)["replayed"]
    monkeypatch.setattr(reference.CONFIG, "reference_dir", str(tmp_path / "no_reference"))
    path = tmp_path / "case.vcf"
    path.write_text("##assembly=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "1\t353\t.\tA\tAA\t.\t.\t.\n1\t354\t.\tG\tGT\t.\t.\t.\n")
    assert brief_cli.main(["watch", str(path), "--observatory", str(bundle), "--expect", pin,
                           "--allow-sample", "--fail-on", "incomplete"]) == 1
    audit = json.loads(capsys.readouterr().out)
    assert audit["summary"]["unassessed_records"] == audit["summary"]["review"] == 1
    assert audit["normalization"]["failures"] == {"uncovered_requires_fasta": 1}
    assert audit["normalization"]["normalized"] == 1 and audit["observatory"]["reference_windows"]


def test_included_allele_explicit_no_classification_is_not_an_unknown_label(upstream, tmp_path):
    path = upstream("VCV000242470.1.gz")
    (key, row), = iter_records("clinvar", path)
    label = "no classification for the single variant"
    assert key == "VCV000242470" and row["record_type"] == "included"
    assert row["somatic_clinical_impact"] == row["oncogenicity_classification"] == label
    assert row["review_stars"] == 0 and not row["coordinates"]
    assert row["other_classifications_sha256"]
    original = gzip.decompress(path.read_bytes())
    changed = original.replace(f"<Description>{label}</Description>".encode(), b"<Description>novel wording</Description>")
    (_, updated), = records(tmp_path, "clinvar", changed)
    assert updated["somatic_clinical_impact"].startswith("sha256:")
    assert updated["other_classifications_sha256"] != row["other_classifications_sha256"]
    assert "novel wording" not in json.dumps(updated)


def test_combined_oncogenicity_stays_separate_from_germline_call(upstream):
    path = upstream("VCV000003290.22.gz")
    (key, row), = iter_records("clinvar", path)
    assert key == "VCV000003290"
    assert row["classification"] == "Pathogenic"
    assert row["oncogenicity_classification"] == "Oncogenic/Likely oncogenic"
    assert row["oncogenicity_classification_review_status"] == "criteria provided, multiple submitters, no conflicts"
    (_, old), = iter_records("clinvar", path, legacy_clinvar=True)
    assert "oncogenicity_classification" not in old
    assert old["other_classifications_sha256"] == row["other_classifications_sha256"]
