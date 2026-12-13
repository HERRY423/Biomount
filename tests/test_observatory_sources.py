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
