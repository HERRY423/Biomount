"""Independent reference tests. Only local fixtures and synthetic XML are used here."""

import importlib.util
import json
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "examples/independent-vcv/reference.py"
SPEC = importlib.util.spec_from_file_location("vcv_reference", SCRIPT)
vcv = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(vcv)


def xml(row):
    base, version = row["accession"].split(".")
    return f"""<ClinVarResult-Set>
 <VariationArchive Accession="{base}" Version="{version}" VariationID="{row['id']}"
                   RecordType="classified" DateLastUpdated="2026-01-01">
  <ClassifiedRecord>
   <SimpleAllele AlleleID="{row['allele']}" VariationID="{row['id']}">
    <GeneList><Gene Symbol="{row['genes'][0]}"><Location>
      <SequenceLocation Assembly="GRCh38" Chr="{row['chrom']}" start="1"/>
    </Location></Gene></GeneList>
    <Location><SequenceLocation Assembly="GRCh38" Chr="{row['chrom']}" positionVCF="{row['pos']}"
                 referenceAlleleVCF="{row['ref']}" alternateAlleleVCF="{row['alt']}"/></Location>
   </SimpleAllele>
   <RCVList><RCVAccession><RCVClassifications><GermlineClassification>
     <Description>Decoy condition</Description>
   </GermlineClassification></RCVClassifications></RCVAccession></RCVList>
   <Classifications><GermlineClassification DateLastEvaluated="{row['date']}" NumberOfSubmitters="{row['submitters']}">
     <ReviewStatus>{row['review']}</ReviewStatus><Description>{row['class']}</Description>
   </GermlineClassification></Classifications>
  </ClassifiedRecord>
 </VariationArchive></ClinVarResult-Set>""".encode()


def test_reference_is_independent_of_predictions_and_fixed(tmp_path, monkeypatch):
    out = tmp_path / "review.json"
    assert vcv.main(["--archive-only", "--out", str(out)]) == 0
    result = json.loads(out.read_bytes())
    assert not result["human_review"] and "comparison" not in result
    assert result["basis"] == {"locked_fields": 50}
    assert result["statuses"] == {"now_false": 16, "still_holds": 34}
    assert result["changed_classes"] == 3 and result["changed_stars"] == 15
    assert result["crossed_review_threshold"] == 14
    assert len({r["id"] for r in result["cases"]}) == 50
    with pytest.raises(FileExistsError):
        vcv.main(["--archive-only", "--out", str(out)])
    monkeypatch.setattr(vcv, "PANEL", out)
    with pytest.raises(ValueError, match="digest"):
        vcv.panel()


def test_exact_version_aggregate_and_placement():
    row = vcv.panel()[0]["a"]
    data, key = xml(row), row["accession"]
    parsed = vcv.extract(data, key)
    assert parsed["fields"] == row and parsed["placement_basis"] == "variant_vcf"
    assert parsed["archive_last_updated"] != row["date"]
    with pytest.raises(ValueError, match="wrong VariationArchive"):
        vcv.extract(data, vcv.panel()[0]["b"]["accession"])
    with pytest.raises(ValueError, match="invalid VCV"):
        vcv.extract(b"<!DOCTYPE injected>" + data, key)
    with pytest.raises(ValueError, match="exactly one"):
        vcv.extract(data.replace(b"<Classifications>", b"<Classifications><GermlineClassification/>"), key)
    without_location = data.replace(b'<Location><SequenceLocation Assembly="GRCh38"',
                                    b'<Location><SequenceLocation Assembly="GRCh37"')
    parsed = vcv.extract(without_location, key)
    assert parsed["placement_basis"] == "gene_chromosome_only"
    assert all(parsed["fields"][k] is None for k in ("pos", "ref", "alt"))


def test_receipted_xml_and_partial_coverage(tmp_path):
    pair, other = vcv.panel()[:2]
    folder = tmp_path / "raw"
    folder.mkdir()
    log = []
    for p in [pair, other]:
        for row in p["a"], p["b"]:
            key = row["accession"]
            item = {"accession": key, "url": vcv.EFETCH + key, "ok": True}
            if row == other["b"]:
                item.update(ok=False, error={"code": "network_error"})
            else:
                data = xml(row)
                (folder / (key + ".xml")).write_bytes(data)
                item.update(sha256=vcv.sha(data), size=len(data))
            log.append(json.dumps(item))
    log_path = tmp_path / "attempts.jsonl"
    log_path.write_text("\n".join(log))
    result = vcv.reference([pair, other], tmp_path)
    assert result["basis"] == {"two_xml": 1, "locked_fields": 1}
    assert result["sources"]["unavailable"] == [other["b"]["accession"]]
    assert result["sources"]["differences"] == [] and result["sources"]["verified_versions"] == 3
    (folder / (pair["a"]["accession"] + ".xml")).write_bytes(b"replacement")
    with pytest.raises(ValueError, match="XML bytes"):
        vcv.reference([pair, other], tmp_path)
    log_path.write_text("\n".join(log[:-1]))
    with pytest.raises(ValueError, match="incomplete attempts"):
        vcv.reference([pair, other], tmp_path)


def test_candidate_must_match_observed_values_and_exact_ids():
    first = vcv.panel()[0]
    ref = {**vcv.expected(first["a"], first["b"], first["panel_gene"]), "basis": "locked_fields"}
    assert ref["failed_premises"] == [2]
    with pytest.raises(ValueError, match="identities"):
        vcv.expected(first["a"], {**first["b"], "allele": "1"}, first["panel_gene"])
    with pytest.raises(ValueError, match="unrecognized"):
        vcv.expected(first["a"], {**first["b"], "review": "new label"}, first["panel_gene"])
    row = {"id": ref["id"], "baseline": True, "current": False, "status": "now_false", "failed_premises": [2],
           "premises": [
               {"field": "clinvar.classification", "variation_id": 582734, "op": "==", "value": "VUS",
                "record": "gene/ALK/record.json",
                "baseline": {"actual": "VUS", "pass": True}, "current": {"actual": "VUS", "pass": True}},
               {"field": "clinvar.review_status", "variation_id": 582734, "op": "<", "value": 2,
                "record": "gene/ALK/record.json",
                "baseline": {"actual": 1, "pass": True}, "current": {"actual": 2, "pass": False}},
           ]}
    report = {"format": "biomount.claim-evaluation.v1", "contains_sample_data": False, "redacted": False,
              "claims": [row]}

    def check():
        return vcv.compare([ref], {**report, "evaluation_id": vcv.digest(report)})

    assert check()["matched"] == 1
    row["premises"][1]["current"]["actual"] = 3
    assert check()["differences"] == [{"id": "VCV000582734", "fields": ["current_stars"]}]
    report["claims"].append(row)
    with pytest.raises(ValueError, match="duplicate"):
        check()


def test_optional_capture_uses_only_fixed_accessions_and_retries_offline(tmp_path, monkeypatch):
    import io
    import sys
    import types
    from urllib.error import HTTPError

    monkeypatch.setitem(sys.modules, "reference", vcv)
    spec = importlib.util.spec_from_file_location("capture", SCRIPT.with_name("capture.py"))
    capture = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(capture)
    pair, calls, pauses = vcv.panel()[0], [], []

    def fetch(url, timeout):
        calls.append(url)
        if len(calls) == 1:
            raise HTTPError(url, 429, "retry", {"Retry-After": "120"}, io.BytesIO())
        return io.BytesIO(xml(pair["a" if url.endswith(".8") else "b"]))

    monkeypatch.setattr(capture, "panel", lambda: [pair])
    monkeypatch.setattr(capture, "build_opener", lambda _: types.SimpleNamespace(open=fetch))
    monkeypatch.setattr(capture, "time", types.SimpleNamespace(sleep=pauses.append))
    folder = tmp_path / "downloads"
    assert capture.capture(folder) == 0
    assert calls == [vcv.EFETCH + pair[k]["accession"] for k in ("a", "b", "a")]
    assert pauses[0] == 120
    result = vcv.reference([pair], folder)
    assert result["basis"] == {"two_xml": 1}
    assert len(result["sources"]["failed_requests"]) == 1
    with pytest.raises(FileExistsError):
        capture.capture(folder)
