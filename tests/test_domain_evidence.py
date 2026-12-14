"""Offline fixtures use invented values and public-format columns, never patient assertions."""

import gzip
import hashlib
import json
from pathlib import Path

import pytest

from biomount import domain_evidence as domain
from biomount.brief_cli import main


EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "domain-evidence"
VCV = "VCV000000001"
KEY = "chr1:100:A:T:ENST00000000001"
NATIVE = dict(release="fixture", source_url="https://example.org/synthetic/test", synthetic=True)


def build(tmp_path, source, name="test", **options):
    path = tmp_path / (name + ".db")
    manifest = domain.build(source, path, **options)
    assert manifest["index_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert manifest["source_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()
    return path, manifest["index_sha256"]


def fetch(pair, provider="clinvar", key=VCV, field="somatic_impact"):
    return domain.lookup(pair[0], provider, key, field, expect=pair[1])


def example(tmp_path, name="before"):
    return build(tmp_path, EXAMPLES / (name + ".tsv"), name=name)


def test_two_releases_keep_clinical_axes_independent(tmp_path):
    old, new = example(tmp_path), example(tmp_path, "after")
    for field, first, second in [
        ("somatic_impact", "Tier II", "Tier I"),
        ("oncogenicity", "Likely oncogenic", "Oncogenic"),
        ("germline", "Uncertain significance", "Uncertain significance"),
    ]:
        a, b = fetch(old, field=field), fetch(new, field=field)
        change = domain.compare(a, b)
        assert a["value"] == first and b["value"] == second
        assert a["release"] == "fixture-1" and b["release"] == "fixture-2"
        assert a["source_line"] and a["source_url"].startswith("https://example.org/synthetic/")
        assert change["status"] == ("changed" if first != second else "unchanged")
        assert change["context_changes"] == ["review_status", "revision"]
    assert domain.compare(fetch(old), fetch(new, field="oncogenicity"))["reason"] == "different_selector"
    missing = fetch(old, key="VCV000000007")
    assert missing["status"] == "missing" and missing["value"] is None
    assert domain.compare(missing, missing)["status"] == "undetermined"
    assert domain.compare(fetch(new), fetch(old))["reason"] == "revision_conflict"


def test_all_normalized_rows_are_addressable_in_one_verified_batch(tmp_path, monkeypatch):
    path, pin = example(tmp_path)
    calls = []
    sha = domain._sha
    monkeypatch.setattr(domain, "_sha", lambda p: calls.append(p) or sha(p))
    lines = (EXAMPLES / "before.tsv").read_text().splitlines()[1:]
    results = domain.lookup_many(path, (line.split("\t")[:3] for line in lines), expect=pin)
    assert calls == [path] and len(results) == 17
    assert {r["provider"] for r in results} == set(domain.PROFILES)
    for line, r in enumerate(results, 2):
        assert r["source_line"] == line and r["synthetic"] and r["status"] == "observed"
        assert r["value"] == json.loads(lines[line-2].split("\t")[3])
    homologs = next(r for r in results if r["provider"] == "ensembl")
    assert homologs["value"] == ["ENSMUSG00000000001", "ENSMUSG00000000002"]
    assert homologs["context"]["target_assembly"] == "GRCm39"


@pytest.mark.parametrize("provider,key,field,change", [
    ("clinvar", VCV, "somatic_impact", {"condition": "NCIT:C99"}),
    ("clinvar", VCV, "somatic_impact", {"setting": "therapeutic"}),
    ("clinvar", VCV, "somatic_impact", {"allele_id": "98"}),
    ("spliceai", KEY, "DS_AG", {"transcript": "ENST00000000001.2"}),
    ("revel", KEY, "score", {"calibration": "other"}),
    ("alphamissense", KEY, "am_pathogenicity", {"assembly": "GRCh37"}),
    ("clingen", "HGNC:1@MONDO:0000001", "cspec", {"inheritance": "HP:0000007"}),
    ("opentargets", "ENSG00000000001@EFO_0000001", "score", {"dataset": "associationByOverallIndirect"}),
    ("ensembl", "ENSG00000000001@10090", "orthologs", {"target_sequence_sha256": "c"*64}),
])
def test_guarded_comparison(tmp_path, provider, key, field, change):
    initial = fetch(example(tmp_path), provider, key, field)
    changed = dict(initial, context={**initial["context"], **change}, release="next")
    rejected = domain.compare(initial, changed)
    assert rejected["status"] == "incomparable" and rejected["context_changes"] == list(change)
    assert domain.compare(initial, dict(initial, synthetic=False))["reason"] == "different_origin"


def test_new_files_only_and_authenticate_before_read(tmp_path):
    path, pin = example(tmp_path)
    with pytest.raises(FileExistsError):
        domain.build(EXAMPLES / "after.tsv", path)
    assert fetch((path, pin))["value"] == "Tier II"
    with pytest.raises(ValueError, match="invalid provider"):
        fetch((path, pin), key="VCV000000000")
    path.write_bytes(path.read_bytes() + b"changed")
    with pytest.raises(ValueError, match="digest"):
        fetch((path, pin))


@pytest.mark.parametrize("old,new", [
    ("Tier II", "Pathogenic"), ("Likely oncogenic", "Tier I"),
    ("NCIT:C0001", "other"), ('"allele_id":"17"', '"allele_id":"23"'),
    ('"taxon":"9606"', '"taxon":"9606","taxon":"9606"'),
    ("ENSMUSG00000000002", "ENSMUSG00000000001"),
    ("ENSMUSG00000000002", "ENSG00000000002"),
    ("GRCm39", "GRCh38"), ("a"*64, "a"*63),
    ("ENST00000000001.1", "ENST00000000002.1"),
    ('"model":', '"extra":'), ("0.09", "true"), ("0.09", "-0.1"), ("0.09", "NaN"),
    ("0.09", "1e-9999"), ("0.09", "1.01"), ("fixture-1", "latest"), ("fixture-1", "fixture-2"),
    ("https://example.org", "https://secret@anywhere.invalid"), ("\ttrue\n", "\tfalse\n"),
])
def test_reject_bad_identity_scope_and_score_without_publishing(tmp_path, old, new):
    content = (EXAMPLES / "before.tsv").read_text()
    assert old in content
    src = tmp_path / "source.tsv"
    src.write_text(content.replace(old, new, 1))
    with pytest.raises(ValueError):
        domain.build(src, tmp_path / "out.db")
    assert not (tmp_path / "out.db").exists()


@pytest.mark.parametrize("target,assembly,prefix", [("10116", "mRatBN7.2", "ENSRNOG"), ("9544", "Mmul_10", "ENSMMUG")])
def test_taxon_specific_namespaces(tmp_path, target, assembly, prefix):
    src = tmp_path / "input.tsv"
    content = (EXAMPLES / "before.tsv").read_text()
    src.write_text(content.replace("10090", target).replace("GRCm39", assembly).replace("ENSMUSG", prefix))
    row = fetch(build(tmp_path, src), "ensembl", "ENSG00000000001@" + target, "orthologs")
    assert len(row["value"]) == 2 and all(x.startswith(prefix) for x in row["value"])


def test_clinvar_summary_adapter_and_incomplete_stream(tmp_path):
    # Additional source columns are not copied. Missing axes stay absent.
    table = ("#AlleleID\tVariationID\tAssembly\tClinicalSignificance\tReviewStatus\tSomaticClinicalImpact\t"
             "ReviewStatusClinicalImpact\tOncogenicity\tReviewStatusOncogenicity\tVCV\tIgnored\n"
             "9\t1\tGRCh38\tBenign\tpractice guideline\tTier III\treviewed by expert panel\t-\t-\tVCV000000001.3\tKEEP_OUT\n"
             "8\t2\tGRCh38\t-\t-\tTier IV\tpractice guideline\tOncogenic\tpractice guideline\tVCV000000002.5\tKEEP_OUT\n")
    path = tmp_path / "extract.tsv.gz"
    path.write_bytes(gzip.compress(table.encode()))
    index = build(tmp_path, path, mode="clinvar", **NATIVE)
    assert b"KEEP_OUT" not in index[0].read_bytes()
    impact = fetch(index)
    assert impact["value"] == "Tier III" and impact["context"]["revision"] == "3"
    assert impact["context"]["review_status"] == "reviewed by expert panel"
    assert fetch(index, field="germline")["context"]["review_status"] == "practice guideline"
    assert fetch(index, field="oncogenicity")["status"] == "missing"
    assert fetch(index, key="VCV000000002")["value"] == "Tier IV"
    for malformed in (table + table.splitlines(True)[1], table.replace("VCV000000001", "VCV000000099"),
                      table.replace("ReviewStatusClinicalImpact", "ReviewStatus")):
        path.write_bytes(gzip.compress(malformed.encode()))
        with pytest.raises(ValueError):
            build(tmp_path, path, "other", mode="clinvar", **NATIVE)
    path.write_bytes(path.read_bytes()[:-8])
    with pytest.raises(ValueError):
        build(tmp_path, path, "other", mode="clinvar", **NATIVE)


def test_open_targets_jsonl_accepts_only_unique_typed_pairs(tmp_path):
    path = tmp_path / "associations.jsonl"
    item = dict(targetId="ENSG00000000001", diseaseId="EFO_1234", score=0.5, evidenceCount=18)
    options = {**NATIVE, "mode": "opentargets", "dataset": "associationByOverallDirect"}
    path.write_text(json.dumps(item) + "\n")
    index = build(tmp_path, path, **options)
    key = "ENSG00000000001@EFO_1234"
    assert fetch(index, "opentargets", key, "score")["value"] == 0.5
    assert fetch(index, "opentargets", key, "evidenceCount")["value"] == 18
    bad = [dict(item, diseaseId="lung"), dict(item, evidenceCount=True), dict(item, score=float("inf")), item]
    for extra in bad:
        path.write_text(json.dumps(item) + "\n" + json.dumps(extra) + "\n")
        with pytest.raises(ValueError):
            build(tmp_path, path, "other", **options)


def test_admin_cli_offline(tmp_path, capsys):
    def run(*args):
        assert main(["admin", "domain", *map(str, args)]) == 0
        return json.loads(capsys.readouterr().out)
    first, second = tmp_path / "first.db", tmp_path / "second.db"
    left, right = (run("build", EXAMPLES / (name + ".tsv"), dest)["index_sha256"]
                   for name, dest in (("before", first), ("after", second)))
    query = ["--expect", left, "--provider", "clinvar", "--key", VCV, "--field", "somatic_impact"]
    assert run("lookup", first, *query)["value"] == "Tier II"
    assert run("compare", first, second, *query, "--expect-after", right)["status"] == "changed"
    assert main(["admin", "domain", "lookup", str(second), *query]) == 2
    assert "digest mismatch" in capsys.readouterr().err
