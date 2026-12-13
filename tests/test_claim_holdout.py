"""Offline baseline-only selection and blank review exports from small simulated monthly releases."""

import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest


@pytest.fixture
def draw(monkeypatch):
    path = Path(__file__).resolve().parents[1] / "examples/claim-holdout/build.py"
    spec = importlib.util.spec_from_file_location("holdout", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "GENES", ["HBB", "TP53"])
    monkeypatch.setattr(module, "SIZE", 3)
    return module


def source(draw, root, rows, *, baseline=True):
    name = draw.BASELINE if baseline else draw.FOLLOW_UP[0]
    path = root / name
    date = "2021-06-03" if baseline else "2026-12-03"
    columns = [*draw.COLUMNS, "Type"]
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join(row[key] for key in columns))
    raw = ("\n".join(lines) + "\n").encode()
    data = gzip.compress(raw, mtime=0)
    path.write_bytes(data)
    release = dict(sha256=hashlib.sha256(data).hexdigest(), uncompressed_sha256=hashlib.sha256(raw).hexdigest(),
                   released=date, rows=len(rows), bytes=len(data), url=draw.ARCHIVE + ("2021/" if baseline else "") + name)
    Path(str(path) + ".json").write_text(json.dumps(release))
    return path


def snv(number, gene="HBB", **values):
    return {"#AlleleID": str(80000000 + number), "VariationID": str(90000000 + number),
            "GeneSymbol": gene, "Assembly": "GRCh38", "Chromosome": "11", "PositionVCF": str(5227000 + number),
            "ReferenceAlleleVCF": "T", "AlternateAlleleVCF": "A", "ClinicalSignificance": "Benign",
            "ReviewStatus": "criteria provided, single submitter", "NumberSubmitters": "1", "LastEvaluated": "-",
            "Type": "single nucleotide variant", **values}


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_draw_strict_exclusions_and_fixed_order(draw, tmp_path):
    blocked, alleles = draw.excluded()
    source_rows = [snv(1), snv(2), snv(3), snv(4, "TP53"), snv(5, Assembly="GRCh37"),
                   snv(6, ReferenceAlleleVCF="TG"), snv(7, AlternateAlleleVCF="T"), snv(8, ReviewStatus="?"),
                   snv(9, ClinicalSignificance="-"), snv(10, VariationID=str(min(blocked))),
                   snv(11, **{"#AlleleID": str(min(alleles))}), snv(12), snv(12, "OTHER"),
                   snv(13), snv(14, **{"#AlleleID": snv(13)["#AlleleID"]})]
    path = source(draw, tmp_path, source_rows)
    meta, data = draw.scan(path)
    assert meta["eligible_by_gene"] == {"HBB": 3, "TP53": 1}
    assert len(meta["records"]) == 3 and "VCV" not in data.splitlines()[0].decode().split("\t")
    ids = [r["variation_id"] for r in meta["records"]]
    ordered = sorted((1, 2, 3), key=lambda n: draw.rank(90000000 + n, 80000000 + n))
    assert set(ids[:2]) == {90000004, 90000000 + ordered[0]} and ids[-1] == 90000000 + ordered[1]
    assert ids == [r["variation_id"] for r in draw.scan(source(draw, tmp_path, source_rows[::-1]))[0]["records"]]
    with pytest.raises(ValueError, match="fixed selection"):
        draw.select(path, tmp_path / "invalid", expect="0" * 64)
    assert not (tmp_path / "invalid").exists()
    path.write_bytes(path.read_bytes()[:-1] + b"X")
    with pytest.raises(ValueError, match="SHA-256"):
        draw.scan(path)


def test_missing_and_duplicate_rows_keep_all_cases_and_no_answers(draw, tmp_path, monkeypatch):
    selection = tmp_path / "selection"
    path = source(draw, tmp_path, [snv(1), snv(2), snv(3, "TP53")])
    first = draw.select(path, selection)
    monkeypatch.setattr(draw, "SELECTION_ID", first["selection_id"])
    path.unlink()  # No access to baseline archive during the follow-up scan.
    later = source(draw, tmp_path, [snv(2), snv(3, "TP53"), snv(3, "TP53", PositionVCF="5227999"),
                                   snv(4, "TP53"), snv(1, Assembly="GRCh37")], baseline=False)
    monkeypatch.setitem(draw.FOLLOWUP_SHA, later.name, draw.sha(later.read_bytes()))
    sample = tmp_path / "sample"
    second = draw.attach(selection, later, sample)
    later.unlink()  # The lightweight replay must work without either archive.
    out = tmp_path / "run"
    result = draw.replay(sample, out, second["sample_id"])
    assert result["scored"] is False and result["cases"] == 3
    blind = out / "blind"
    assert {p.name for p in blind.iterdir()} == {"cases.json", "first.tsv", "second.tsv", "sources.json",
                                                "source.tsv", "README.md"}
    source_rows = {r["claim"]: r for r in table(blind / "source.tsv")}
    assert len(source_rows) == 3
    for n in (1, 3):
        row = source_rows[f"VCV09000000{n}"]
        assert row["b_class"] == row["b_review"] == ""
    assert all(r["b_accession"] == r["claim"] + " [2026-12-03]" for r in source_rows.values())
    for form in ("first.tsv", "second.tsv"):
        rows = table(blind / form)
        assert {r["claim"] for r in rows} == set(source_rows)
        assert all(r["reviewer"] == r["decision"] == "" and r["panel_id"] == result["panel_id"] for r in rows)
    case_data = (blind / "cases.json").read_bytes()
    assert all(k not in case_data for k in (b'"status"', b'"pass"', b'"decision"', b'"failed_premises"'))
    provenance = json.loads((blind / "sources.json").read_bytes())
    assert {r["line"] for r in provenance["current"]["records"]} == {2, 3, 4}
    assert all(r["VariationID"] in {"90000002", "90000003"} for r in table(sample / "current.tsv"))
    with pytest.raises(ValueError, match="expected holdout"):
        draw.replay(sample, tmp_path / "other", "0" * 64)
    (sample / "current.tsv").write_text("tampered")
    with pytest.raises(ValueError, match="digest"):
        draw.replay(sample, tmp_path / "tampered", second["sample_id"])
