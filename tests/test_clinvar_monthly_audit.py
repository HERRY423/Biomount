"""Local fixtures for the public ClinVar monthly field comparison."""

import gzip
import hashlib
from io import BytesIO
import json
from pathlib import Path

import pytest

from benchmarks import clinvar_monthly_audit as audit


HEADER = b"#VariationID\tClinicalSignificance\tAssembly\n"


def release(*rows):
    stream = BytesIO(HEADER + "".join(f"{i}\t{value}\t{assembly}\n" for i, value, assembly in rows).encode())
    return audit.index(stream, limit=30)


def test_counts_variations_not_placements_and_rejects_ambiguous_transitions():
    before = release(
        (1, "Pathogenic", "GRCh37"), (2, "Likely pathogenic", "GRCh38"),
        (3, "Benign", "GRCh37"), (4, "Uncertain significance", "GRCh37"),
        (5, "Pathogenic/Likely pathogenic", "GRCh38"), (6, "-", "GRCh38"),
        (3, "Pathogenic", "GRCh38"), (1, "Pathogenic", "GRCh38"),
        (3, "Benign", "GRCh37"), (7, "Pathogenic; risk factor", "GRCh37"),
    )
    after = release(
        (4, "Pathogenic/Likely pathogenic", "GRCh38"), (3, "Pathogenic", "GRCh38"),
        (2, "Conflicting classifications of pathogenicity", "GRCh37"),
        (5, "Likely pathogenic", "GRCh38"), (6, "Pathogenic", "GRCh38"),
        (7, "Pathogenic", "GRCh38"), (8, "Pathogenic", "GRCh37"), (8, "Pathogenic", "GRCh38"),
    )
    result = audit.summarize(before, after)
    assert result["baseline"]["rows"] == 10
    assert result["baseline"]["distinct_ids"] == result["current"]["distinct_ids"] == 7
    assert result["baseline"]["single_value_ids"] == result["shared"] == 6
    assert result["added"] == result["removed"] == result["added_strict"] == result["removed_strict"] == 1
    assert result["shared_multiple_excluded"] == 1
    assert result["shared_single_changed_raw_label"] == 5
    assert result["strict"] == {
        "entered": 3, "entered_from": {"vus": 1, "missing": 1, "compound_with_p_lp": 1},
        "left": 1, "left_to": {"conflicting": 1},
    }
    assert result["include_compound"]["entered"] == 2
    assert result["strict_excluding_missing"]["entered"] == 2
    assert audit.group(2, [None, None, "Pathogenic, low penetrance"]) == "other"
    assert audit.summarize(after, before)["strict"]["left"] == 3


@pytest.mark.parametrize("row", [b"31\t-\tx", b"0\t-\tx", b"1a\t-\tx", b"2\t-"])
def test_invalid_rows_do_not_silently_disappear(row):
    with pytest.raises(ValueError):
        audit.index(BytesIO(HEADER + row), limit=30)


def test_refuses_wrong_archive_or_row_count(tmp_path):
    path = tmp_path / "archive.gz"
    data = gzip.compress(HEADER + b"2\tLikely benign\tGRCh38\n")
    path.write_bytes(data)
    sha = hashlib.sha256(data).hexdigest()
    meta = {"sha256": sha, "bytes": len(data)}
    assert audit.read(path, meta, (1, sha), limit=30)[2] == 1
    with pytest.raises(ValueError, match="row count"):
        audit.read(path, meta, (2, sha), limit=30)
    path.write_bytes(bytes(len(data)))
    with pytest.raises(ValueError, match="digest"):
        audit.read(path, meta, (1, sha), limit=30)


def test_stored_monthly_totals_balance():
    path = Path(__file__).resolve().parents[1] / "benchmarks/results/clinvar-monthly-audit.json"
    saved = json.loads(path.read_bytes())
    r = saved["comparison"]
    assert saved["strict_labels"] == sorted(audit.PATHOGENIC)
    for era, source, (rows, sha) in zip(("baseline", "current"), saved["sources"], audit.MONTHS.values()):
        assert source["sha256"] == sha and r[era]["rows"] == rows
        assert r[era]["distinct_ids"] == sum(r[era]["groups"].values())
    assert r["baseline"]["distinct_ids"] == r["shared"] + r["removed"]
    assert r["current"]["distinct_ids"] == r["shared"] + r["added"]
    assert r["shared_multiple_excluded"] == 0
    assert r["current"]["groups"]["p_lp"] == (
        r["baseline"]["groups"]["p_lp"] + r["added_strict"] - r["removed_strict"]
        + r["strict"]["entered"] - r["strict"]["left"]
    )
