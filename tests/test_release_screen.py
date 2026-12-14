"""Compare alert policies with the declared field rule, without clinical ground truth."""

import json
from pathlib import Path

import pytest

from benchmarks import release_screen as screening


def row(vid, stars=1, label="Benign"):
    return [{"variation_id": vid, "review_stars": stars, "classification": label}]


def release(day, **entries):
    return day, entries, len(entries), "synthetic"


def test_changes_inside_a_review_group_and_repeated_alleles():
    report = screening.compare([
        release("2019-12-01", a=[], b=[], c=[]),
        release("2020-01-01", a=row(1), b=row(2), c=row(3)),
        release("2020-02-01", a=row(1, 2), b=row(2, 0), c=row(3, 2, "Likely benign")),
        release("2020-03-01", a=row(1, 2, "Likely benign"), b=row(2, 0), c=row(3, 2, "Likely benign")),
    ])
    counts = report["all"]
    assert counts["slots"] == 6 and not counts["gaps"]
    assert counts["rule_break"] == {"events": 3, "alleles": 2}
    assert counts["both_predicates_broken"] == {"events": 1, "alleles": 1}
    screens = counts["screens"]
    assert screens["classification"]["missed"] == {"events": 1, "alleles": 1}
    assert screens["any_star"]["extra"]["events"] == 1
    assert screens["any_star"]["missed"]["events"] == 1
    assert screens["classification_or_any_star"]["extra"]["events"] == 1
    assert report["excluded_peak_target"] == "2020-02-01"
    assert report["without_peak_interval"]["rule_break"] == {"events": 1, "alleles": 1}


def test_missing_and_ambiguous_records_are_not_bridged_or_called_stable():
    a = dict(a=row(1), b=row(2), c=row(3), d=row(4))
    b = dict(a=[], b=row(2, None), c=row(3) * 2, d=row(5))
    report = screening.compare([
        release("2020-01-01", **a), release("2020-02-01", **b),
        release("2020-03-01", **{**a, "a": row(1, 3)}),
    ])
    assert report["all"]["gaps"] == {
        "target_missing": 1, "target_unmapped": 1, "target_ambiguous": 1, "target_different_variation_id": 2,
        "origin_missing": 1, "origin_unmapped": 1, "origin_ambiguous": 1,
    }
    assert report["all"]["comparable"]["events"] == report["all"]["rule_break"]["events"] == 0
    assert all(period["comparable"] == 0 for period in report["intervals"])
    with pytest.raises(ValueError, match="same allele"):
        screening.interval("2020-01-01", "2020-02-01", a, {})


def test_report_matches_backtest_and_count_identities():
    root = Path(__file__).resolve().parents[1] / "benchmarks/results"
    report = json.loads((root / "release-screen.json").read_bytes())
    panel = json.loads((root / "fragility-anchor.json").read_bytes())
    assert report["projections_sha256"] == panel["projections_sha256"]
    assert report["ids_sha256"] == panel["selection"]["ids_sha256"]
    test = panel["test"]
    assert report["all"]["slots"] == test["counts"]["slots"]
    assert report["all"]["comparable"]["events"] == test["counts"]["comparable"]
    assert report["all"]["rule_break"]["events"] == test["outcomes"]["either"]["events"]
    assert report["all"]["rule_break"]["alleles"] == test["outcomes"]["either"]["affected_alleles"]
    intervals = report["intervals"]
    assert len(intervals) == test["intervals"] and intervals[0]["origin"] == test["first_origin"]
    for period in intervals:
        assert period["slots"] == report["alleles"] == period["comparable"] + sum(period["gaps"].values())
        assert period["rule_break"] == (period["classification"] + period["cross_two_stars"]
                                        - period["both_predicates_broken"])
    for name in ("all", "without_peak_interval"):
        summary = report[name]
        assert summary["slots"] == sum(summary["gaps"].values()) + summary["comparable"]["events"]
        for screen in summary["screens"].values():
            assert screen["alerts"]["events"] == screen["matched"]["events"] + screen["extra"]["events"]
            assert summary["rule_break"]["events"] == screen["matched"]["events"] + screen["missed"]["events"]


def test_sql_control_requires_exact_identities_not_just_counts(monkeypatch):
    before = {"a": row(1), "b": row(2)}
    after = {"a": row(1, 2), "b": row(2)}
    assert screening.sql_control(before, after) == ({"a", "b"}, {"a"})
    monkeypatch.setattr(screening, "sql_control", lambda *_: ({"a", "b"}, {"b"}))
    with pytest.raises(ValueError, match="SQL and Python disagree"):
        screening.interval("2020-01-01", "2020-02-01", before, after)


def test_small_replay_rejects_modified_record_with_original_metadata(tmp_path, monkeypatch):
    import gzip
    from argparse import Namespace

    path = tmp_path / "projection.gz"
    raw = b'{"size":1}\n["day",{},1,"digest"]\n'
    monkeypatch.setattr(screening, "PANEL_DIGEST", screening.digest(raw))
    path.write_bytes(gzip.compress(raw))
    args = Namespace(projection=path)
    selection, data = screening.panel_data(args)
    assert selection == {"size": 1} and list(data) == [["day", {}, 1, "digest"]]
    path.write_bytes(gzip.compress(raw.replace(b"{}", b'{"a":[]}')))
    with pytest.raises(ValueError, match="unexpected replay input"):
        screening.panel_data(args)
