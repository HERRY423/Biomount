"""Paired catalog comparison and right-censored follow-up for raw Watch links."""

from datetime import timedelta

import pytest

from benchmarks.bioclaimbench import notice_calendar as calendar


def test_december_update_preserves_pair_denominators():
    data = calendar.read(calendar.OBSERVATIONS, calendar.CAPTURE)
    result = calendar.summarize(data)
    controls, positives = (result["december_links"][k] for k in ("errata", "retractions"))
    assert positives["notices"] == 224 and positives["reciprocal"] == 219
    assert positives["missing_pmid"] == 1 and positives["originals"] == 218
    assert controls["reciprocal"] == 1622 and controls["excluded"] == 27
    before, after = result["december"].values()
    rows = calendar.table(data).decode().splitlines()
    assert len(rows) == 220 and all(len(row.split("\t")) == 7 for row in rows)
    assert sum(row.endswith("\tmissed\texact") for row in rows) == 3
    assert sum(row.endswith("\tother\tother") for row in rows) == 1
    assert (before["pairs"], before["gained"], before["lost"]) == (161, 3, 0)
    assert (after["pairs"], after["gained"], after["lost"]) == (58, 0, 0)
    for mode in calendar.MODES:
        assert before["control_flags"][mode] == after["control_flags"][mode] == 0
        assert before["matches_another_notice"][mode] == 1
        assert before["outcomes"][mode]["exact"] == (81 if mode == "bundled" else 84)
        assert after["outcomes"][mode] == {"exact": 35, "missed": 23}
        assert result["screens"][mode]["lines"] == 10619
    follow = result["watch"]["follow_up_days"]
    assert sum(result["watch"]["first_seen"].values()) == result["watch"]["pairs"] == 906
    for days, stats in zip(("0", "7", "28"), ((848, 5, 5), (761, 5, 18), (411, 4, 15))):
        group = follow[days]
        assert tuple(group[k] for k in ("eligible", "first", "later")) == stats
        assert group["eligible"] + group["censored"] == 906
        assert group["first"] + group["gained"] - group["lost"] == group["later"]
    data["scans"]["weekly"]["meta"]["files"][0] = "changed"
    with pytest.raises(ValueError, match="unpaired"):
        calendar.summarize(data)


def test_thursday_is_an_extra_observation_but_cannot_complete_a_week():
    dates = calendar.DAYS
    watch = {d.isoformat(): [] for d in dates}
    for idx in (-2, -1):
        watch[dates[idx].isoformat()] = [["id", "doi"]]
    pairs = {1: (dates[-2], {"id"}, {"doi"}), 2: (dates[-2] + timedelta(days=1), {"id"}, {"doi"})}
    report = calendar.arrivals(pairs, watch)
    assert report["first_seen"] == {"2026-12-11": 2}
    assert report["counts"]["before_entry"] == 1 and report["counts"]["after_last_friday"] == 1
    assert report["follow_up_days"]["0"]["eligible"] == 1
    assert report["follow_up_days"]["7"]["eligible"] == 0
    del watch[dates[-1].isoformat()]
    with pytest.raises(ValueError, match="missing capture"):
        calendar.arrivals(pairs, watch)


def test_early_gains_do_not_cancel_lost_notices_and_controls():
    pairs = {"retractions": [(1, 3), (1, 4), (2, 5)], "errata": [(7, 6)]}
    records = {1: {"doi": ["d"]}, 2: {"doi": ["e"]}, 5: {"links": []}}
    scans = {"bundled": {5: {"e"}}, "weekly": {3: {"d"}, 4: {"d"}, 5: {"d"}, 6: {""}}}
    out = calendar.partition(records, pairs, scans)
    assert (out["gained"], out["lost"], out["largest_notice"]) == (2, 1, 2)
    assert out["pair_difference"] == 1 / 3 and out["equal_notice_difference"] == 0
    assert out["control_flags"] == {"bundled": 0, "weekly": 1}
    assert out["outcomes"]["weekly"]["other"] == 1
