"""Check the independent identifier-link panels and paired scoring units."""

from collections import defaultdict

import pytest

from benchmarks.bioclaimbench import compare_notices as comparison, notice_links as notices
from biomount import delta_shards


@pytest.mark.parametrize(
    "month, totals",
    [
        ("02", (5178, 335, 2, 333, 2322, 2318)),
        ("03", (5583, 487, 1, 486, 2337, 2333)),
        ("05", (5278, 420, 1, 419, 2234, 2226)),
        ("07", (5626, 586, 4, 582, 2236, 2234)),
        ("10", (5343, 416, 0, 416, 2273, 2271)),
        ("11", (5191, 540, 1, 539, 2070, 2064)),
    ],
)
def test_entire_reciprocal_cohorts(month, totals):
    queries, records = notices.load(month)
    for name, query in queries.items():
        assert query["term"].startswith(f'"{name}"[pt] AND 2026/{month}/01:')
        assert query["term"].endswith("[EDAT]")
        assert sorted(set(query["ids"])) == query["ids"]
    pairs, stats = notices.linked(
        records, queries["Retraction Notice"]["ids"], "Retraction of", "Retraction in"
    )
    controls, _ = notices.linked(records, queries["Published Erratum"]["ids"], "Erratum for", "Erratum in")
    eligible = [(n, u) for n, u in controls if not notices.retracted(records[u])]
    assert (
        len(records),
        stats["forward"],
        stats["missing_pmid"],
        len(pairs),
        len(controls),
        len(eligible),
    ) == totals
    assert len(set(pairs)) == len(pairs)
    assert all(set(v) == {"entry", "links", "pt", "doi"} for v in records.values())
    assert not set(eligible).intersection(pairs)
    assert notices.CATALOG == delta_shards.BUNDLED_PIN


def test_forward_only_repeated_and_unlinked_are_not_three_positive_cases():
    rs = {
        1: {"links": [["of", 2], ["of", 2], ["of", 0], ["of", 3]]},
        2: {"links": [["in", 1]]},
        3: {"links": [["in", 4]]},
    }
    pairs, stats = notices.linked(rs, [1], "of", "in")
    assert pairs == [(1, 2)]
    assert stats == dict(
        notices=1, forward=4, missing_pmid=1, identified_unique=2, reciprocal=1, nonreciprocal=1, originals=1
    )


def test_cue_and_notice_identity_can_differ():
    rs = {
        1: {"doi": ["10.1234/notice"]},
        2: {"doi": []},
        3: {"doi": ["10.1234/other"]},
        7: {"doi": ["10.1234/original"]},
    }
    events = defaultdict(
        set,
        {
            (7, "pmid"): {("1", "retraction", "10.1234/notice")},
            (7, "doi"): {("2", "notice_history", "10.1234/other")},
            (7, "both"): {("1", "retraction", "10.1234/notice"), ("2", "notice_history", "10.1234/other")},
        },
    )
    pairs = [(1, 7), (2, 7), (3, 7)]
    r = notices.outcomes(rs, pairs, events)
    assert r[1, 7] == dict(pmid="exact", doi="missed", both="exact")
    assert r[2, 7]["both"] == "unverifiable"
    assert r[3, 7]["both"] == "other"
    totals = notices.score(rs, pairs, events)
    assert (totals["pairs"], totals["combined"], totals["exact_notice"], totals["mixed"]) == (3, 3, 1, 3)
    assert totals["different_or_unavailable"] == [[3, 7]]


def test_paired_changes_do_not_cancel_and_populations_must_match():
    def stage(*states):
        return {(i, i + 1): dict.fromkeys(("doi", "pmid", "both"), s) for i, s in enumerate(states)}

    before = stage("exact", "other", "missed")
    doi = stage("missed", "exact", "other")
    data = dict(before=before, doi=doi, mapped=doi)
    result = comparison.compare(data)
    assert result["doi"]["changes"]["publisher"] == {
        "exact_gained": 1,
        "exact_lost": 1,
        "cue_gained": 1,
        "cue_lost": 1,
    }
    assert not any(result["pmid"]["changes"]["identifiers"].values())
    with pytest.raises(ValueError, match="different or empty"):
        comparison.compare(dict(data, mapped=stage("exact")))
    with pytest.raises(ValueError, match="unexpected release"):
        comparison.compare(dict(data, undeclared=before))
    reviewed = comparison.compare(dict(data, reviewed=stage("missed", "missed", "other")))
    assert reviewed["both"]["changes"]["direction_check"] == {
        "cue_gained": 0,
        "cue_lost": 1,
        "exact_gained": 0,
        "exact_lost": 1,
    }
    context = comparison.compare(dict(data, reviewed=doi, context=stage("missed", "other", "missed")))
    assert context["pmid"]["changes"]["temporary_context"] == {
        "cue_gained": 0, "cue_lost": 1, "exact_gained": 0, "exact_lost": 1,
    }
    with pytest.raises(ValueError, match="unexpected release"):
        comparison.compare(dict(data, context=before))


def test_review_alone_never_counts_as_a_retraction():
    records = {1: {"doi": ["10.1234/update"]}, 2: {"doi": ["10.1234/target"]}}
    seen = defaultdict(set)
    for uid in records:
        seen[uid, "both"].add(("pair:10.1234/target 10.1234/update", "notice_direction", None))
        seen[uid, "both"].add(("1", "temporary_removal", "10.1234/update"))
    result = notices.score(records, [(1, 2)], seen)
    assert result["combined"] == result["exact_notice"] == result["notice_itself"] == 0
    assert result["missed"] == [[1, 2]]


def test_notice_weighting_gives_mass_retractions_one_vote_and_no_empty_interval():
    from benchmarks.bioclaimbench.notice_sensitivity import grouped

    rows = [[1, i, "missed", "exact"] for i in range(40, 50)]
    assert grouped(rows, 2, 3)["leave_one_notice_out"] is None
    result = grouped(rows + [[2, 51, "exact", "other"]], 2, 3)
    assert result["pair_delta"] == 9 / 11 and result["notice_delta"] == 0
    assert result["leave_one_notice_out"] == [-1, 1]
    assert result["exact_gained"] == 10 and result["exact_lost"] == 1


def test_may_erratum_and_temporary_removal_keep_their_own_labels(tmp_path):
    from biomount import radar

    _, records = notices.load("05")
    notice, original = 42171540, 41534798
    assert ["Erratum for", original] in records[notice]["links"]
    assert ["Erratum in", notice] in records[original]["links"]
    assert not notices.retracted(records[original])
    doi = records[original]["doi"][0]
    doc = tmp_path / "paper.qmd"
    doc.write_text(f"doi:{doi}\nPMID:{original}\nPMID:{original} doi:{doi}\n")
    result = radar.scan([doc])
    assert result["counts"] == {"temporary_removal": 3}
    assert result["unique_records"] == {"temporary_removal": 1}
    for hit in result["findings"]:
        assert hit["temporary_removal"] is True and hit["reported_kind"] == "retraction"
        assert "temporary removal" in hit["action"] and hit["notice_identity"] == "shared_doi"
        assert hit["notice"] == doi


def test_reversed_publisher_direction_from_july_remains_unassigned(tmp_path):
    from biomount import radar

    _, records = notices.load("07")
    notice, article = 42438885, 42104705
    assert ["Retraction of", article] in records[notice]["links"]
    assert ["Retraction in", notice] in records[article]["links"]
    source, target = (records[k]["doi"][0] for k in (article, notice))
    doc = tmp_path / "paper.qmd"
    doc.write_text(f"doi:{source}\ndoi:{target}\ndoi:{source} doi:{target}\n")
    report = radar.scan([doc])
    assert report["counts"] == {"notice_direction": 3}
    assert report["unique_records"] == {"notice_direction": 1}
    assert all((r["record_doi"], r["target_doi"], r["reason"]) == (source, target, "notice_as_target")
               for r in report["findings"])
