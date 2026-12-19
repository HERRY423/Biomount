"""Keep publisher links distinct from notices, aliases and downstream study labels."""

import gzip
from collections import Counter
from hashlib import sha256
import json

import pytest

from biomount import delta_shards, observatory, radar, radar_records
from biomount.storage import json_bytes
from scripts import build_shards, pmc_identifiers as pmc, publisher_directions as guard, publisher_updates as pub

NOTICE = "10.1234/notice"
ORIGINAL = "10.1234/paper"
DATE = [2026, 7, 1]


def projection(updates):
    return [["2026-07", NOTICE, DATE, updates]]


@pytest.mark.parametrize("compress", [False, True])
def test_reason_code_requires_the_pinned_file_and_a_complete_token(tmp_path, compress):
    path = tmp_path / "watch.csv"

    def write(text):
        raw = text.encode("utf-8-sig")
        if compress:
            raw = gzip.compress(raw, mtime=0)
        path.write_bytes(raw)
        return sha256(raw).hexdigest()

    old = write("Record ID,Notes\n1,Temporary Removal\n")
    assert observatory._temporary_removals(path, old) is None
    new = write("#Record ID,Reason,Notes,\n2,Temporary Removal Proposed,,\n"
                '3,"Other; Temporary Removal ; x","two\nlines",\n'
                "1,Temporary Removal;,,\n5,,Temporary Removal,\n")
    with pytest.raises(ValueError, match="wrong source"):
        observatory._temporary_removals(path, old)
    assert observatory._temporary_removals(path, new) == ["1", "3"]
    for rows in ("Record ID,Reason,Reason\n",
                 "Record ID,Reason\n01,Temporary Removal\n",
                 "Record ID,Reason\n1,Temporary Removal\n1,Temporary Removal\n"):
        with pytest.raises(ValueError):
            observatory._temporary_removals(path, write(rows))


@pytest.mark.parametrize("codec", ["gzip", "bz2"])
def test_temporary_reason_follows_record_across_aliases_without_spreading(tmp_path, codec):
    def event(key, kind):
        return dict(id=key, source="retractions", kind=kind, notice=ORIGINAL, date="2026-07-01")

    events = [(["doi:" + ORIGINAL, "PMID:1"], event("8", "retraction")),
              (["PMID:1"], event("9", "reinstatement")),
              (["PMID:2"], event("10", "reinstatement")),
              (["PMID:3"], event("11", "retraction"))]
    inputs = {"retractions.csv": {"sha256": "b" * 64, "temporary_removals": ["10", "8"]}}
    coverage = {"retractions": {"scope": "test", "temporary_removals": 2}}
    out = tmp_path / "data"
    release = build_shards.build(events, out, "2026-07-01", inputs, coverage, codec=codec)
    doc = tmp_path / "cite.md"
    doc.write_text("doi:" + ORIGINAL + "\nPMID:1\nPMID:2\nPMID:3\n")
    report = radar.scan([doc], root=out, expect=release["manifest_sha256"])
    assert report["counts"] == dict(temporary_removal=1, notice_history=2, reinstatement=1, retraction=1)
    rows = {(row["line"], row["id"]): row for row in report["findings"]}
    assert "temporary removal" in rows[1, "8"]["action"] and "share a DOI" in rows[1, "8"]["action"]
    assert rows[2, "8"]["reported_kind"] == "retraction" and "temporary_removal" not in rows[2, "9"]
    assert rows[3, "10"]["reported_kind"] == "reinstatement"
    assert all("temporary_removal" not in r for r in rows.values() if r["id"] in ("9", "11"))
    path = out / "radar.json"
    original = path.read_bytes()
    for ids, count, source in (([8], 1, "b"*64), (["8", "10"], 2, "b"*64),
                               (["1", "1"], 2, "b"*64), (["0"], 1, "b"*64),
                               (["1"], True, "b"*64), ([], 1, "b"*64), (["1"], 1, "unverified"),
                               (["pair:123"], 1, "b"*64), (None, 1, "b"*64)):
        manifest = json.loads(original)
        row = manifest["inputs"]["retractions.csv"]
        row["sha256"] = source
        if ids is None:
            del row["temporary_removals"]
        else:
            row["temporary_removals"] = ids
        manifest["coverage"]["retractions"]["temporary_removals"] = count
        raw = json_bytes(manifest)
        path.write_bytes(raw)
        with pytest.raises(ValueError, match="invalid delta shard"):
            delta_shards.Shards(out, expect=sha256(raw).hexdigest())


def test_only_unambiguous_publisher_retractions_with_two_real_identifiers():
    good = ["publisher", "retraction", ORIGINAL, DATE]
    rows = projection([good, good,
                       ["publisher", "retraction", NOTICE, DATE],
                       ["publisher", "correction", "10.1234/correction", DATE],
                       ["publisher", "erratum", "10.1234/fix", DATE],
                       ["publisher", "withdrawal", "10.1234/withdrawn", DATE],
                       ["publisher", "retraction", "10.1234/unknown", DATE[:2]],
                       ["publisher", "retraction", "10.1234/bad", [2026, 2, 30]],
                       ["publisher", "retraction", "10.1234/future", [2026, 12, 19]],
                       ["publisher", "retraction", "10.1234/date", DATE],
                       ["publisher", "retraction", "10.1234/date", [2026, 7, 2]],
                       ["publisher", "retraction", "10.1234/conflict", DATE],
                       ["publisher", "correction", "10.1234/conflict", DATE],
                       ["publisher", "retraction", "invalid DOI", DATE],
                       ["retraction-watch", "retraction", "10.1234/watch", DATE]])
    stats = Counter()
    assert list(pub.selected(rows, stats)) == [((ORIGINAL, NOTICE), "2026-07-01")]
    assert stats["ambiguous"] == stats["invalid_date"] == stats["outside_scope"] == 2
    assert stats["self_links"] == 1


def test_publisher_supplement_respects_capture_time_and_byte_pin(tmp_path, monkeypatch):
    pairs, counts = pub.links()
    assert len(pairs) == 11606 and counts["works"] == 13954
    path = tmp_path / "changes.gz"
    path.write_bytes(gzip.compress(b"[]\n"))
    monkeypatch.setattr(pub, "PROJECTED", path)
    inputs = {}
    assert list(pub.include([], "2026-12-17", inputs, {})) == [] and not inputs
    with pytest.raises(ValueError, match="projection differs"):
        pub.include([], "2026-12-18", inputs, {})


def test_many_to_one_notices_preserve_keys_and_do_not_multiply_findings(tmp_path):
    watch = dict(id="3", source="retractions", kind="retraction", notice=NOTICE, date="2026-07-01")
    known = [(["doi:" + ORIGINAL], watch)]
    targets = {(d, NOTICE): "2026-07-01" for d in [ORIGINAL, "10.1234/a", "10.1234/b"]}
    stats = Counter()
    rows = list(pub.enrich(known, targets, stats))
    assert stats == dict(added_links=2, already_listed=1, added_notices=1)
    (keys, event) = rows[1]
    assert rows[:1] == known and keys == ["doi:10.1234/a", "doi:10.1234/b"]
    assert radar_records.valid_event(keys[0], event)
    assert not radar_records.valid_event("PMID:3", event)
    assert not radar_records.valid_event("doi:" + NOTICE, event)
    for change in (dict(origin="unknown"), dict(id="3"), dict(kind="correction"), dict(notice=None)):
        assert not radar_records.valid_event(keys[0], dict(event, **change))

    folder, doc = tmp_path / "catalog", tmp_path / "article.md"
    inputs = dict(publisher_updates=dict(observed=pub.OBSERVED, url=pub.URL, sha256=pub.SHA))
    built = build_shards.build(rows, folder, pub.OBSERVED, inputs, {"retractions": {"scope": "test"}},
                               codec="gzip", page_size=1)
    doc.write_text("doi:10.1234/a doi:10.1234/b\ndoi:10.1234/b\ndoi:" + NOTICE + "\n")
    result = radar.scan([doc], root=folder, expect=built["manifest_sha256"])
    assert result["unique_records"] == {"retraction": 1}
    assert result["counts"] == {"retraction": 2}
    assert sorted(r["line"] for r in result["findings"]) == [1, 2]
    assert all(f["review_url"] == "https://doi.org/" + NOTICE for f in result["findings"])
    assert built["coverage"]["retractions"]["records"] == 2


def test_no_publisher_hit_without_attested_source_or_with_future_update(tmp_path):
    rows = list(pub.enrich([], {(ORIGINAL, NOTICE): "2026-12-17"}, Counter()))
    for n, observed in enumerate([None, "2026-12-16", "2026-12-19"]):
        inputs = dict(test="fixture")
        if observed:
            inputs["publisher_updates"] = dict(observed=observed, url=pub.URL, sha256=pub.SHA)
        with pytest.raises(ValueError, match="invalid delta"):
            build_shards.build(rows, tmp_path / str(n), pub.OBSERVED, inputs, {"retractions": {"scope": "test"}},
                               codec="gzip")
        assert not (tmp_path / str(n)).exists()


def test_shared_doi_warning_survives_pmid_deduplication(tmp_path):
    row = dict(source="retractions", id="12", kind="retraction", notice=ORIGINAL, date="2026-04-02")
    doc, cat = tmp_path / "note.md", tmp_path / "radar"
    built = build_shards.build([(["doi:" + ORIGINAL, "PMID:3"], row)], cat, "2026-05-01",
                               dict(test="fixture"), {"retractions": {"scope": "test"}}, codec="gzip")
    doc.write_text("PMID:3 doi:" + ORIGINAL + "\n")
    hit, = radar.scan([doc], root=cat, expect=built["manifest_sha256"])["findings"]
    assert hit["notice_identity"] == "shared_doi" and "share a DOI" in hit["action"]
    assert hit["kind"] == "retraction"


def test_pmc_alignment_excludes_global_ambiguity_and_conflicting_watch_pairs():
    rows = [(ORIGINAL, "3"), (ORIGINAL, "3"), ("10.1234/control", "4"),
            ("10.1234/a", "8"), ("10.1234/b", "8"), ("10.1234/c", "9"), ("10.1234/c", "2")]
    selected = pmc.unique(lambda: iter(rows), {ORIGINAL, "10.1234/a", "10.1234/c"})
    assert selected == {ORIGINAL: "3"}
    pairs = {(ORIGINAL, NOTICE): "2026-07-01"}
    event = dict(source="retractions", id="16", kind="retraction", notice=NOTICE, date="2026-07-01")
    for aliases in (["doi:10.1234/other", "PMID:3"], ["doi:" + ORIGINAL, "PMID:4"], ["PMID:3"]):
        watch = dict(event, notice="10.1234/other-notice") if len(aliases) > 1 else event
        report = Counter()
        result = list(pub.enrich([(aliases, watch)], pairs, report, selected))
        assert report["pmid_withheld"] == 1
        assert result[-1][0] == ["doi:" + ORIGINAL]
    with pytest.raises(ValueError, match="ambiguous"):
        list(pub.enrich([], pairs, Counter(), {ORIGINAL: "3", "10.1234/b": "3"}))


def test_publisher_pmid_must_be_explicitly_attested_and_traceable_to_one_doi(tmp_path):
    pair = {(ORIGINAL, NOTICE): "2026-07-01"}
    rows = list(pub.enrich([], pair, Counter(), {ORIGINAL: "3"}))
    aliases, via = rows[1]
    assert aliases == ["PMID:3"] and radar_records.valid_event(aliases[0], via)
    for bad in (dict(original_pmid="4"), dict(via="guess"), dict(original_doi=NOTICE)):
        assert not radar_records.valid_event(aliases[0], dict(via, **bad))
    inputs = dict(publisher_updates=dict(observed=pub.OBSERVED, url=pub.URL, sha256=pub.SHA))
    coverage = {"retractions": {"scope": "test"}}
    with pytest.raises(ValueError, match="invalid delta"):
        build_shards.build(rows, tmp_path / "bad", pub.OBSERVED, inputs, coverage, codec="gzip")
    inputs["publisher_updates"]["identifiers"] = dict(url=pmc.URL, archive_sha256=pmc.ARCHIVE, sha256=pmc.SHA)
    folder, text = tmp_path / "good", tmp_path / "paper.md"
    built = build_shards.build(rows, folder, pub.OBSERVED, inputs, coverage, codec="gzip")
    text.write_text("PMID:3 doi:" + ORIGINAL + "\nPMID:3\n")
    report = radar.scan([text], root=folder, expect=built["manifest_sha256"])
    assert report["release"]["coverage"]["retractions"]["records"] == 1
    assert report["counts"] == {"retraction": 2}
    assert report["unique_records"] == {"retraction": 1}
    hit = next(x for x in report["findings"] if x["line"] == 2)
    assert hit["via"] == "pmc-identifiers" and hit["original_doi"] == ORIGINAL
    assert hit["review_url"] == "https://doi.org/" + NOTICE


def test_publisher_merge_keeps_reinstatement_visible(tmp_path):
    previous = dict(id="3", source="retractions", kind="reinstatement",
                    notice="10.1234/reinstated", date="2026-08-01")
    rows = pub.enrich([(["doi:" + ORIGINAL], previous)], {(ORIGINAL, NOTICE): "2026-07-01"}, Counter())
    folder, doc = tmp_path / "catalog", tmp_path / "article.qmd"
    inputs = dict(publisher_updates=dict(observed=pub.OBSERVED, url=pub.URL, sha256=pub.SHA))
    built = build_shards.build(rows, folder, pub.OBSERVED, inputs, {"retractions": {"scope": "test"}},
                               codec="gzip")
    doc.write_text("doi:" + ORIGINAL + "\n")
    result = radar.scan([doc], root=folder, expect=built["manifest_sha256"])
    assert result["counts"] == {"notice_history": 2}


@pytest.mark.parametrize("title, expected", [
    ("<b>NOTICE OF RETRACTION</b> for article", "notice"),
    ("Retraction Note: sample", "notice"),
    ("ＷＩＴＨＤＲＡＷＮ: example", "marked"),
    ("Read this retraction", "embedded"),
    ("Error in an article", "other"),
    ("Correction to article", "correction"),
    ("", "missing"),
])
def test_headings_are_vetoes_only(title, expected):
    assert guard.heading({"title": [title]}) == expected
    assert not list(pub.enrich([], {}, Counter(), directions={(ORIGINAL, NOTICE): ("other", expected)}))


def test_direction_check_requires_the_exact_population_and_digest(tmp_path, monkeypatch):
    from hashlib import sha256

    pairs = {(ORIGINAL, NOTICE): "2026-07-01"}
    raw = guard.encode(pairs, {NOTICE: "notice"}, {})
    path = tmp_path / "directions.gz"
    path.write_bytes(gzip.compress(raw))
    monkeypatch.setattr(guard, "PROJECTED", path)
    with pytest.raises(ValueError, match="projection differs"):
        guard.verified(pairs)
    monkeypatch.setattr(guard, "SHA", sha256(raw).hexdigest())
    assert guard.verified(pairs) == {(ORIGINAL, NOTICE): ("unavailable", "notice")}
    with pytest.raises(ValueError, match="population"):
        guard.verified({(NOTICE, ORIGINAL): "2026-07-01"})
    with pytest.raises(ValueError, match="inconsistent"):
        guard.encode(pairs, {ORIGINAL: "notice", NOTICE: "other"}, {ORIGINAL: "other"})


def test_disputed_direction_at_both_ends_without_swapping_or_promoting(tmp_path, capsys):
    pairs = {(ORIGINAL, NOTICE): "2026-07-01"}
    stats = Counter()
    rows = list(pub.enrich([], pairs, stats, {ORIGINAL: "123"}, {(ORIGINAL, NOTICE): ("notice", "other")}))
    assert stats["review_pairs"] == stats["notice_as_target"] == stats["review_pmids"] == 1
    assert stats["added_links"] == stats["added_notices"] == stats["pmid_links"] == 0
    (keys, item), (pmids, via) = rows
    assert keys == ["doi:" + ORIGINAL, "doi:" + NOTICE] and pmids == ["PMID:123"]
    assert all(radar_records.valid_event(k, item) for k in keys)
    assert radar_records.valid_event(pmids[0], via)
    for change in (dict(kind="retraction"), dict(notice=NOTICE), dict(reason="sure"), dict(id="123"),
                   dict(target_doi=NOTICE), dict(record_doi=ORIGINAL), dict(origin="other")):
        assert not radar_records.valid_event(keys[0], dict(item, **change))
    assert not radar_records.valid_event("PMID:124", via)
    assert not radar_records.valid_event("doi:10.1234/third", item)
    inputs = dict(publisher_updates=dict(observed=pub.OBSERVED, url=pub.URL, sha256=pub.SHA, identifiers=dict(
        url=pmc.URL, archive_sha256=pmc.ARCHIVE, sha256=pmc.SHA)))
    coverage = {"retractions": {"scope": "test"}}
    with pytest.raises(ValueError, match="invalid delta"):
        build_shards.build(rows, tmp_path / "no-check", pub.OBSERVED, inputs, coverage, codec="gzip")
    inputs["publisher_updates"]["directions"] = dict(url=pub.URL, rule=guard.RULE, sha256="9"*64)
    folder = tmp_path / "approved"
    built = build_shards.build(rows, folder, pub.OBSERVED, inputs, coverage, codec="gzip", page_size=1)
    doc = tmp_path / "paper.md"
    doc.write_text(f"doi:{ORIGINAL}\ndoi:{NOTICE}\nPMID:123\nPMID:123 doi:{NOTICE} doi:{ORIGINAL}\n")
    result = radar.scan([doc], root=folder, expect=built["manifest_sha256"])
    assert result["counts"] == {"notice_direction": 4}
    assert result["unique_records"] == {"notice_direction": 1}
    for entry in result["findings"]:
        assert entry["notice"] is None and "notice_identity" not in entry
        assert entry["review_url"] == "https://doi.org/" + NOTICE
        assert entry["related_url"] == "https://doi.org/" + ORIGINAL
    radar.display(result)
    text = capsys.readouterr().out
    assert "direction is unclear" in text and "PMC match" in text


def test_opposing_links_and_chains_remain_reviews_alongside_watch_history():
    source = dict(source="retractions", date="2026-07-01", kind="retraction", notice=ORIGINAL, id="1")
    update = dict(source, kind="reinstatement", id="2")
    archive = [(["doi:" + NOTICE], e) for e in (source, update)]
    dates = {(ORIGINAL, NOTICE): "2026-07-01", (NOTICE, "10.1234/third"): "2026-08-01"}
    counts = Counter()
    rows = list(pub.enrich(archive, dates, counts, directions=dict.fromkeys(dates, ("other", "notice"))))
    assert counts["review_pairs"] == 2 and counts["opposing_links"] == counts["notice_as_target"] == 1
    assert counts["added_links"] == 0
    events = [e for keys, e in rows if "doi:" + NOTICE in keys]
    assert Counter(e["kind"] for e in radar._event("doi:" + NOTICE, events, set())) == {
        "notice_history": 2, "notice_direction": 2
    }
