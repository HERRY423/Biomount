"""A local finding selects a public question but contributes no private fields."""

import json
import os

import pytest

from biomount import advisory, advisory_store as store, fetch, local, policy
from biomount.__main__ import main
from biomount.advisory_audit import Index
from biomount.config import CONFIG
from biomount.contribution import draft
from biomount.execution import digest
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.snapshots import Snapshot, freeze

RECORD = "gene/HBB/record.json"
SECRET = "private-interest"
KEY = "VCV000000002"


def install_feed(tmp_path, date):
    row = {
        "keys": [KEY], "scope": {"assembly": "GRCh38"}, "field": "clinvar.review_status",
        "versions": {
            "from": {"release": KEY + ".1", "sha256": "1" * 64},
            "to": {"release": KEY + ".3", "sha256": "3" * 64},
        },
        "rule": "clinvar.review.stars", "status": "CHANGED", "direction": "up", "before": 1, "after": 2,
    }
    feed = advisory._envelope("clinvar", date, "a" * 64, "b" * 64, "c" * 64, "d" * 64, [row])
    store.publish(tmp_path / date, feed)
    store.install(tmp_path / date, "clinvar", expected=feed["feed_id"])
    return feed


@pytest.fixture
def case(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(fetch, "_http", lambda *_: pytest.fail("unexpected HTTP"))
    with policy.mount("offline"):
        feed = install_feed(tmp_path, "2026-12-01")
        src = tmp_path / "slice.tsv"
        src.write_text(
            "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
            "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\tVCV\n"
            "102\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tUncertain significance\tcriteria provided, "
            "single submitter\t1\t2025-01-01\tVCV000000002.2\n"
        )
        local._install("clinvar-variants", SECRET, src,
                       "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
                       None, False, False)
        project = Project.parse({"format": "biomount.project.v1", "name": SECRET, "assembly": "GRCh38",
                                 "privacy": "private", "genes": ["HBB"], "sample_derived": ["genes"]})
        snap = Snapshot(freeze(tmp_path / "snap", project=project)["directory"])
        reads = ReadSet(snap, tmp_path / "reads.json")
        pointer = "/clinvar_variants/rows/0/stars"
        reads.deliver(RECORD, len, pointer=pointer)
        reads.cite(RECORD, pointer, SECRET)
        yield feed, snap, reads.path


def test_cli_private_citation_selects_only_public_evidence(case, tmp_path, capsys):
    feed, snap, reads = case
    args = ["audit", "advisories", "--stream", "clinvar", "--snapshot", str(snap.root), "--read-set", str(reads)]
    out = tmp_path / "result"
    with pytest.raises(SystemExit) as missing:
        main([*args, "--draft"])
    assert missing.value.code == 2
    ordinary = tmp_path / "ordinary"
    assert main([*args, "--out", str(ordinary)]) == 0
    assert not (ordinary / "draft.json").exists()
    capsys.readouterr()
    assert main([*args, "--draft", "--out", str(out), "--show-local-labels", "--fail-on", "matches"]) == 1
    assert KEY not in capsys.readouterr().out
    finding, = json.loads((out / "audit.json").read_bytes())["findings"]
    assert finding["reason"] == "in_range" and SECRET in finding["claims"]
    path = out / "draft.json"
    if os.name != "nt":
        assert path.stat().st_mode & 0o077 == 0
    raw = path.read_text(encoding="utf-8")
    for private in (SECRET, RECORD, snap.id, KEY + ".2", str(tmp_path)):
        assert private not in raw
    data = json.loads(raw)
    assert data == draft("clinvar", Index(feed).scan(snap, reads=reads))
    assert data["status"] == "needs_review" and data["privacy_warning"]
    entry, = data["entries"]
    notice, = store.read(data["feed_uri"])["advisories"]
    assert entry["advisory_id"] == notice["id"] and entry["notice_sha256"] == digest(notice)
    assert (entry["before"], entry["after"]) == (1, 2) and entry["keys"] == [KEY]
    assert entry["independent_public_sources"] == [] and entry["discrepancy"] is entry["proposed_correction"] is None


def test_unlinked_matches_identifier_only_and_uncertain_findings_are_excluded(case, tmp_path):
    feed, snap, reads = case
    index = Index(feed)
    unlinked = index.scan(snap)
    assert unlinked["summary"]["matches"] == 1
    notes = tmp_path / "notes.md"
    notes.write_text(KEY)
    uncertain = index.scan(snap, reads=reads)
    uncertain["findings"][0].update(state="review", reason="value_mismatch")
    uncertain.pop("audit_id")
    uncertain["audit_id"] = digest(uncertain)
    for report in (unlinked, index.mentions(notes), uncertain):
        data = draft("clinvar", report)
        assert data["entries"] == [] and data["status"] == "no_eligible_matches"
        assert KEY not in json.dumps(data)


def test_pinned_batch_deduplicates_and_rejects_tampering(case, tmp_path):
    feed, snap, reads = case
    report = Index(feed).scan(snap, reads=reads)
    expected = draft("clinvar", report)
    install_feed(tmp_path, "2026-12-08")
    batch = {"format": "biomount.advisory-batch.v1", "feed_id": feed["feed_id"], "failed": 1,
             "reports": [{"tracker": SECRET, **report}, report, {"error": "subscription verification failed"}]}
    batch["audit_id"] = digest(batch)
    assert draft("clinvar", batch) == expected
    report["findings"][0]["advisory_id"] = SECRET
    with pytest.raises(ValueError, match="digest mismatch"):
        draft("clinvar", report)
    report.pop("audit_id")
    report["audit_id"] = digest(report)
    with pytest.raises(ValueError, match="does not match"):
        draft("clinvar", report)
    (store._root() / (feed["feed_id"] + ".json")).write_bytes(json_bytes({}))
    with pytest.raises(ValueError, match="invalid public feed"):
        draft("clinvar", report)
