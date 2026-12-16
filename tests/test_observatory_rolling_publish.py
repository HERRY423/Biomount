"""Exercise release receipts, signed history and interrupted uploads without remote access."""

from datetime import date, timedelta
import hashlib
import io
import json
from pathlib import Path
import shutil
import zipfile

import pytest

from biomount import feed_sync, observatory
from biomount.execution import digest
from biomount.projects import json_bytes
from scripts import publish_observatory as publish
from test_observatory_sync import seal, store

HEAD = "2024-12-15"
PIN = "b" * 64


def row(day, ident):
    return {"tag_name": "observatory-" + day, "draft": False, "prerelease": False,
            "body": f"Signed public observation {ident}\r\n\r\nAdditional notes",
            "assets": [{"name": "observatory.zip", "state": "uploaded", "size": 300}]}


@pytest.mark.parametrize("head, start", [(HEAD, "2024-01-01"), ("2025-02-04", "2024-03-01")])
def test_rolling_publisher_retains_the_start_witness_and_bounds_dense_history(head, start):
    def catalog(interval):
        days = [(date.fromisoformat(head) - timedelta(days=i * interval)).isoformat() for i in range(1, 80)]
        return {day: row(day, digest(day)) for day in days}

    chain = publish.rolling_history(head, PIN, catalog(7))
    assert chain[0]["observed"] <= start < chain[1]["observed"]
    assert chain[-1] == {"observed": head, "release_id": PIN}
    assert feed_sync.rolling_bytes(chain) == json_bytes({"releases": chain})
    assert len(publish.rolling_history(head, PIN, catalog(1))) == feed_sync.MAX_ROLLING


def test_bootstrap_and_restart_after_outage_never_bridge_an_unobserved_week():
    only_head = [{"observed": HEAD, "release_id": PIN}]
    assert publish.rolling_history(HEAD, PIN, {}) == only_head
    prior = "2024-12-07"
    assert publish.rolling_history(HEAD, PIN, {prior: row(prior, "a" * 64)}) == only_head
    with pytest.raises(ValueError, match="complete the previous"):
        publish.rolling_history(HEAD, PIN, {prior: {**row(prior, "a" * 64), "draft": True}})
    prior = "2024-12-08"
    for update in ({"draft": True}, {"prerelease": True}, {"assets": []}, {"body": "unbound"}):
        with pytest.raises(ValueError):
            publish.rolling_history(HEAD, PIN, {prior: {**row(prior, "a" * 64), **update}})
    for conflict in (HEAD, "2024-12-16"):
        with pytest.raises(ValueError):
            publish.rolling_history(HEAD, PIN, {conflict: row(conflict, "a" * 64)})


def manifest(when, first="a", last="b"):
    doc = {"format": publish.FORMAT, "scope": "full", "observed": when, "sources": {
        source: {"baseline": {"sha256": first * 64}, "current": {"sha256": last * 64}}
        for source in publish.INPUTS}}
    doc["sources"]["clinvar"]["allele_projection"] = True
    doc["sources"]["retractions"]["current_events"] = True
    doc["release_id"] = digest(doc)
    return doc


def test_all_prior_signatures_dates_ids_and_source_links_are_checked(tmp_path, monkeypatch):
    chain = [manifest("2024-12-01"), manifest("2024-12-08", "b", "c"), manifest(HEAD, "c", "d")]
    rows = [{"observed": m["observed"], "release_id": m["release_id"]} for m in chain]
    blobs = {}
    for doc in chain[:-1]:
        path = f'FETCH_HEAD:releases/{doc["release_id"]}/'
        blobs[path + "manifest.json"] = json_bytes(doc)
        blobs[path + publish.SIGNATURE] = json_bytes({
            "messageSignature": {"signature": "fixture"},
            "verificationMaterial": {"tlogEntries": [{"inclusionProof": {"checkpoint": {"envelope": "test"}}}]}})
    verified = []

    def git(*args):
        assert args[:2] == ("cat-file", "-s")
        return len(blobs[args[-1]])

    def command(*args, cwd, **kwargs):
        if args[0] == "git":
            assert args[-3:-1] == ("cat-file", "blob") and cwd == tmp_path
            kwargs["stdout"].write(blobs[args[-1]])
        else:
            assert args[:2] == ("cosign", "verify-blob")
            assert args[args.index("--certificate-identity") + 1] == publish.OBSERVATORY_IDENTITY
            verified.append(json.loads((cwd / "manifest.json").read_bytes())["release_id"])

    monkeypatch.setattr(publish, "command", command)
    publish.check_history(git, tmp_path, rows, chain[-1])
    assert verified == [m["release_id"] for m in reversed(chain[:-1])]
    for name in publish.INPUTS:
        broken = manifest(HEAD, "c", "d")
        broken["sources"][name]["baseline"]["sha256"] = "e" * 64
        with pytest.raises(ValueError, match=name):
            publish.check_history(git, tmp_path, rows, broken)
    with pytest.raises(ValueError, match="identity"):
        publish.check_history(git, tmp_path, [{**rows[0], "observed": "2024-12-02"}, *rows[1:]], chain[-1])
    blobs[path + "manifest.json"] = json_bytes({**chain[-2], "scope": "sample"})
    with pytest.raises(ValueError, match="identity"):
        publish.check_history(git, tmp_path, rows, chain[-1])
    blobs[path + publish.SIGNATURE] = json_bytes({"verificationMaterial": {"tlogEntries": []}})
    with pytest.raises(ValueError, match="proof"):
        publish.check_history(git, tmp_path, rows, chain[-1])


def test_candidate_must_fit_signed_zip_and_have_current_events(tmp_path, monkeypatch):
    folder = tmp_path / "payload"
    (folder / "objects").mkdir(parents=True)
    doc = manifest(HEAD)
    (folder / "manifest.json").write_bytes(json_bytes(doc))
    monkeypatch.setattr(publish, "MAX_PACK", publish.LIMIT + 1)
    with pytest.raises(ValueError, match="size budget"):
        publish.prepare_index(folder, doc["release_id"], HEAD, {})
    del doc["sources"]["retractions"]["current_events"]
    (folder / "manifest.json").write_bytes(json_bytes(doc))
    with pytest.raises(ValueError, match="current retraction"):
        publish.prepare_index(folder, doc["release_id"], HEAD, {})
    assert not (tmp_path / publish.INDEX).exists()


def test_publisher_index_drives_real_offline_sync_with_projected_shards(tmp_path, store, monkeypatch):
    pytest.importorskip("pyarrow")
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    baseline, current = tmp_path / "baseline", tmp_path / "current"
    # Keep both retraction records to meet the shared-key check on this tiny fixture.
    shutil.copyfile(baseline / "retractions.csv", current / "retractions.csv")
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(observatory.INPUTS, 1))
    catalog = {}
    for source, after, day in ((baseline, current, "2024-12-31"), (current, baseline, "2025-01-07")):
        target = tmp_path / ("observatory-" + day)
        ident = observatory.build(source, after, day, target, "full")["release_id"]
        history = publish.prepare_index(target, ident, day, catalog)
        seal(target)
        catalog[day] = row(day, ident)
    path = tmp_path / publish.INDEX
    pin = hashlib.sha256(path.read_bytes()).hexdigest()
    dest, trust = store
    receipt = feed_sync.sync_release(path, dest, ident, trust, since="2025-01",
                                     history_sha256=pin, max_age_days=4000)
    assert receipt["earliest_observation"] == "2024-12-31"
    assert receipt["installed_releases"] == 2
    assert receipt["release_ids"] == [item["release_id"] for item in history]


def test_weekly_archive_requires_a_matching_actions_receipt_before_extracting(tmp_path, monkeypatch):
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w") as z:
        z.writestr("manifest.json", json_bytes(manifest(HEAD)))
    meta = {"workflow_run": {"id": 42}, "size_in_bytes": len(data.getvalue())}

    def command(*args, **kwargs):
        if args[0] != "gh":
            assert "--require-full" in args
        elif args[-1].endswith("/zip"):
            kwargs["stdout"].write(data.getvalue())
        elif args[-1].endswith("/artifacts/1"):
            return json.dumps(meta)
        else:
            return '{"visibility":"public"}'

    monkeypatch.setattr(publish, "command", command)
    monkeypatch.setattr(publish, "candidate_origin", lambda *_: None)
    monkeypatch.setenv("GITHUB_EVENT_NAME", "workflow_dispatch")
    monkeypatch.setenv("GITHUB_WORKFLOW_REF", publish.OBSERVATORY_IDENTITY.split("github.com/")[1])
    monkeypatch.setenv("ARTIFACT_ID", "1")
    monkeypatch.setenv("RELEASE_ID", PIN)
    with pytest.raises(ValueError, match="Actions receipt"):
        publish.main()
    folder = tmp_path / "candidate"
    meta["digest"] = "sha256:" + PIN
    with pytest.raises(ValueError, match="Actions receipt"):
        publish.download("1", PIN, folder, require_digest=True)
    assert not folder.exists()
    meta["digest"] = "sha256:" + hashlib.sha256(data.getvalue()).hexdigest()
    assert publish.download("1", PIN, folder, require_digest=True) == HEAD


def test_draft_readback_before_publication_and_idempotent_retries(tmp_path, monkeypatch):
    assets = {}
    row_state = {}
    mutations = []
    doc = manifest(HEAD)
    ident = doc["release_id"]
    summary = tmp_path / "summary"
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(summary))
    monkeypatch.setenv("GITHUB_SHA", "e" * 40)

    def command(*args):
        if args[:2] == ("gh", "api"):
            assert "--paginate" in args
            if not row_state:
                return ""
            return json.dumps({**row_state, "assets": [
                dict(name=name, state="uploaded", size=len(b)) for name, b in assets.items()]})
        assert args[:2] == ("gh", "release") and "--clobber" not in args
        if args[2] == "download":
            args[-1].write_bytes(assets[args[args.index("--pattern") + 1]])
        elif args[2] == "create":
            assert "--draft" in args
            row_state.update(tag_name=args[3], body=args[args.index("--notes") + 1], draft=True, prerelease=False)
            mutations.append("create")
        elif args[2] == "upload":
            asset = Path(args[-1])
            assert asset.name not in assets
            if asset.name == publish.INDEX and len(mutations) == 2:
                mutations.append("interrupted")
                raise OSError("interrupted")
            assets[asset.name] = asset.read_bytes()
            mutations.append(asset.name)
        else:
            assert args[2] == "edit" and "--draft=false" in args and "--latest=false" in args
            assert set(assets) == {publish.ASSET, publish.INDEX}
            row_state["draft"] = False
            mutations.append("publish")

    def attempt(name):
        target = tmp_path / name / "candidate"
        (target / "objects").mkdir(parents=True)
        (target / "manifest.json").write_bytes(json_bytes(doc))
        (target / publish.SIGNATURE).write_bytes(b"proof")
        catalog = publish.release_catalog()
        history = publish.prepare_index(target, ident, HEAD, catalog)
        publish.publish_release(target, ident, HEAD, history, catalog.get(HEAD))

    monkeypatch.setattr(publish, "command", command)
    with pytest.raises(OSError, match="interrupted"):
        attempt("interrupted")
    assert row_state["draft"] and not summary.exists()
    attempt("resumed")
    assert not row_state["draft"]
    assert assets[publish.INDEX] == feed_sync.rolling_bytes([{"observed": HEAD, "release_id": ident}])
    pin = hashlib.sha256(assets[publish.INDEX]).hexdigest()
    assert f"--expect {ident} --history-sha256 {pin}" in summary.read_text()
    assert "Use observatory.zip for the current observation" in summary.read_text()
    assert "windows for the current observation are absent" in summary.read_text()
    attempt("repeated")
    assets[publish.INDEX] = b"x" * len(assets[publish.INDEX])
    with pytest.raises(ValueError, match="conflicting"):
        attempt("changed")
    assert mutations == ["create", publish.ASSET, "interrupted", publish.INDEX, "publish"]
