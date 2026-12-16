"""Rolling delivery through the public CLI, with the same offline cosign stub as single ZIPs."""

from datetime import date, timedelta
import hashlib
import io
import json
import shutil
import zipfile

import pytest

from biomount import brief_cli, feed_sync, fetch, observatory, watch
from biomount.config import CONFIG
from biomount.projects import json_bytes
from test_observatory_sync import pack, seal, store, url


def series(folder, count=3, *, broken=None):
    rows = []
    for i in range(count):
        when = (date(2024, 12, 31) + timedelta(weeks=i)).isoformat()
        _, ident = pack(folder / f"observatory-{when}", when, first="b" if i == broken else "a", last="a")
        rows.append({"observed": when, "release_id": ident})
    return rows


def index(folder, rows):
    path = folder / "rolling.json"
    path.write_bytes(feed_sync.rolling_bytes(rows))
    return path, hashlib.sha256(path.read_bytes()).hexdigest()


def install(folder, rows, store, since="2025-01", **overrides):
    path, pin = index(folder, rows)
    dest, root = store
    options = {"expect": rows[-1]["release_id"], "since": since, "history_sha256": pin, "max_age_days": 4000}
    return feed_sync.sync_release(path, dest, trusted_root=root, **{**options, **overrides})


def test_twelve_observation_months_in_one_offline_sync(tmp_path, store, monkeypatch, capsys):
    dest, root = store
    rows = series(tmp_path, 53)
    path, pin = index(tmp_path, rows)
    monkeypatch.setattr(fetch, "open_stream", lambda _: pytest.fail("attempted network"))
    args = ["--mode", "offline", "data", "feed", "sync", str(path), "--since", "2025-01",
            "--history-sha256", pin, "--expect", rows[-1]["release_id"], "--trusted-root", str(root),
            "--out", str(dest), "--max-age-days", "4000"]
    assert brief_cli.main(args) == 0
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["earliest_observation"] == "2024-12-31" and receipt["observed"] == "2025-12-30"
    assert receipt["installed_releases"] == 53 and receipt["history_sha256"] == pin
    assert receipt["release_ids"] == [row["release_id"] for row in rows] == [p.name for p in feed_sync.history(dest)]
    for since in ("2024-12", "2026-01"):
        with pytest.raises(ValueError, match="12 observation months"):
            install(tmp_path, rows, store, since)
    with pytest.raises(ValueError, match="stale or future"):
        install(tmp_path, rows, store, max_age_days=0)


def test_backfill_reuses_latest_and_rechecks_history_before_private_input(tmp_path, store, capsys):
    dest, root = store
    rows = series(tmp_path, 6)
    narrow = install(tmp_path, rows, store, "2025-02")
    assert narrow["installed_releases"] == 2
    for row in rows[-2:]:
        (tmp_path / f"observatory-{row['observed']}.zip").unlink()
    receipt = install(tmp_path, rows, store)
    assert receipt["installed_releases"] == 6
    assert install(tmp_path, rows, store, "2025-02")["installed_releases"] == 6
    paper = tmp_path / "private.md"
    paper.write_text("PMID:12345")
    args = ["--mode", "offline", "watch", str(paper), "--observatory", str(dest),
            "--trusted-root", str(root), "--since", "2025-01"]
    assert brief_cli.main(args) == 0
    audit = json.loads(capsys.readouterr().out)
    assert audit["observatory"]["release_ids"] == receipt["release_ids"]
    assert watch(manuscript=paper, observatory=dest, trusted_root=root, since="2025-01") == audit
    paper.unlink()
    old, *_, new = feed_sync.history(dest)
    (old / feed_sync.SIGNATURE).write_bytes((new / feed_sync.SIGNATURE).read_bytes())
    with pytest.raises(ValueError, match="untrusted Sigstore"):
        watch(manuscript=paper, observatory=dest, trusted_root=root, since="2025-01")
    with pytest.raises(ValueError, match="untrusted Sigstore"):
        install(tmp_path, rows, store)


def test_archived_app_change_survives_a_quiet_week_and_notice_is_not_duplicated(tmp_path, store, monkeypatch):
    pytest.importorskip("pyarrow")
    from examples.observatory.demo import inputs

    # Archived APP, plus the demo's synthetic MANE and retraction rows.
    inputs(tmp_path)
    a, b, c = [tmp_path / name for name in ("baseline", "current", "next")]
    shutil.copyfile(a / "retractions.csv", b / "retractions.csv")
    shutil.copytree(b, c)
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(observatory.INPUTS, 1))
    rows = []
    for before, after, day in ((a, b, "2025-01-01"), (b, c, "2025-01-08")):
        folder = tmp_path / f"observatory-{day}"
        ident = observatory.build(before, after, day, folder, "full")["release_id"]
        seal(folder)
        rows.append({"observed": day, "release_id": ident})
    install(tmp_path, rows, store)
    dest, root = store
    paper = tmp_path / "study.md"
    paper.write_text("VCV000018088\n10.0000/demo0")
    result = watch(manuscript=paper, observatory=dest, trusted_root=root, since="2025-01")
    assert {row["observed"] for row in result["findings"]} == {"2025-01-01", "2025-01-08"}
    assert result["literature_notices"] == {"Correction": 1}
    shard = next((feed_sync.history(dest)[0] / "objects").iterdir())
    shard.write_bytes(shard.read_bytes()[:-1])
    with pytest.raises(ValueError, match="corrupt Parquet"):
        install(tmp_path, rows, store)


def test_rolling_backfill_recovers_a_reversal_between_installed_endpoints(tmp_path, store, monkeypatch):
    pytest.importorskip("pyarrow")
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    a, b, quiet = [tmp_path / name for name in ("baseline", "current", "quiet")]
    shutil.copyfile(a / "retractions.csv", b / "retractions.csv")
    shutil.copytree(a, quiet)
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(observatory.INPUTS, 1))
    dest, root = store
    rows = []
    for day, before, after in ((1, a, quiet), (3, quiet, b), (5, b, quiet), (7, quiet, a)):
        when = f"2025-01-{day:02d}"
        folder = tmp_path / f"observatory-{when}"
        ident = observatory.build(before, after, when, folder, "full")["release_id"]
        archive = seal(folder)
        rows.append({"observed": when, "release_id": ident})
        if day in (1, 7):
            feed_sync.sync_release(archive, dest, ident, root, max_age_days=4000)
    paper = tmp_path / "study.md"
    paper.write_text("VCV000018088")
    opts = dict(manuscript=paper, trusted_root=root, since="2025-01")
    assert not watch(observatory=dest, **opts)["findings"]
    receipt = install(tmp_path, rows, store)
    assert [p.name for p in feed_sync.history(dest)] == [r["release_id"] for r in rows] == receipt["release_ids"]
    audit = watch(observatory=dest, **opts)
    assert [row["observed"] for row in audit["findings"]] == ["2025-01-03", "2025-01-05"]
    fresh = tmp_path / "fresh"
    install(tmp_path, rows, (fresh, root))
    assert watch(observatory=fresh, **opts) == audit
    head = (dest / "head.json").read_bytes()
    swapped = [dict(rows[1], release_id=rows[2]["release_id"]), dict(rows[2], release_id=rows[1]["release_id"])]
    for middle in ([rows[2]], [dict(rows[1], release_id="0" * 64), rows[2]], swapped):
        with pytest.raises(ValueError, match="conflicting"):
            install(tmp_path, [rows[0], *middle, rows[3]], store)
        assert (dest / "head.json").read_bytes() == head


def test_bad_index_and_broken_middle_never_activate_a_prefix(tmp_path, store):
    dest, root = store
    rows = series(tmp_path, 4, broken=2)
    for opts, error in (({"history_sha256": None}, "supply both"), ({"history_sha256": "0" * 64}, "SHA-256"),
                        ({"expect": "0" * 64}, "rolling head")):
        with pytest.raises(ValueError, match=error):
            install(tmp_path, rows, store, **opts)
    with pytest.raises(ValueError, match="insufficient"):
        install(tmp_path, rows[1:], store)
    path = tmp_path / "rolling.json"
    for bad in ([], rows[::-1], rows * 22, rows[::2], rows + rows[:1], [dict(rows[0], url="https://other.test")]):
        path.write_bytes(json_bytes({"releases": bad}))
        with pytest.raises(ValueError, match="rolling index"):
            feed_sync.sync_release(path, dest, rows[-1]["release_id"], root, since="2025-01",
                                   history_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    with pytest.raises(ValueError, match="does not continue"):
        install(tmp_path, rows, store)
    assert not (dest / "head.json").exists()
    assert not list((dest / "releases").iterdir())


@pytest.mark.parametrize("first", (0, 1))
def test_short_query_reauthenticates_the_anchor_of_a_hole_before_january(tmp_path, store, first):
    dest, root = store
    rows = []
    for i, when in enumerate(("2024-12-26", "2024-12-28", "2024-12-30", "2025-01-01")):
        archive, ident = pack(tmp_path / f"observatory-{when}", when, last="a")
        rows.append({"observed": when, "release_id": ident})
        if i != 1:
            feed_sync.sync_release(archive, dest, ident, root, max_age_days=4000)
    anchor, _, latest = feed_sync.history(dest)
    signature = anchor / feed_sync.SIGNATURE
    saved = signature.read_bytes()
    signature.write_bytes((latest / feed_sync.SIGNATURE).read_bytes())
    with pytest.raises(ValueError, match="untrusted Sigstore"):
        install(tmp_path, rows[first:], store)
    assert len(feed_sync.history(dest)) == 3
    signature.write_bytes(saved)
    info = install(tmp_path, rows[first:], store)
    assert info["release_ids"] == [rows[-1]["release_id"]]
    assert [p.name for p in feed_sync.history(dest)] == [r["release_id"] for r in rows]


def test_missing_middle_signature_or_mismatched_date_keeps_the_previous_head(tmp_path, store):
    dest, root = store
    rows = series(tmp_path)
    seed, prior = pack(tmp_path / "seed", "2024-12-24", last="a")
    feed_sync.sync_release(seed, dest, prior, root, max_age_days=4000)
    day = rows[0]["observed"]
    shutil.copyfile(tmp_path / f"observatory-{day}.zip", tmp_path / "observatory-2025-01-01.zip")
    with pytest.raises(ValueError, match="date differs"):
        install(tmp_path, [dict(rows[0], observed="2025-01-01"), *rows[1:]], (tmp_path / "fresh", root))
    archive = tmp_path / "observatory-2025-01-07.zip"
    signed = archive.read_bytes()
    with zipfile.ZipFile(archive, "w") as partial:
        partial.write(archive.with_suffix("") / "manifest.json", "manifest.json")
    with pytest.raises(ValueError, match="missing manifest or signature"):
        install(tmp_path, rows, store)
    assert [p.name for p in feed_sync.history(dest)] == [prior]
    archive.write_bytes(signed)
    assert install(tmp_path, rows, store)["installed_releases"] == 4


def test_single_zip_upgrade_interruption_retry_and_rollback(tmp_path, store, monkeypatch):
    rows = series(tmp_path)
    dest, root = store
    feed_sync.sync_release(tmp_path / "observatory-2024-12-31.zip", dest, rows[0]["release_id"], root,
                           max_age_days=4000)
    old = (dest / "head.json").read_bytes()
    with pytest.raises(ValueError, match="missing weekly"):
        feed_sync.sync_release(tmp_path / "observatory-2025-01-14.zip", dest, rows[2]["release_id"], root,
                               max_age_days=4000)
    # Standalone two-date provenance verification need not claim weekly coverage.
    observatory.verify(tmp_path / "observatory-2025-01-14", previous=feed_sync.installed(dest), trusted_root=root)
    with monkeypatch.context() as m:
        m.setattr(feed_sync, "_atomic", lambda *_: (_ for _ in ()).throw(OSError("disk full")))
        with pytest.raises(OSError, match="disk full"):
            install(tmp_path, rows, store)
    assert (dest / "head.json").read_bytes() == old
    assert install(tmp_path, rows, store)["installed_releases"] == 3
    with pytest.raises(ValueError, match="roll back"):
        install(tmp_path, rows[:2], store)
    with pytest.raises(ValueError, match="conflicting"):
        install(tmp_path, [dict(rows[0], release_id="0" * 64), *rows[1:]], store)
    assert feed_sync.installed(dest).name == rows[-1]["release_id"]


def test_open_fetches_only_dated_public_assets_and_only_missing_weeks(tmp_path, store, monkeypatch):
    rows = series(tmp_path)
    path, pin = index(tmp_path, rows)
    remote = url(rows[-1]["observed"]).replace("observatory.zip", "rolling.json")
    files = {url(r["observed"]): tmp_path / f"observatory-{r['observed']}.zip" for r in rows}
    calls = []

    def wire(req, outgoing):
        calls.append(outgoing.full_url)
        payload = {remote: path, **files}[outgoing.full_url].read_bytes()
        body = io.BytesIO(payload)
        body.headers, body.status = {"Content-Length": str(len(payload))}, 200
        return body

    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(CONFIG, "private", False)
    monkeypatch.setattr(fetch, "_open_request", wire)
    dest, root = store
    opts = dict(expect=rows[-1]["release_id"], trusted_root=root, since="2025-01", history_sha256=pin, max_age_days=4000)
    with pytest.raises(ValueError, match="explicit"):
        feed_sync.sync_release(remote, dest, **opts)
    assert not calls
    for _ in range(2):
        feed_sync.sync_release(remote, dest, **opts, open_requested=True)
    assert calls == [remote, *files, remote]
