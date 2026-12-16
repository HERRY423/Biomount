"""Signed feed delivery, including the genuine publisher ZIP format and the offline trust boundary."""

from datetime import datetime, timedelta, timezone
import hashlib
import io
import json
from pathlib import Path
import shutil
import stat
import subprocess
import zipfile

import pytest

from biomount import brief_cli, feed_signature, feed_sync, fetch, ledger, observatory, policy
from biomount.config import CONFIG
from biomount.execution import digest
from biomount.projects import json_bytes
from scripts import publish_observatory


def day(days=0):
    return (datetime.now(timezone.utc).date() + timedelta(days=days)).isoformat()


def url(when):
    return "https://github.com/HERRY423/Biomount/releases/download/observatory-" + when + "/observatory.zip"


def pack(folder, when, *, first="a", last="b", scope="full"):
    """Full-size counts with no deltas. Test only the delivery contract."""
    manifest = {"format": observatory.FORMAT, "scope": scope, "observed": when, "sources": {}}
    for name, floor in observatory.FLOORS.items():
        info = {"bytes": 123, "rows": floor}
        manifest["sources"][name] = {
            "baseline": dict(info, sha256=first * 64), "current": dict(info, sha256=last * 64),
            "objects": [], "counts": dict(dict.fromkeys(observatory.KINDS, 0), unchanged=floor)}
    manifest["release_id"] = digest(manifest)
    folder.mkdir()
    (folder / "manifest.json").write_bytes(json_bytes(manifest))
    (folder / "objects").mkdir()
    return seal(folder), manifest["release_id"]


def seal(folder):
    signature = hashlib.sha256((folder / "manifest.json").read_bytes()).hexdigest()
    (folder / feed_sync.SIGNATURE).write_bytes(json_bytes({
        "messageSignature": {"signature": signature},
        "verificationMaterial": {"tlogEntries": [{"inclusionProof": {"checkpoint": {"envelope": "test"}}}]},
    }))
    archive = folder.with_suffix(".zip")
    publish_observatory.release_archive(folder, archive)
    return str(archive)


@pytest.fixture
def store(tmp_path, monkeypatch):
    root = tmp_path / "trusted.json"
    root.write_bytes(b"independent trust material")
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "transfers.jsonl"))

    # Stand in for the external binary only. The manifest, ZIP, proof shape,
    # official identity and before/after release continuity are checked for real.
    def verify(cmd, *, cwd, **kwargs):
        assert cmd[:3] == ["cosign", "verify-blob", "--offline"]
        assert cmd[cmd.index("--certificate-identity") + 1] == feed_signature.OBSERVATORY_IDENTITY
        assert cmd[cmd.index("--certificate-oidc-issuer") + 1] == feed_signature.ISSUER
        folder = Path(cwd)
        assert (folder / "root.json").read_bytes() == b"independent trust material"
        signed = json.loads((folder / "bundle.json").read_bytes())["messageSignature"]["signature"]
        valid = signed == hashlib.sha256((folder / "manifest.json").read_bytes()).hexdigest()
        return subprocess.CompletedProcess(cmd, 0 if valid else 1)

    monkeypatch.setattr(subprocess, "run", verify)
    return tmp_path / "store", root


def test_sync_offline_cli_and_immutable_history(tmp_path, store, capsys, monkeypatch):
    dest, root = store
    archive, ident = pack(tmp_path / "first", day(-7))
    monkeypatch.setattr(fetch, "open_stream", lambda _: pytest.fail("attempted network"))
    args = ["--mode", "offline", "data", "feed", "sync", archive,
            "--expect", ident, "--out", str(dest), "--trusted-root", str(root)]
    assert brief_cli.main(args) == 0
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["release_id"] == ident and receipt["installed_releases"] == 1
    assert receipt["sigstore"]["trusted_root_sha256"] == hashlib.sha256(root.read_bytes()).hexdigest()
    first = dest / "releases" / ident
    assert feed_sync.installed(dest) == first == Path(receipt["directory"])
    assert feed_sync.installed(first) == first
    assert feed_sync.sync_release(archive, dest, ident, root) == receipt
    latest, recent = pack(tmp_path / "next", day(), first="b", last="c")
    info = feed_sync.sync_release(latest, dest, recent, root)
    assert info["previous_release_id"] == ident and info["installed_releases"] == 2
    assert feed_sync.history(dest) == [first, dest / "releases" / recent]
    saved = (dest / "head.json").read_bytes()
    with pytest.raises(ValueError, match="roll back"):
        feed_sync.sync_release(archive, dest, ident, root)
    collision, other = pack(tmp_path / "collision", day(), first="c")
    with pytest.raises(ValueError, match="earlier"):
        feed_sync.sync_release(collision, dest, other, root)
    assert saved == (dest / "head.json").read_bytes()


def test_sync_fails_closed_before_advancing_head(tmp_path, store, monkeypatch):
    dest, root = store
    one, ident = pack(tmp_path / "one", day(-7))
    with pytest.raises(ValueError, match="unexpected release ID"):
        feed_sync.sync_release(one, dest, "0" * 64, root)
    for days in (-15, 1):
        archive, wrong = pack(tmp_path / f"date{days}", day(days))
        with pytest.raises(ValueError, match="stale or future"):
            feed_sync.sync_release(archive, dest, wrong, root)
    sample, key = pack(tmp_path / "sample", day(), scope="sample")
    with pytest.raises(ValueError, match="full-scope"):
        feed_sync.sync_release(sample, dest, key, root)
    assert not (dest / "head.json").exists()
    feed_sync.sync_release(one, dest, ident, root)
    gap, key = pack(tmp_path / "gap", day())
    with pytest.raises(ValueError, match="does not continue"):
        feed_sync.sync_release(gap, dest, key, root)
    next_file, key = pack(tmp_path / "next", day(), first="b", last="c")
    signature = tmp_path / "next" / feed_sync.SIGNATURE
    signature.write_bytes((tmp_path / "one" / feed_sync.SIGNATURE).read_bytes())
    damaged = tmp_path / "damaged.zip"
    publish_observatory.release_archive(signature.parent, damaged)
    with pytest.raises(ValueError, match="untrusted Sigstore"):
        feed_sync.sync_release(str(damaged), dest, key, root)
    assert list((dest / "releases").iterdir()) == [dest / "releases" / ident]
    with monkeypatch.context() as m:
        m.setattr(feed_sync, "_atomic", lambda *_: (_ for _ in ()).throw(OSError("disk full")))
        with pytest.raises(OSError, match="disk full"):
            feed_sync.sync_release(next_file, dest, key, root)
    assert feed_sync.installed(dest).name == ident
    feed_sync.sync_release(next_file, dest, key, root)
    assert feed_sync.installed(dest).name == key
    (dest / "head.json").unlink()
    with pytest.raises(ValueError, match="missing head"):
        feed_sync.sync_release(one, dest, ident, root)


def test_sync_checks_all_parquet_bytes(tmp_path, store, monkeypatch):
    pytest.importorskip("pyarrow")
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    old, new = tmp_path / "baseline", tmp_path / "current"
    shutil.copyfile(old / "retractions.csv", new / "retractions.csv")
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(observatory.INPUTS, 1))
    folder = tmp_path / "candidate"
    ident = observatory.build(old, new, day(), folder, "full")["release_id"]
    dest, root = store
    archive = seal(folder)
    shard = next((folder / "objects").iterdir())
    shard.write_bytes(shard.read_bytes()[:-1])
    damaged = tmp_path / "damaged.zip"
    publish_observatory.release_archive(folder, damaged)
    with pytest.raises(ValueError, match="corrupt Parquet"):
        feed_sync.sync_release(str(damaged), dest, ident, root)
    assert not (dest / "head.json").exists()
    feed_sync.sync_release(archive, dest, ident, root)
    assert feed_sync.installed(dest).name == ident
    (feed_sync.installed(dest) / "objects" / shard.name).write_bytes(b"bad")
    with pytest.raises(ValueError, match="corrupt Parquet"):
        feed_sync.sync_release(archive, dest, ident, root)


def test_sync_rejects_unbound_paths_and_oversize(tmp_path, store, monkeypatch):
    dest, root = store
    symlink = zipfile.ZipInfo("objects/" + "a" * 64 + ".parquet")
    symlink.external_attr = stat.S_IFLNK << 16
    for i, entry in enumerate(("../escape", "objects/../escape", "unbound", "objects/x.parquet", symlink, None)):
        filename = tmp_path / f"{i}.zip"
        with zipfile.ZipFile(filename, "w") as archive:
            archive.writestr("manifest.json", b"{}")
            if entry is not None:
                archive.writestr(feed_sync.SIGNATURE, b"{}")
                archive.writestr(entry, b"content")
        with pytest.raises(ValueError, match="entry|missing"):
            feed_sync.sync_release(str(filename), dest, "a" * 64, root)
    assert not (dest / "head.json").exists()
    assert not (tmp_path / "escape").exists()
    file, ident = pack(tmp_path / "valid", day())
    monkeypatch.setattr(feed_sync, "MAX_PACK", 1024)
    with pytest.raises(ValueError, match="oversized"):
        feed_sync.sync_release(file, dest, ident, root)


def test_network_requires_explicit_unrestricted_open_and_dated_asset(tmp_path, store, monkeypatch, capsys):
    dest, root = store
    file, ident = pack(tmp_path / "valid", day())
    args = ["data", "feed", "sync", url(day()), "--expect", ident, "--trusted-root", str(root), "--out", str(dest)]
    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(CONFIG, "private", False)
    calls = []

    def wire(req, outgoing):
        calls.append(outgoing.full_url)
        response = io.BytesIO(Path(file).read_bytes())
        response.headers = {"Content-Length": str(Path(file).stat().st_size)}
        response.status = 200
        return response

    monkeypatch.setattr(fetch, "_open_request", wire)
    for prefix in ([], ["--mode", "private"], ["--mode", "offline"], ["--private", "--mode", "open"]):
        assert brief_cli.main([*prefix, *args]) != 0
    with policy.mount("offline"):
        assert brief_cli.main(["--mode", "open", *args]) != 0
    for bad in ("http://github.com/observatory.zip", "https://other.test/x", url(day()) + "?study=local"):
        with pytest.raises(ValueError, match="official"):
            feed_sync.sync_release(bad, dest, ident, root, open_requested=True)
    assert not calls
    for target in ("https://other.test", "http://github.com", "https://github.com:8443", "https://user@github.com"):
        assert not policy.permits(fetch.Request(target, "Biomount Observatory", input_class="S0"))
    assert policy.permits(fetch.Request("https://release-assets.githubusercontent.com/asset",
                                        "Biomount Observatory", input_class="S0"))
    with pytest.raises(ValueError, match="tag"):
        feed_sync.sync_release(url(day(-1)), dest, ident, root, open_requested=True)
    assert brief_cli.main(["--mode", "open", *args]) == 0
    assert calls == [url(day(-1)), url(day())]
    assert ledger.report(verify=True)["allowed"] == 2
    assert json.loads(capsys.readouterr().out)["release_id"] == ident


def test_store_paths_and_head_are_bound_to_installed_release(tmp_path, store):
    dest, root = store
    archive, ident = pack(tmp_path / "one", day())
    feed_sync.sync_release(archive, dest, ident, root)
    with pytest.raises(ValueError, match="independent"):
        feed_sync.sync_release(archive, dest, ident, dest / "trusted.json")
    path = dest / "head.json"
    head = json.loads(path.read_bytes())
    for patch in ({"release_id": "0" * 64}, {"observed": day(-2)}, {"history": [ident, ident]},
                  {"history": ["../other", ident]}):
        path.write_bytes(json_bytes({**head, **patch}))
        with pytest.raises(ValueError, match="history|manifest"):
            feed_sync.installed(dest)
        with pytest.raises(ValueError, match="history|manifest"):
            feed_sync.sync_release(archive, dest, ident, root)
    path.write_bytes(json_bytes(head))
    (dest / "releases" / ident / feed_sync.SIGNATURE).unlink()
    with pytest.raises(ValueError, match="regular file"):
        feed_sync.installed(dest)


def test_corrupt_zip_and_partial_http_body_remain_unselected(tmp_path, store, monkeypatch):
    dest, root = store
    archive, ident = pack(tmp_path / "one", day())
    damaged = tmp_path / "partial.zip"
    damaged.write_bytes(Path(archive).read_bytes()[:-1])
    with pytest.raises(ValueError, match="ZIP"):
        feed_sync.sync_release(damaged, dest, ident, root)
    monkeypatch.setattr(CONFIG, "mode", "open")
    monkeypatch.setattr(CONFIG, "private", False)
    response = io.BytesIO(damaged.read_bytes())
    response.status = 200
    response.headers = {"Content-Length": str(Path(archive).stat().st_size)}
    monkeypatch.setattr(fetch, "_open_request", lambda *_: response)
    with pytest.raises(ValueError, match="download"):
        feed_sync.sync_release(url(day()), dest, ident, root, open_requested=True)
    assert not (dest / "head.json").exists()
    assert not list(dest.iterdir())


def test_watch_reauthenticates_installed_history_before_opening_study(tmp_path, store, capsys):
    dest, root = store
    previous, ident = pack(tmp_path / "first", "2025-01-01")
    current, latest = pack(tmp_path / "next", "2025-01-08", first="b", last="c")
    for archive, pin in ((previous, ident), (current, latest)):
        feed_sync.sync_release(archive, dest, pin, root, max_age_days=4000)
    paper = tmp_path / "private.md"
    paper.write_text("PMID:12345")
    args = ["--mode", "offline", "watch", str(paper), "--observatory", str(dest),
            "--trusted-root", str(root), "--since", "2025-01"]
    assert brief_cli.main(args) == 0
    audit = json.loads(capsys.readouterr().out)
    assert audit["observatory"]["release_ids"] == [ident, latest]
    paper.rename(tmp_path / "unavailable")
    old, new = feed_sync.history(dest)
    (old / feed_sync.SIGNATURE).write_bytes((new / feed_sync.SIGNATURE).read_bytes())
    assert brief_cli.main(args) == 2
    err = capsys.readouterr().err
    assert "untrusted Sigstore" in err and "private" not in err
