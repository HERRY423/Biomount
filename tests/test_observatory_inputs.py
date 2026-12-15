"""Offline rehearsal of acquisition, full-scope gates and the upload checkpoint."""

import base64
from datetime import date
from email.message import Message
import hashlib
from io import BytesIO
import json
from urllib.error import HTTPError

import pytest

from biomount import observatory
from examples.observatory.demo import inputs
from scripts import observatory_inputs as task

MANE = "MANE.GRCh38.v1.5.summary.txt.gz"
REV = "4" * 40
DAY = date(2026, 12, 12)


def response(raw, **headers):
    result = BytesIO(raw)
    result.status = 200
    result.headers = Message()
    for key, value in {"Content-Length": str(len(raw)), **headers}.items():
        result.headers[key] = value
    return result


def mock_hosts(monkeypatch, folder, *, monthly=False):
    files = {key: (folder / file).read_bytes() for key, file in task.FILES.items()}
    vcv = task.MONTHLY if monthly else task.WEEKLY

    def request(url, method="GET"):
        if url == task.WEEKLY + ".md5" and monthly:
            raise HTTPError(url, 404, "monthly rollover", {}, None)
        if url == vcv + ".md5":
            md5 = hashlib.md5(files["clinvar"]).hexdigest()
            return response(f"{md5} */am/ftp-pub-clinvar/xml/{vcv.split('/')[-1]}\n".encode())
        if url == vcv:
            return response(files["clinvar"], **{"Last-Modified": "Wed, 09 Dec 2026 15:54:17 GMT"})
        if url == task.MANE:
            return response(f'<a href="{MANE}">summary</a><a href="https://outside.test">unused</a>'.encode())
        if url == task.MANE + MANE:
            return response(files["mane"])
        if url == task.HGNC:
            data = response(files["hgnc"])
            data.headers["x-goog-hash"] = "crc32c=unused"
            data.headers["x-goog-hash"] = "md5=" + base64.b64encode(hashlib.md5(files["hgnc"]).digest()).decode()
            return data
        if url == task.CROSSREF + "?ref=main":
            assert method == "HEAD"
            return response(b"", **{"X-Gitlab-Commit-Id": REV,
                                    "X-Gitlab-Content-Sha256": hashlib.sha256(files["retractions"]).hexdigest()})
        assert url == task.RAW.format(REV)
        return response(files["retractions"])

    monkeypatch.setattr(task, "_open", request)


def test_initial_capture_checks_real_floors_and_staleness(tmp_path, monkeypatch):
    inputs(tmp_path)
    mock_hosts(monkeypatch, tmp_path / "baseline", monthly=True)
    assert task.FILES == observatory.INPUTS
    assert task.capture(tmp_path, "1-1", DAY) == ""
    info = json.loads((tmp_path / "1-1/capture.json").read_bytes())
    assert info["sources"]["clinvar"]["url"] == task.MONTHLY
    with pytest.raises(ValueError, match="coverage floor"):
        task.validate(tmp_path, "1-1", tmp_path / "candidate")
    with pytest.raises(FileNotFoundError):
        task.promote(tmp_path, "1-1")
    with pytest.raises(ValueError, match="stale"):
        task.capture(tmp_path, "2-1", date(2027, 1, 1))
    assert not (tmp_path / "2-1").exists() and task._head(tmp_path) is None


def test_two_weeks_and_failed_upload(tmp_path, monkeypatch):
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    for side in ("baseline", "current"):
        with (tmp_path / side / "retractions.csv").open("a", encoding="utf-8") as out:
            for key in range(1100, 1105):
                out.write(f"{key},10.0000/demo{key},,Correction,2025-01-01\n")
    # Only this test substitutes a tiny coverage threshold. Exercise the production parser and Parquet.
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(task.FILES, 1))
    mock_hosts(monkeypatch, tmp_path / "baseline")
    dest = tmp_path / "candidate"
    assert task.capture(tmp_path, "1-1", DAY) == ""
    task.validate(tmp_path, "1-1", dest)
    assert not dest.exists()
    task.promote(tmp_path, "1-1")
    with pytest.raises(ValueError, match="advance"):
        task.capture(tmp_path, "2-1", DAY)
    mock_hosts(monkeypatch, tmp_path / "current")
    day = date(2026, 12, 19)
    assert task.capture(tmp_path, "2-1", day) == "1-1"
    result = observatory.build(tmp_path / "1-1", tmp_path / "2-1", day.isoformat(), dest, "full")
    observatory.verify(dest, expect=result["release_id"], require_full=True)
    with monkeypatch.context() as limited:
        limited.setattr(task, "MAX_CANDIDATE", 1)
        with pytest.raises(ValueError, match="size budget"):
            task.validate(tmp_path, "2-1", dest)
    assert not (tmp_path / "verified-2-1.json").exists()
    task.validate(tmp_path, "2-1", dest)
    # A failed artifact upload skips promote. A rerun must still compare against the same baseline.
    assert task.capture(tmp_path, "2-2", day) == "1-1"
    task.validate(tmp_path, "2-2", dest)
    task.promote(tmp_path, "2-2")
    with pytest.raises(ValueError, match="different baseline"):
        task.promote(tmp_path, "2-1")
    assert task._head(tmp_path)["run"] == "2-2"


@pytest.mark.parametrize("options,headers", [
    ({"md5": "0" * 32}, {}), ({"sha256": "0" * 64}, {}), ({}, {"Content-Length": "7"}),
    ({}, {"Content-Encoding": "gzip"}),
])
def test_rejects_incomplete_or_changed_payloads(tmp_path, monkeypatch, options, headers):
    monkeypatch.setattr(task, "_open", lambda url: response(b"abc", **headers))
    with pytest.raises(ValueError):
        task._download(tmp_path / "test", task.WEEKLY, 100, **options)


def test_ephemeral_runner_matches_raw_replay_and_rejects_corrupt_checkpoint(tmp_path, monkeypatch, upstream):
    import zipfile
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    for side in ("baseline", "current"):
        with (tmp_path / side / "retractions.csv").open("a", encoding="utf-8") as out:
            for k in range(1100, 1105):
                out.write(f"{k},10.0000/demo{k},,Correction,2025-01-01\n")
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(task.FILES, 1))
    first, second = tmp_path / "first", tmp_path / "second"
    first.mkdir()
    second.mkdir()
    mock_hosts(monkeypatch, tmp_path / "baseline")
    assert not task.capture(first, "10-2", DAY)
    result = task.prepare(first, "10-2", first / "candidate")
    assert result["initial_baseline"] and not (first / "candidate").exists()
    archive = tmp_path / "projection.zip"
    with zipfile.ZipFile(archive, "w") as z:
        for path in (first / "checkpoint").iterdir():
            z.write(path, path.name)
        assert set(z.namelist()) == task.CHECKPOINT
        assert "clinvar.xml.gz" not in z.namelist()
    checksum = "sha256:" + hashlib.sha256(archive.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="digest"):
        task._unpack(second, archive, "10-2", "sha256:" + "0"*64)
    with pytest.raises(ValueError, match="different run"):
        task._unpack(second, archive, "10-3", checksum)
    assert not (second / "active.json").exists()
    task._unpack(second, archive, "10-2", checksum)
    mock_hosts(monkeypatch, tmp_path / "current")
    assert task.capture(second, "20-1", date(2026, 12, 19)) == "10-2"
    candidate = second / "candidate"
    release = task.prepare(second, "20-1", candidate)
    result = observatory.verify(candidate, require_full=True, expect=release["release_id"],
                                baseline=first / "10-2", current=second / "20-1")
    assert result["replayed"]
    from biomount import brief_cli
    path = upstream("1000G_phase1.indels.b37.small.vcf.gz")
    assert brief_cli.main(["watch", str(path), "--observatory", str(candidate), "--expect", result["release_id"],
                           "--fail-on", "incomplete"]) == 1
    assert task._head(second)["run"] == "10-2"
    (second / "10-2/mane.tsv.gz").write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="corrupt weekly"):
        observatory._build(second / "10-2", second / "checkpoint", "2026-12-19",
                           second / "other", "full", task._compare_projected)
    assert not (second / "other").exists()


def test_runner_rejects_non_main_and_failed_checkpoints(tmp_path, monkeypatch):
    import subprocess
    prior = {"id": 9, "run_attempt": 1, "path": ".github/workflows/observatory.yml", "event": "schedule",
             "head_repository": {"full_name": task.REPO}, "head_branch": "main", "head_sha": "a",
             "status": "completed", "conclusion": "success"}
    for k, v in (("head_branch", "work"), ("event", "pull_request"), ("path", "other"),
                 ("conclusion", "failure"), ("head_repository", {"full_name": "fork"})):
        data = {"total_count": 1, "workflow_runs": [{**prior, k: v}]}
        monkeypatch.setattr(subprocess, "check_output", lambda *a, **kw: json.dumps(data).encode())
        with pytest.raises(ValueError, match="unexpected observatory run"):
            task.restore(tmp_path)
    assert not (tmp_path / "active.json").exists()


def test_resumable_vcv_uses_confirmed_offsets_and_complete_digest(tmp_path, monkeypatch, upstream):
    raw = upstream("VCV000018088.62.xml.gz").read_bytes()
    length = len(raw)
    md5 = hashlib.md5(raw, usedforsecurity=False).hexdigest()
    starts = []

    def get(url, method="GET", *, span=None):
        if method == "HEAD":
            return response(raw, **{"Last-Modified": "Wed, 09 Dec 2026 15:54:17 GMT"})
        first, last = span
        starts.append(first)
        if len(starts) == 2:
            raise HTTPError(url, 503, "temporary", {}, None)
        data = raw[first:last+1]
        if len(starts) == 3:
            data = data[:-1]
        block = response(data, **{"Content-Range": f"bytes {first}-{last}/{length}"})
        block.status = 206
        return block

    monkeypatch.setattr(task, "_open", get)
    monkeypatch.setattr(task.time, "sleep", lambda delay: None)
    target = tmp_path / "source.xml.gz"
    info = task._vcv(target, task.WEEKLY, md5, width=2048)
    assert starts[:4] == [0, 2048, 2048, 2048]
    assert target.read_bytes() == raw and info["sha256"] == hashlib.sha256(raw).hexdigest()
    with pytest.raises(ValueError, match="digest"):
        task._vcv(tmp_path / "changed", task.WEEKLY, "0" * 32, width=2048)
    with pytest.raises(ValueError, match="range"):
        task._block(task.WEEKLY, 0, length + 1, 4096)
