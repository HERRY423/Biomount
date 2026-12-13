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
