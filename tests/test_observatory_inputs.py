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
        path = tmp_path / side / "retractions.csv"
        header, fixed, changed = path.read_text(encoding="utf-8").splitlines()
        with path.open("w", encoding="utf-8") as out:
            out.write(f"{header},Reason\n{fixed},\n{changed},Other; Temporary Removal;\n")
            for k in range(1100, 1105):
                out.write(f"{k},10.0000/demo{k},,Correction,2025-01-01,Temporary Removal Proposed\n")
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
    manifest = json.loads((candidate / "manifest.json").read_bytes())
    assert manifest["sources"]["retractions"]["temporary_removals"] == ["1002"]
    for name, key in (("10-2", "1001"), ("checkpoint", "1002")):
        meta = json.loads((second / name / "capture.json").read_bytes())
        assert meta["sources"]["retractions"]["temporary_removals"] == [key]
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
    capture = second / "10-2/capture.json"
    legacy = json.loads(capture.read_bytes())
    del legacy["sources"]["clinvar"]["allele_projection"]
    capture.write_text(json.dumps(legacy))
    with pytest.raises(ValueError, match="incompatible ClinVar checkpoint"):
        observatory._build(second / "10-2", second / "checkpoint", "2026-12-19",
                           second / "other", "full", task._compare_projected)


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


def _weekly_pair(folder, monkeypatch):
    inputs(folder)
    for side in ("baseline", "current"):
        with (folder / side / task.FILES["retractions"]).open("a", encoding="utf-8") as out:
            for k in range(1100, 1105):
                out.write(f"{k},10.0000/demo{k},,Correction,2025-01-01\n")
    monkeypatch.setattr(observatory, "FLOORS", dict.fromkeys(task.FILES, 1))
    first, second = folder / "first", folder / "second"
    first.mkdir()
    second.mkdir()
    return first, second


def _bootstrap(first, second, monkeypatch, folder):
    import zipfile
    mock_hosts(monkeypatch, folder / "baseline")
    result = task.weekly(first, "1-1", DAY, first / "candidate", fetch_references=True)
    assert result["initial_baseline"] and not (first / "candidate").exists()
    assert {p.name for p in (first / "1-1").iterdir()} == {"capture.json"}
    archive = first / "prior.zip"
    with zipfile.ZipFile(archive, "w") as z:
        for path in (first / "checkpoint").iterdir():
            z.write(path, path.name)
        assert set(z.namelist()) == task.CHECKPOINT
    task._unpack(second, archive, "1-1", "sha256:" + hashlib.sha256(archive.read_bytes()).hexdigest())
    mock_hosts(monkeypatch, folder / "current")


def test_recreate_both_pinned_checkpoints_without_promoting(tmp_path, monkeypatch):
    from scripts import replay_checkpoint as archive

    pytest.importorskip("pyarrow")
    first, second = _weekly_pair(tmp_path, monkeypatch)
    _bootstrap(first, second, monkeypatch, tmp_path)
    folder = second / "candidate"
    release = task.weekly(second, "2-1", date(2026, 12, 19), folder)["release_id"]
    old, new = second / "1-1", second / "checkpoint"
    original = (second / "active.json").read_bytes()
    pair = tmp_path / "recovery.json"
    pin = archive.record(folder, old, new, pair, expect=release)["receipt_sha256"]
    assert pin == hashlib.sha256(pair.read_bytes()).hexdigest()
    a, b = tmp_path / "restored-1", tmp_path / "restored-2"
    with pytest.raises(ValueError, match="unexpected replay receipt"):
        archive.recover(folder, new, pair, a, to="baseline", expect="0" * 64)
    with pytest.raises(ValueError, match="retained capture"):
        archive.recover(folder, old, pair, a, to="baseline", expect=pin)
    assert not a.exists()
    archive.recover(folder, new, pair, a, to="baseline", expect=pin)
    archive.recover(folder, a, pair, b, to="current", expect=pin)
    with pytest.raises(ValueError, match="output must be new"):
        archive.recover(folder, b, pair, a, to="baseline", expect=pin)
    for restored, reference in ((a, old), (b, new)):
        assert {f.name for f in restored.iterdir()} == task.CHECKPOINT
        for name in task.CHECKPOINT:
            assert (restored / name).read_bytes() == (reference / name).read_bytes()

    # Corrupt the final source so earlier staged files must also disappear.
    broken = tmp_path / "incomplete"
    with (b / "retractions.tsv.gz").open("ab") as f:
        f.write(b"invalid")
    with pytest.raises(ValueError, match="corrupt weekly"):
        archive.recover(folder, b, pair, broken, to="baseline", expect=pin)
    assert not broken.exists() and (second / "active.json").read_bytes() == original
    wrong = json.loads(pair.read_bytes())
    target = json.loads(wrong["baseline"])
    target["sources"]["retractions"]["compressed_sha256"] = "sha256:" + "0" * 64
    wrong["baseline"] = json.dumps(target)
    raw = json.dumps(wrong).encode()
    bad = tmp_path / "other.json"
    bad.write_bytes(raw)
    with pytest.raises(ValueError, match="restored bytes differ"):
        archive.recover(folder, new, bad, broken, to="baseline", expect=hashlib.sha256(raw).hexdigest())
    assert not broken.exists() and (second / "active.json").read_bytes() == original


def test_stream_delta_checks_absence_and_exact_prior_rows():
    from scripts.replay_checkpoint import _merge

    def merge(start, left, right, to="current"):
        change = dict(key="b", before=left, after=right)
        return list(_merge(iter(start), iter([change]), to))

    original = [("a", "1"), ("c", "3")]
    expanded = [("a", "1"), ("b", "2"), ("c", "3")]
    assert merge(original, None, "2") == expanded
    assert merge(expanded, None, "2", "baseline") == original
    assert merge(expanded, "2", None) == original
    assert merge(original, "2", None, "baseline") == expanded
    assert merge(expanded, "2", "4")[1] == ("b", "4")
    for start, left in ((original, "2"), (expanded, None), (expanded, "1")):
        with pytest.raises(ValueError, match="source mismatch"):
            merge(start, left, "4")
    with pytest.raises(ValueError, match="missing final notice"):
        list(_merge(iter(original), iter([]), "current", complete=True))


def test_ephemeral_weekly_keeps_public_receipts_and_flags_gaps(tmp_path, monkeypatch, upstream):
    pytest.importorskip("pyarrow")
    first, second = _weekly_pair(tmp_path, monkeypatch)
    raw = upstream("VCV000018088.62.xml.gz").read_bytes()
    (tmp_path / "current" / task.FILES["clinvar"]).write_bytes(raw)
    _bootstrap(first, second, monkeypatch, tmp_path)
    candidate = second / "candidate"
    result = task.weekly(second, "2-1", date(2026, 12, 20), candidate)
    assert result["history_gap"] and result["observation_days"] == 8
    assert result["reference_sequences"] == 0
    assert {p.name for p in (second / "2-1").iterdir()} == {"capture.json"}
    manifest = json.loads((candidate / "manifest.json").read_bytes())
    assert "reference_windows" not in manifest["sources"]["clinvar"]
    assert manifest["sources"]["clinvar"]["current"]["sha256"] == hashlib.sha256(raw).hexdigest()
    assert observatory.verify(candidate, baseline=tmp_path/"baseline", current=tmp_path/"current",
                              expect=result["release_id"])["replayed"]


def _short_chromosome(monkeypatch):
    from biomount import reference
    template = b"TTC" + b"A" * 350 + b"GT"
    ident = "SQ." + reference.truncated(hashlib.sha512(template))
    chrom = reference.Contig("GRCh38", "1", "NC_000001.11", len(template), ident)
    for code in (chrom.chrom, chrom.accession):
        monkeypatch.setitem(reference.CONTIGS, (chrom.assembly, code), chrom)
    monkeypatch.setattr(task, "_contigs", lambda: {ident: chrom})
    return chrom, template


def test_weekly_windowed_delta_matches_raw_pair_without_leaking_references(tmp_path, monkeypatch):
    import gzip
    from biomount.config import CONFIG
    pytest.importorskip("pyarrow")
    first, second = _weekly_pair(tmp_path, monkeypatch)
    chrom, template = _short_chromosome(monkeypatch)
    for side, alt in (("baseline", "CT"), ("current", "CA")):
        xml = ('<VariationArchive Accession="VCV000000001" VariationID="1" Version="1">'
               '<RecordStatus>current</RecordStatus><ClassifiedRecord><SimpleAllele VariationID="1" AlleleID="77">'
               '<Location><SequenceLocation Assembly="GRCh38" Chr="1" positionVCF="3" referenceAlleleVCF="C" '
               f'alternateAlleleVCF="{alt}"/></Location></SimpleAllele><Classifications/>'
               '</ClassifiedRecord></VariationArchive>')
        (tmp_path / side / task.FILES["clinvar"]).write_bytes(gzip.compress(xml.encode()))
    _bootstrap(first, second, monkeypatch, tmp_path)
    get, urls = task._open, []

    def fake_open(url, method="GET"):
        if "assembled_chromosomes" not in url:
            return get(url, method)
        assert not (second / "2-1" / task.FILES["clinvar"]).exists()
        urls.append(url)
        if len(urls) == 1:
            raise HTTPError(url, 503, "temporary", {}, None)
        return response(gzip.compress(b">NC_000001.11\n" + template + b"\n"))

    monkeypatch.setattr(task, "_open", fake_open)
    monkeypatch.setattr(task.time, "sleep", lambda _: None)
    monkeypatch.setattr(task.shutil, "disk_usage", lambda _: type("Disk", (), {"free": 10 << 30})())
    monkeypatch.setattr(CONFIG, "reference_dir", str(tmp_path / "unused-private-store"))
    candidate = second / "candidate"
    result = task.weekly(second, "2-1", date(2026, 12, 19), candidate, fetch_references=True)
    assert len(urls) == 2 and len(set(urls)) == 1
    assert urls[0].startswith(task.NCBI) and urls[0].endswith("/FASTA/chr1.fna.gz")
    assert not result["history_gap"] and result["reference_sequences"] == 1
    assert not list(second.rglob("SQ.*")) and set(p.name for p in (second / "checkpoint").iterdir()) == task.CHECKPOINT
    assert CONFIG.reference_dir == str(tmp_path / "unused-private-store")
    manifest = json.loads((candidate / "manifest.json").read_bytes())
    clinvar = manifest["sources"]["clinvar"]
    assert clinvar["reference_windows"] and not any(str(tmp_path) in str(item) for item in manifest.values())
    row, = observatory._verified_rows(candidate, "clinvar", clinvar, decode=True)
    window = row["after"]["coordinates"][0]["window"]
    assert (window["vrs_start"], window["vrs_end"]) == (3, 353)
    staged = second / "references"
    staged.mkdir()
    (staged / chrom.refget).write_bytes(template)
    with task._references(second, False):
        assert observatory.verify(candidate, baseline=tmp_path/"baseline", current=tmp_path/"current",
                                  expect=result["release_id"], reference_windows=True)["replayed"]


def test_bad_reference_rejects_candidate_and_preserves_baseline(tmp_path, monkeypatch):
    first, second = _weekly_pair(tmp_path, monkeypatch)
    _bootstrap(first, second, monkeypatch, tmp_path)
    chrom, template = _short_chromosome(monkeypatch)
    task.capture(second, "3-1", date(2026, 12, 19))
    staged = second / "references"
    staged.mkdir()
    with pytest.raises(ValueError, match="missing staged reference"):
        with task._references(second, False):
            pytest.fail("missing reference accepted")
    (staged / chrom.refget).write_bytes(template[:-1] + b"N")
    with pytest.raises(ValueError, match="corrupt local reference"):
        task.prepare(second, "3-1", second / "candidate", reference_windows=True)
    assert not (second / "candidate").exists() and task._head(second)["run"] == "1-1"


@pytest.mark.parametrize("limit,match", [("MAX_CHECKPOINT", "size budget"), ("MAX_ROW", "oversized projection"),
                                         ("MAX_PROJECTION", "oversized projection")])
def test_writer_cannot_commit_a_checkpoint_larger_than_the_reader(tmp_path, monkeypatch, limit, match):
    first, _ = _weekly_pair(tmp_path, monkeypatch)
    mock_hosts(monkeypatch, tmp_path / "baseline")
    monkeypatch.setattr(task, limit, 1)
    with pytest.raises(ValueError, match=match):
        task.weekly(first, "1-1", DAY, first / "candidate")
    assert not (first / "checkpoint").exists() and not (first / "1-1").exists()


def test_restore_rejects_expired_or_altered_projection_before_selection(tmp_path, monkeypatch):
    import subprocess
    import zipfile
    first, second = _weekly_pair(tmp_path, monkeypatch)
    mock_hosts(monkeypatch, tmp_path / "baseline")
    task.weekly(first, "9-1", DAY, first / "candidate")
    (first / "checkpoint/clinvar.tsv.gz").write_bytes(b"truncated")
    archive = tmp_path / "checkpoint.zip"
    with zipfile.ZipFile(archive, "w") as bundle:
        for path in (first / "checkpoint").iterdir():
            bundle.write(path, path.name)
    prior = {"id": 9, "run_attempt": 1, "path": ".github/workflows/observatory.yml", "event": "schedule",
             "head_repository": {"full_name": task.REPO}, "head_branch": "main", "head_sha": "a",
             "status": "completed", "conclusion": "success"}
    meta = {"id": 111, "workflow_run": prior, "name": "checkpoint-9-1", "expired": True,
            "size_in_bytes": archive.stat().st_size, "digest": "sha256:" + hashlib.sha256(archive.read_bytes()).hexdigest()}

    def api(cmd):
        item = {"artifacts": [meta]} if "/artifacts?" in cmd[-1] else {"total_count": 1, "workflow_runs": [prior]}
        return json.dumps(item).encode()

    monkeypatch.setattr(subprocess, "check_output", api)
    with pytest.raises(ValueError, match="missing or untrusted"):
        task.restore(second)
    meta["expired"] = False
    monkeypatch.setattr(subprocess, "run", lambda cmd, check, stdout: stdout.write(archive.read_bytes()))
    with pytest.raises(ValueError, match="corrupt weekly checkpoint"):
        task.restore(second)
    assert not (second / "active.json").exists() and not (second / "9-1").exists()


def test_sorted_runs_match_sqlite_and_reject_duplicates_across_runs(tmp_path, monkeypatch, upstream):
    import gzip
    from biomount import local

    first, _ = _weekly_pair(tmp_path, monkeypatch)
    sample = tmp_path / "current"
    (sample / task.FILES["clinvar"]).write_bytes(upstream("VCV000013961.143.gz").read_bytes())
    table = sample / task.FILES["retractions"]
    with table.open("a", encoding="utf-8") as out:
        for k in ("20", "2", "11111", "3"):
            out.write(f"{k},10.0000/demo{k},,Retraction,2020-12-01\n")
    mock_hosts(monkeypatch, sample)
    task.capture(first, "1-1", DAY)
    captured = first / "1-1"
    original = task._checkpoint(captured, first / "one")
    monkeypatch.setattr(task, "RUN_BYTES", 1)
    split = task._checkpoint(captured, first / "split")
    assert original == split
    for name in task.FILES:
        target = first / "split" / f"{name}.tsv.gz"
        with observatory._index() as db:
            observatory._load(db, "current", name, captured, "full")
            expected = "".join(f"{k}\t{v}\n" for k, v in db.execute("SELECT k,v FROM current ORDER BY k"))
        assert gzip.decompress(target.read_bytes()) == expected.encode()
    clone = captured / task.FILES["retractions"]
    with clone.open("a", encoding="utf-8") as f:
        f.write("2,10.0000/demo222,,Correction,2021-01-01\n")
    info = captured / "capture.json"
    receipt = json.loads(info.read_bytes())
    receipt["sources"]["retractions"].update(sha256=local._hash(clone)[7:], bytes=clone.stat().st_size)
    info.write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="duplicate retractions key"):
        task._checkpoint(captured, first / "rejected")
    assert not (first / "rejected").exists()


def test_streamed_weekly_matches_raw_checkpoint_and_keeps_prior_on_failure(tmp_path, monkeypatch, upstream):
    first, second = _weekly_pair(tmp_path, monkeypatch)
    archive = upstream("VCV000013961.143.gz").read_bytes()
    (tmp_path / "current" / task.FILES["clinvar"]).write_bytes(archive)
    _bootstrap(first, second, monkeypatch, tmp_path)
    original = task._vcv
    request = task._open
    before = (second / "active.json").read_bytes()
    prior = {p.name: p.read_bytes() for p in (second / "1-1").iterdir()}
    sent = archive
    bad_range = False

    def serve(url, method="GET", *, span=None):
        if span is None:
            return request(url, method)
        left, right = span
        end = right + int(bad_range)
        block = response(sent[left:right+1], **{"Content-Range": f"bytes {left}-{end}/{len(archive)}"})
        block.status = 206
        return block

    def stream(path, url, md5, *, projection):
        assert projection is not None
        receipt = original(path, url, md5, width=4096, projection=projection)
        assert not path.exists() and projection.is_file()
        return receipt

    monkeypatch.setattr(task, "_open", serve)
    monkeypatch.setattr(task, "_vcv", stream)
    # Timestamp-only change still decodes to identical XML. A damaged gzip
    # trailer and a mismatched byte range exercise different failure paths.
    for offset, error in [(4, "digest mismatch"), (-1, "invalid or truncated"), (None, "byte range")]:
        bad_range = offset is None
        sent = bytearray(archive)
        if offset is not None:
            sent[offset] ^= 1
        with pytest.raises(ValueError, match=error):
            task.capture(second, "2-1", date(2026, 12, 19), project=True)
        assert (second / "active.json").read_bytes() == before
        assert {p.name: p.read_bytes() for p in (second / "1-1").iterdir()} == prior
        assert not (second / "checkpoint").exists() and not (second / "2-1").exists()
    bad_range = False
    task.capture(second, "2-1", date(2026, 12, 19), project=True)
    check = second / "checkpoint"
    meta = json.loads((check / "capture.json").read_bytes())["sources"]["clinvar"]
    expected = {"bytes": len(archive), "sha256": hashlib.sha256(archive).hexdigest()}
    task._save_projection("clinvar", tmp_path / "current", expected, tmp_path / "raw.gz", task.MAX_CHECKPOINT)
    assert meta.items() >= expected.items()
    assert (check / "clinvar.tsv.gz").read_bytes() == (tmp_path / "raw.gz").read_bytes()
