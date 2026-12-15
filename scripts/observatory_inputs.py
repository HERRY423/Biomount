"""Weekly public inputs only. No project configuration, caller-supplied URLs or publication."""

import argparse
import base64
from contextlib import closing, contextmanager
import gzip
from datetime import date
from email.utils import parsedate_to_datetime
import hashlib
from http.client import IncompleteRead
import json
from pathlib import Path
import re
import shutil
import stat
import subprocess
import zipfile
import tempfile
import time
from urllib.error import HTTPError
from urllib.request import HTTPRedirectHandler, Request, build_opener

MAX_CANDIDATE = 1_500_000_000  # reserve ZIP overhead for the release job
NCBI = "https://ftp.ncbi.nlm.nih.gov/"
WEEKLY = NCBI + "pub/clinvar/xml/weekly_release/ClinVarVCVRelease_00-latest_weekly.xml.gz"
MONTHLY = NCBI + "pub/clinvar/xml/ClinVarVCVRelease_00-latest.xml.gz"
MANE = NCBI + "refseq/MANE/MANE_human/current/"
HGNC = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
CROSSREF = "https://gitlab.com/api/v4/projects/crossref%2Fretraction-watch-data/repository/files/retraction_watch.csv"
RAW = "https://gitlab.com/crossref/retraction-watch-data/-/raw/{}/retraction_watch.csv"
FILES = {"clinvar": "clinvar.xml.gz", "mane": "mane.txt.gz", "hgnc": "hgnc.tsv", "retractions": "retractions.csv"}


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _open(url, method="GET", *, span=None):
    request = Request(url, method=method, headers={"Accept-Encoding": "identity"})
    if span:
        request.add_header("Range", f"bytes={span[0]}-{span[1]}")
    return build_opener(_NoRedirect()).open(request, timeout=180)


def _text(url):
    with _open(url) as response:
        raw = response.read(256 * 1024 + 1)
        if response.status != 200 or len(raw) > 256 * 1024:
            raise ValueError("unexpected source metadata response")
        return raw.decode("utf-8")


def _clinvar():
    # NCBI clears weekly_release each month. Only a missing weekly sidecar allows fallback.
    try:
        url, raw = WEEKLY, _text(WEEKLY + ".md5")
    except HTTPError as exc:
        if exc.code != 404:
            raise
        url, raw = MONTHLY, _text(MONTHLY + ".md5")
    match = re.fullmatch(r"([a-fA-F0-9]{32})\s+\*?([^\s]+)", raw.strip())
    if not match or Path(match[2]).name != url.rsplit("/", 1)[1]:
        raise ValueError("invalid ClinVar MD5 sidecar")
    return url, match[1].lower()


def _download(path, url, limit, *, md5=None, sha256=None):
    hashes = hashlib.sha256(), hashlib.md5(usedforsecurity=False)
    total = 0
    with _open(url) as response, path.open("xb") as out:
        headers = response.headers
        if response.status != 200 or headers.get("Content-Encoding", "identity") != "identity":
            raise ValueError("expected a complete identity-encoded response")
        if url == HGNC:
            values = ",".join(headers.get_all("x-goog-hash", []))
            found = re.search(r"(?:^|,)\s*md5=([^,\s]+)", values)
            if not found:
                raise ValueError("missing HGNC object checksum")
            md5 = base64.b64decode(found[1], validate=True).hex()
        length = headers.get("Content-Length")
        if not length and not (md5 or sha256):
            raise ValueError("missing upstream size and checksum")
        while chunk := response.read(1024 * 1024):
            total += len(chunk)
            if total > limit:
                raise ValueError("public input exceeds size limit")
            for hasher in hashes:
                hasher.update(chunk)
            out.write(chunk)
        modified = headers.get("Last-Modified")
    actual = hashes[0].hexdigest()
    if (not total or (length is not None and total != int(length))
            or (md5 and hashes[1].hexdigest() != md5) or (sha256 and actual != sha256)):
        raise ValueError(f"incomplete or corrupt {path.name}")
    return {"url": url, "bytes": total, "sha256": actual, "upstream_md5": md5, "upstream_sha256": sha256,
            "modified": parsedate_to_datetime(modified).date().isoformat() if modified else None}


def _block(url, start, size, width):
    # Retry a transient network failure at the last confirmed byte. Never
    # append a partial block or infer its offset from the returned length.
    for attempt in range(6):
        stop = min(size, start + max(1, width >> (2 * (attempt // 2))))
        try:
            with _open(url, span=(start, stop - 1)) as r:
                if (r.status != 206 or r.headers.get("Content-Encoding", "identity") != "identity" or
                        r.headers.get("Content-Range") != f"bytes {start}-{stop-1}/{size}"):
                    raise ValueError("unexpected ClinVar byte range")
                block = r.read(stop - start + 1)
                if len(block) == stop - start:
                    return block
        except HTTPError as exc:
            if exc.code not in (408, 429, 500, 502, 503, 504):
                raise
            exc.close()
        except (OSError, IncompleteRead):
            pass
        if attempt < 5:
            time.sleep(2 ** attempt)
    raise ValueError("incomplete ClinVar byte range")


def _vcv(path, url, md5, *, width=32 << 20):
    # The upstream XML archive exceeds 6 GB. A single interrupted response
    # must not discard hours of acquisition. Still require the whole-file MD5.
    with _open(url, "HEAD") as response:
        size = int(response.headers.get("Content-Length", "0"))
        modified = response.headers.get("Last-Modified")
        if response.status != 200 or not modified or not 0 < size <= 20 << 30:
            raise ValueError("missing or invalid ClinVar archive metadata")
    if size <= width:
        return _download(path, url, 20 << 30, md5=md5)
    sha, check = hashlib.sha256(), hashlib.md5(usedforsecurity=False)
    with path.open("xb") as out:
        while out.tell() < size:
            block = _block(url, out.tell(), size, width)
            sha.update(block)
            check.update(block)
            out.write(block)
    if check.hexdigest() != md5:
        raise ValueError("ClinVar archive digest mismatch")
    return {"url": url, "bytes": size, "sha256": sha.hexdigest(), "upstream_md5": md5, "upstream_sha256": None,
            "modified": parsedate_to_datetime(modified).date().isoformat()}


def collect(directory, observed):
    url, md5 = _clinvar()
    versions = set(re.findall(r'href="(MANE\.GRCh38\.v[0-9]+(?:\.[0-9]+)+\.summary\.txt\.gz)"', _text(MANE)))
    if len(versions) != 1:
        raise ValueError("expected a unique current MANE GRCh38 summary")
    with _open(CROSSREF + "?ref=main", "HEAD") as response:
        commit = response.headers.get("X-Gitlab-Commit-Id", "")
        sha = response.headers.get("X-Gitlab-Content-Sha256", "")
        if response.status != 200 or not re.fullmatch("[0-9a-f]{40}", commit) or not re.fullmatch("[0-9a-f]{64}", sha):
            raise ValueError("missing Crossref revision or checksum")
    data = {
        "mane": _download(directory / FILES["mane"], MANE + versions.pop(), 128 << 20),
        "hgnc": _download(directory / FILES["hgnc"], HGNC, 256 << 20),
        "retractions": _download(directory / FILES["retractions"], RAW.format(commit), 1024 << 20, sha256=sha),
        "clinvar": _vcv(directory / FILES["clinvar"], url, md5),
    }
    modified = data["clinvar"]["modified"]
    if not modified or not 0 <= (observed - date.fromisoformat(modified)).days <= 14:
        raise ValueError("missing, stale or future ClinVar release date")
    return data


def _run(value):
    if not re.fullmatch("[1-9][0-9]*-[1-9][0-9]*", value):
        raise ValueError("expected a run ID and attempt")
    return value


def _head(root):
    head = root / "active.json"
    if not head.exists():
        return None
    data = json.loads(head.read_bytes())
    if not (root / _run(data["run"])).is_dir():
        raise ValueError("missing active baseline")
    return data


def capture(root, run, observed):
    prior = _head(root)
    if prior and observed <= date.fromisoformat(prior["observed"]):
        raise ValueError("observation date must advance")
    target = root / _run(run)
    if target.exists():
        raise ValueError("use a new run ID")
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        stage = Path(tmp)
        sources = collect(stage, observed)
        if prior and sources["clinvar"]["modified"] < prior["sources"]["clinvar"]["modified"]:
            raise ValueError("ClinVar release rollback")
        pending = {"run": run, "previous": prior["run"] if prior else "", "observed": observed.isoformat(),
                   "sources": sources}
        (stage / "capture.json").write_text(json.dumps(pending, indent=2), encoding="utf-8")
        stage.rename(target)
    return pending["previous"]


def _check(sources, stats):
    for name in FILES:
        if any(sources[name][k] != stats[name][k] for k in ("sha256", "bytes")):
            raise ValueError(f"{name} differs from its capture")


def validate(root, run, candidate):
    """Bind each verified input to the acquisition receipt. Never invent a first comparison."""
    current = root / _run(run)
    pending = json.loads((current / "capture.json").read_bytes())
    prior = _head(root)
    if pending["run"] != run or pending["previous"] != (prior["run"] if prior else ""):
        raise ValueError("baseline changed during collection")
    if prior:
        if sum(p.stat().st_size for p in candidate.rglob("*") if p.is_file()) > MAX_CANDIDATE:
            raise ValueError("candidate exceeds publication size budget")
        manifest = json.loads((candidate / "manifest.json").read_bytes())
        if manifest["observed"] != pending["observed"] or manifest["scope"] != "full":
            raise ValueError("candidate scope or date mismatch")
        for key, record in (("baseline", prior), ("current", pending)):
            _check(record["sources"], {s: manifest["sources"][s][key] for s in FILES})
    else:
        from biomount.observatory import inspect_inputs
        stats = inspect_inputs(current, scope="full")
        _check(pending["sources"], stats)
        print("Initial baseline only. Validated rows", {s: stats[s]["rows"] for s in FILES})
    with (root / f"verified-{run}.json").open("x", encoding="utf-8") as ready:
        json.dump(pending, ready, indent=2)


def promote(root, run):
    # The workflow serializes collection and calls this only after successful artifact storage.
    ready = root / f"verified-{_run(run)}.json"
    data = json.loads(ready.read_bytes())
    prior = _head(root)
    if data["run"] != run or data["previous"] != (prior["run"] if prior else ""):
        raise ValueError("cannot replace a different baseline")
    ready.replace(root / "active.json")


# Internal checkpoint of the already validated public projection. Never import
# a SQLite database or unpickle an upstream artifact on a subsequent runner.
REPO = "HERRY423/Biomount"
CHECKPOINT = {"capture.json", *(f"{src}.tsv.gz" for src in FILES)}
MAX_CHECKPOINT = 1024**3


def _save_projection(cursor, path):
    from biomount import local
    with path.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=1) as f:
        for k, v in cursor:
            f.write((k + "\t" + v + "\n").encode())
    return local._hash(path)


def checkpoint(root, run):
    from biomount import observatory as obs
    directory = root / _run(run)
    info = json.loads((directory / "capture.json").read_bytes())
    target = root / "checkpoint"
    target.mkdir(mode=0o700)
    for source in FILES:
        with obs._index() as db:
            meta = obs._load(db, "current", source, directory, "full")
            raw = info["sources"][source]
            if any(meta[k] != raw[k] for k in ("bytes", "sha256")):
                raise ValueError("captured bytes changed before checkpoint")
            cursor = db.execute("SELECT k, v FROM current ORDER BY k")
            raw["rows"] = meta["rows"]
            raw["compressed_sha256"] = _save_projection(cursor, target / f"{source}.tsv.gz")
    (target / "capture.json").write_text(json.dumps(info, indent=2), encoding="utf-8")
    if sum(p.stat().st_size for p in target.iterdir()) > MAX_CHECKPOINT:
        raise ValueError("checkpoint exceeds the size budget")
    return info


def _projection(directory, name, meta):
    from biomount import local, observatory as obs
    path = directory / f"{name}.tsv.gz"
    obs._regular(path)
    stamp = local._stamp(path)
    if local._hash(path) != meta["compressed_sha256"]:
        raise ValueError("corrupt weekly checkpoint")
    previous = ""
    total = count = 0
    with gzip.open(path, "rb") as f:
        while raw := f.readline(1024**2):
            total += len(raw)
            count += 1
            if count > meta["rows"] or total > 16 * 1024**3 or not raw.endswith(b"\n"):
                raise ValueError("oversized projection")
            key, value = raw[:-1].decode().split("\t")
            if key <= previous:
                raise ValueError("unordered projection")
            previous = key
            # Both streams derive from closed canonical projections. Recheck
            # each changed object during candidate verification.
            yield key, value
    if count != meta["rows"] or local._stamp(path) != stamp:
        raise ValueError("weekly checkpoint changed or truncated")


@contextmanager
def _compare_projected(source, baseline, current, scope):
    from biomount import observatory as obs
    info = {"counts": dict.fromkeys(obs.KINDS, 0)}
    streams = []
    for name, directory in (("baseline", baseline), ("current", current)):
        raw = json.loads((directory / "capture.json").read_bytes())["sources"][source]
        obs._coverage(source, scope, raw["rows"])
        info[name] = {k: raw[k] for k in ("sha256", "bytes", "rows")}
        streams.append(_projection(directory, source, raw))
    with closing(streams[0]), closing(streams[1]):
        yield info, obs._diff_rows(*streams, source, info["counts"])


def prepare(root, run, candidate):
    from biomount import observatory as obs
    head = _head(root)
    pending = checkpoint(root, run)
    if pending["run"] != run or pending["previous"] != (head["run"] if head else ""):
        raise ValueError("baseline changed before comparison")
    if not head:
        return {"initial_baseline": True, "rows": {k: v["rows"] for k, v in pending["sources"].items()}}
    result = obs._build(root / head["run"], root / "checkpoint", pending["observed"], candidate,
                        "full", _compare_projected)
    validate(root, run, candidate)
    return result


def _unpack(root, archive, run, expected):
    # Artifact API digest binds the ZIP. The receipt also binds every gzip.
    if archive.stat().st_size > MAX_CHECKPOINT or not re.fullmatch(r"sha256:[a-f0-9]{64}", expected):
        raise ValueError("invalid checkpoint ZIP metadata")
    from biomount import local
    if local._hash(archive) != expected:
        raise ValueError("unexpected checkpoint ZIP digest")
    target = root / _run(run)
    with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory(dir=root) as stage:
        if (len(z.namelist()) != len(CHECKPOINT) or set(z.namelist()) != CHECKPOINT or
                sum(i.file_size for i in z.infolist()) > MAX_CHECKPOINT):
            raise ValueError("invalid checkpoint files")
        for item in z.infolist():
            if (stat.S_IFMT(item.external_attr >> 16) not in (0, stat.S_IFREG) or
                    (item.filename == "capture.json" and item.file_size > 65536)):
                raise ValueError("invalid checkpoint entry")
            with z.open(item) as src, (Path(stage) / item.filename).open("xb") as dest:
                shutil.copyfileobj(src, dest)
        raw = (Path(stage) / "capture.json").read_bytes()
        record = json.loads(raw)
        if record["run"] != run or set(record["sources"]) != set(FILES):
            raise ValueError("checkpoint for a different run")
        Path(stage).rename(target)
    with (root / "active.json").open("xb") as active:
        active.write(raw)


def restore(root):
    """Only consider successful runs of this workflow on the official main branch."""
    def api(path):
        return json.loads(subprocess.check_output(["gh", "api", f"repos/{REPO}/actions/{path}"]))

    data = api("workflows/observatory.yml/runs?branch=main&status=success&per_page=1")
    if data["total_count"] == 0:
        return
    prior, = data["workflow_runs"]
    if (prior["path"] != ".github/workflows/observatory.yml" or prior["event"] not in ("schedule", "workflow_dispatch")
            or prior["head_repository"]["full_name"] != REPO or prior["head_branch"] != "main"
            or prior["status"] != "completed" or prior["conclusion"] != "success"):
        raise ValueError("unexpected observatory run origin")
    run = _run(f'{prior["id"]}-{prior["run_attempt"]}')
    meta, = [item for item in api(f'runs/{prior["id"]}/artifacts')["artifacts"]
             if item["name"] == "checkpoint-" + run]
    if (meta["expired"] or not 0 < meta["size_in_bytes"] <= MAX_CHECKPOINT
            or meta["workflow_run"]["head_sha"] != prior["head_sha"] or meta["workflow_run"]["id"] != prior["id"]):
        raise ValueError("missing or untrusted prior checkpoint")
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        archive = Path(tmp) / "checkpoint.zip"
        with archive.open("xb") as dest:
            subprocess.run(["gh", "api", f'repos/{REPO}/actions/artifacts/{int(meta["id"])}/zip'],
                           check=True, stdout=dest)
        _unpack(root, archive, run, meta["digest"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["capture", "validate", "promote", "restore", "prepare"])
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--run", required=True)
    parser.add_argument("--observed", type=date.fromisoformat)
    parser.add_argument("--candidate", type=Path)
    args = parser.parse_args()
    if not args.root.is_absolute() or not args.root.is_dir():
        parser.error("select an existing absolute directory dedicated to public observations")
    if args.action == "restore":
        restore(args.root)
    elif args.action == "prepare" and args.candidate:
        print(json.dumps(prepare(args.root, args.run, args.candidate), indent=2))
    elif args.action == "capture" and args.observed:
        print(capture(args.root, args.run, args.observed))
    elif args.action == "validate" and args.candidate:
        validate(args.root, args.run, args.candidate)
    elif args.action == "promote":
        promote(args.root, args.run)
    else:
        parser.error("capture requires --observed and validate requires --candidate")
