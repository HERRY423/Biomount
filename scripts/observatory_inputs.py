"""Weekly public inputs only. No project configuration, caller-supplied URLs or publication."""

import argparse
import base64
from datetime import date
from email.utils import parsedate_to_datetime
import hashlib
import json
from pathlib import Path
import re
import tempfile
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


def _open(url, method="GET"):
    request = Request(url, method=method, headers={"Accept-Encoding": "identity"})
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
        "clinvar": _download(directory / FILES["clinvar"], url, 20 << 30, md5=md5),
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["capture", "validate", "promote"])
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--run", required=True)
    parser.add_argument("--observed", type=date.fromisoformat)
    parser.add_argument("--candidate", type=Path)
    args = parser.parse_args()
    if not args.root.is_absolute() or not args.root.is_dir():
        parser.error("select an existing absolute directory dedicated to public observations")
    if args.action == "capture" and args.observed:
        print(capture(args.root, args.run, args.observed))
    elif args.action == "validate" and args.candidate:
        validate(args.root, args.run, args.candidate)
    elif args.action == "promote":
        promote(args.root, args.run)
    else:
        parser.error("capture requires --observed and validate requires --candidate")
