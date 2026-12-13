"""Fetch only explicitly selected public ClinVar TSV months from the bundled NCBI catalog."""

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path
import re
import sys
import tempfile
from urllib.request import HTTPRedirectHandler, Request, build_opener
import zlib

CATALOG = Path(__file__).with_name("catalog.json")
BASE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/"


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def _open(url):
    req = Request(url, headers={"Accept-Encoding": "identity"})
    return build_opener(_NoRedirect()).open(req, timeout=180)


def select(catalog, month):
    if not re.fullmatch(r"[0-9]{4}-(?:0[1-9]|1[0-2])", month) or month not in catalog:
        raise ValueError("month must be listed in catalog.json")
    item = catalog[month]
    # Never treat a catalog string as an arbitrary download URL or local path.
    filename = f"variant_summary_{month}.txt.gz"
    archive = BASE + (month[:4] + "/" if month < "2025-01" else "")
    if (item["archive"] != archive or item["name"] != filename or item["url"] != archive + filename
            or type(item["bytes"]) is not int or not 0 < item["bytes"] <= 1 << 30
            or not re.fullmatch("[a-f0-9]{64}", item["sha256"])):
        raise ValueError("unexpected ClinVar archive metadata")
    datetime.strptime(item["released"], "%Y-%m-%d %H:%M:%S")
    return item


def _fetch(item, folder):
    path = folder / item["name"]
    sha = hashlib.sha256()
    md5 = hashlib.md5(usedforsecurity=False)
    size = 0
    with _open(item["url"]) as response, path.open("xb") as out:
        if (response.status != 200 or response.geturl() != item["url"]
                or response.headers.get("Content-Encoding", "identity") != "identity"
                or int(response.headers.get("Content-Length", item["bytes"])) != item["bytes"]):
            raise ValueError("expected a complete, unredirected ClinVar file")
        while block := response.read(1 << 20):
            size += len(block)
            if size > item["bytes"]:
                raise ValueError("download exceeds catalog size")
            sha.update(block)
            md5.update(block)
            out.write(block)
        modified = response.headers.get("Last-Modified")
    if size != item["bytes"] or item["sha256"] != sha.hexdigest():
        raise ValueError("ClinVar byte count or digest mismatch")
    downloaded = datetime.now(timezone.utc).isoformat()

    # Read through the trailer. The old files do not all contain VariationID.
    raw, count, tail = hashlib.sha256(), 0, b""
    with gzip.open(path, "rb") as stream:
        header = stream.readline(65536)
        fields = header.decode("utf-8-sig").rstrip("\r\n").split("\t")
        if not header.endswith(b"\n") or not {"#AlleleID", "ClinicalSignificance", "ReviewStatus"} <= set(fields):
            raise ValueError("unrecognized ClinVar header")
        raw.update(header)
        while block := stream.read(1 << 20):
            raw.update(block)
            count += block.count(b"\n")
            tail = block[-1:]
    count += int(bool(tail) and tail != b"\n")
    if not count:
        raise ValueError("unexpected ClinVar record count")
    return {**item, "rows": count, "fields": fields, "sha256": sha.hexdigest(), "md5": md5.hexdigest(),
            "downloaded_utc": downloaded, "uncompressed_sha256": raw.hexdigest(),
            "verification": "directory size, pinned compressed SHA-256, gzip CRC/ISIZE",
            "last_modified": modified, "verified_utc": datetime.now(timezone.utc).isoformat()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--month", action="append", required=True, help="YYYY-MM, repeat for additional months")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args(argv)
    try:
        if (os.environ.get("BIOMOUNT_MODE", "open").strip().lower() != "open"
                or os.environ.get("BIOMOUNT_PRIVACY", "online").strip().lower() not in ("online", "false", "0")):
            raise ValueError("public downloads disabled by privacy mode")
        if len(set(args.month)) != len(args.month):
            raise ValueError("duplicate month")
        catalog = json.loads(CATALOG.read_bytes())
        selected = [select(catalog, month) for month in args.month]
        out = args.out
        if out.exists() or out.is_symlink():
            raise ValueError("choose a new download directory")
        out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            stage = Path(tmp) / "verified"
            stage.mkdir(mode=0o700)
            results = []
            for item in selected:
                record = _fetch(item, stage)
                (stage / (item["name"] + ".json")).write_bytes((json.dumps(record, indent=2) + "\n").encode())
                results.append({k: record[k] for k in ("name", "released", "bytes", "rows", "sha256")})
            stage.rename(out)
        print(json.dumps(results, indent=2))
        return 0
    except (OSError, EOFError, ValueError, TypeError, KeyError, HTTPException, zlib.error) as exc:
        print(f"ClinVar fetch failed: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
