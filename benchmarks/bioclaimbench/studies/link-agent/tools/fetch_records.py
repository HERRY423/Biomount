"""Optional HTTPS acquisition for the verified list of public PMIDs. Never invoked by offline replay."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic, sleep
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
SERVICES = {
    "pub": "https://www.ncbi.nlm.nih.gov/research/pubtator3-api",
    "europe": "https://www.ebi.ac.uk/europepmc/webservices/rest",
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def urls(pmid):
    require(type(pmid) is int and 0 < pmid < 10**12, "invalid PMID")
    return {
        "pub": f"/publications/export/biocjson?pmids={pmid}",
        "europe": f"/search?query=EXT_ID%3A{pmid}+AND+SRC%3AMED&format=json&cursorMark=*&pageSize=1",
    }


def inputs():
    raw = (ROOT / "protocol/pmids.json").read_bytes()
    require(
        sha256(raw).hexdigest() == "6b495df5413c9b85e3ba618a8922e2306066266f64e09609814d63674b977e33",
        "unapproved identifiers",
    )
    q = json.loads(raw)
    ids = [r[side] for r in q for side in "AB"]
    require(len(set(ids)) == len(ids) == 160, "different source count")
    return q, ids


def acquire(folder):
    _, ids = inputs()
    folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    start = monotonic()
    last, results = {}, {}
    for pmid in sorted(ids):
        info = results[str(pmid)] = {}
        for source, path in urls(pmid).items():
            out = folder / f"{pmid}-{source}.json"
            if out.exists():
                raw = out.read_bytes()
            else:
                raw = b""
                code = 0
                for attempt in range(4):
                    due = last.get(source, 0) + 0.62 - monotonic()
                    if due > 0:
                        sleep(due)
                    last[source] = monotonic()
                    request = Request(
                        SERVICES[source] + path,
                        headers={
                            "Accept": "application/json",
                            "User-Agent": "BiomountPublicMetadataAudit/1.0",
                        },
                    )
                    try:
                        with urlopen(request, timeout=35) as r:
                            code = r.status
                            require(
                                code == 200 and r.geturl().startswith(SERVICES[source]),
                                "unexpected host or response",
                            )
                            candidate = r.read(4 << 20)
                            require(not r.read(1), "oversized response")
                        require(isinstance(json.loads(candidate), dict), "expected service object")
                        raw = candidate
                        out.write_bytes(raw)
                        break
                    except HTTPError as e:
                        code = e.code
                        if code in (400, 404, 410):
                            break
                    except (OSError, URLError, UnicodeError, json.JSONDecodeError):
                        code = 0
                    if attempt < 3:
                        sleep(2**attempt)
                if not raw:
                    info[source] = dict(failed=True, status=code)
                    continue
            info[source] = dict(bytes=len(raw), sha256=sha256(raw).hexdigest())
        print(
            len(results),
            "of",
            len(ids),
            sum("failed" in s for s in info.values()),
            "failed responses, elapsed",
            round(monotonic() - start, 1),
            flush=True,
        )
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch-public", action="store_true", required=True)
    p.add_argument("folder", type=Path, help="private temporary folder, outside the evidence bundle")
    a = p.parse_args()
    values = acquire(a.folder)
    (a.folder / "sources.json").write_text(json.dumps(values, sort_keys=True, indent=2) + "\n")
