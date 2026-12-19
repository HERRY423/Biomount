"""Use Crossref headings to withhold ambiguous publisher links. Never infer a status from a title."""

import gzip
from hashlib import sha256
import html
from pathlib import Path
import re
import unicodedata

from scripts import publisher_updates as publisher

PROJECTED = Path(__file__).with_name("publisher-directions-20261218.tsv.gz")
SHA = "1134c9f28ffb12ec543fa90251c4ab59a20c46d1ca82544325bbf5cb0705f3c4"
RULE = "publisher-direction-v1"
MARKERS = {"notice", "marked", "embedded", "other", "correction", "missing", "unavailable"}


def heading(work):
    """Retain only a marker, discarding the bibliographic text."""
    title = (work.get("title") or [""])[0]
    plain = html.unescape(re.sub(r"<[^>]*>", " ", title))
    words = " ".join(re.findall(r"\w+", unicodedata.normalize("NFKC", plain).casefold()))
    if not words:
        return "missing"
    if re.match(r"^(?:editorial |partial |article |publisher |joint |editor |formal )?"
                r"(?:notice (?:of |for |on |to )?)?(?:retractions?|withdrawal)\b", words):
        return "notice"
    if re.match(r"^(?:withdrawn|retracted|retractado|retratado|retractionwithdrawal)\b", words):
        return "marked"
    if re.search(r"\b(?:retractions?|withdrawal|retractionnotice)\b", words):
        return "embedded"
    if re.match(r"^(?:erratum|correction|corrigendum)\b", words):
        return "correction"
    return "other"


def encode(pairs, records, targets):
    rows = []
    for original, notice in sorted(pairs):
        marker = targets.get(original, "unavailable")
        if original in records and marker != records[original]:
            raise ValueError("inconsistent heading across Crossref queries")
        rows.append(f"{original}\t{notice}\t{marker}\t{records[notice]}\n")
    return "".join(rows).encode()


def project(fetch):
    """Recreate the projection from public works metadata. Refuse a changing set of links."""
    records = {}

    def sources(query):
        rows = fetch(dict(query, select=query["select"] + ",created,title"))
        for row in rows:
            records[row["DOI"].lower()] = heading(row)
        return rows

    if sha256(b"".join(publisher.project(sources))).hexdigest() != publisher.SHA:
        raise ValueError("Crossref updates have changed since this release")
    pairs, _ = publisher.links()
    keys = sorted({d for d, _ in pairs})
    targets = {}
    for i in range(0, len(keys), 64):
        batch = keys[i:i + 64]
        query = dict(select="DOI,title,created", filter=",".join("doi:" + d for d in batch), rows=len(batch))
        for row in fetch(query):
            doi = row["DOI"].lower()
            if doi not in batch or doi in targets:
                raise ValueError("unexpected Crossref work identifier")
            targets[doi] = heading(row)
    return encode(pairs, records, targets)


def verified(pairs):
    with gzip.open(PROJECTED) as f:
        raw = f.read(3 << 20)
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("publisher direction projection differs")
    rows = [line.split("\t") for line in raw.decode().splitlines()]
    markers = {(o, n): (a, b) for o, n, a, b in rows}
    if (len(markers) != len(rows) or set(markers) != set(pairs)
            or any(a not in MARKERS or b not in MARKERS for a, b in markers.values())):
        raise ValueError("wrong publisher direction population")
    return markers


def reason(pair, markers, updates, reversed_pairs):
    """A veto can only turn an existing link into a review of two unidentified roles."""
    original, _ = pair
    target, record = markers[pair]
    if pair in reversed_pairs:
        return "opposing_links"
    if original in updates or target == "notice":
        return "notice_as_target"
    if record not in ("notice", "marked", "embedded") or target in ("missing", "unavailable"):
        return "unclear_heading"
    return None


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new .tsv.gz file for independent review")
    args = parser.parse_args()
    result = project(publisher._fetch)
    with args.out.open("xb") as dest, gzip.GzipFile(filename="", fileobj=dest, mode="wb", mtime=0) as gz:
        gz.write(result)
    observed = sha256(result).hexdigest()
    print(observed, "matches" if observed == SHA else "differs")
