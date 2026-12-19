"""Freeze Crossref notice metadata for local shard builds. Only the explicit CLI contacts Crossref."""

from collections import Counter, defaultdict
from datetime import date, timedelta
import gzip
from hashlib import sha256
import json
from pathlib import Path

from biomount.observatory_sources import DOI

OBSERVED = "2026-12-18"
FIRST = "2025-01-01"
PROJECTED = Path(__file__).with_name("crossref-publisher-20261218.jsonl.gz")
SHA = "ba4e17be86d2ee0c59dad836eabe2f8d7b6596312c0aba6413455d6b0437c314"
URL = "https://api.crossref.org/works"


def queries():
    first = date.fromisoformat(FIRST)
    end = date.fromisoformat(OBSERVED)
    while first <= end:
        last = min((first + timedelta(days=32)).replace(day=1) - timedelta(days=1), end)
        yield first.isoformat()[:7], {
            "select": "DOI,update-to,published",
            "filter": f"update-type:retraction,from-pub-date:{first},until-pub-date:{last}",
            "rows": 1000,
        }
        first = last + timedelta(days=1)


def _fetch(query):
    from time import sleep
    from urllib.error import HTTPError
    from urllib.parse import urlencode
    from urllib.request import Request, urlopen
    records = {}
    cursor, total = "*", None
    while True:
        url = URL + "?" + urlencode(dict(query, cursor=cursor))
        req = Request(url, headers={"User-Agent": "Biomount (https://github.com/HERRY423/Biomount)",
                                    "Accept": "application/json"})
        sleep(2)
        for attempt in range(4):
            try:
                with urlopen(req, timeout=60) as response:
                    if response.status != 200 or response.url != url:
                        raise ValueError("unexpected Crossref endpoint")
                    raw = response.read((32 << 20) + 1)
                    if len(raw) > 32 << 20:
                        raise ValueError("oversized Crossref response")
                    data = json.loads(raw)["message"]
                break
            except HTTPError as exc:
                if attempt == 3 or exc.code not in (429, 502, 503, 504):
                    raise
                delay = exc.headers.get("Retry-After", "0")
                if not delay.isdecimal() or int(delay) > 300:
                    raise
                sleep(max(10 * 2**attempt, int(delay)))
        if total is None:
            total = data["total-results"]
        if not (0 < total <= 12000 and data["total-results"] == total and data["items"]):
            raise ValueError("incomplete Crossref page")
        for work in data["items"]:
            notice = work["DOI"].lower()
            if notice in records:
                raise ValueError("duplicate Crossref work")
            records[notice] = work
        if len(records) == total:
            return [records[k] for k in sorted(records)]
        if len(records) > total or cursor == data["next-cursor"]:
            raise ValueError("inconsistent Crossref cursor")
        cursor = data["next-cursor"]


def project(fetch):
    """Canonical projection of all pages, including self-links and other update types."""
    seen = set()
    for month, query in queries():
        for work in fetch(query):
            notice = work["DOI"].lower()
            if notice in seen:
                raise ValueError("nonunique Crossref work")
            seen.add(notice)
            updates = sorted([u["source"], u["type"], u["DOI"].lower(), u["updated"]["date-parts"][0]]
                             for u in work["update-to"])
            record = [month, notice, work["published"]["date-parts"][0], updates]
            yield (json.dumps(record, separators=(",", ":")) + "\n").encode()


def selected(rows, stats):
    """One explicit publisher retraction and one exact date per original-notice pair."""
    for _, notice, _, updates in rows:
        stats["works"] += 1
        links = defaultdict(set)
        for source, kind, original, parts in updates:
            if source != "publisher":
                continue
            stats["publisher_updates"] += 1
            if notice == original:
                stats["self_links"] += 1
                continue
            links[original].add((kind, tuple(parts)))
        for original, values in sorted(links.items()):
            if not any(k == "retraction" for k, _ in values):
                stats["other_pairs"] += 1
                continue
            if len(values) != 1:
                stats["ambiguous"] += 1
                continue
            (_, parts), = values
            try:
                stamp = date(*parts).isoformat()
            except (ValueError, TypeError, OverflowError):
                stats["invalid_date"] += 1
                continue
            if stamp > OBSERVED or not (DOI.fullmatch(notice) and DOI.fullmatch(original)):
                stats["outside_scope"] += 1
                continue
            stats["accepted"] += 1
            yield (original, notice), stamp


def links():
    with gzip.open(PROJECTED) as f:
        raw = f.read(16 << 20)
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("publisher update projection differs")
    stats = Counter()
    pairs = dict(selected(map(json.loads, raw.splitlines()), stats))
    if len(pairs) != stats["accepted"] or not pairs:
        raise ValueError("duplicate or absent publisher pairs")
    return pairs, stats


def enrich(events, pairs, stats, identifiers=None, directions=None):
    """Keep the Retraction Watch ID where the two sources have the same pair."""
    from scripts.publisher_directions import reason

    pending = dict(pairs)
    ids = identifiers or {}
    issued = {notice for _, notice in pairs}
    reversed_pairs = {(n, o) for o, n in pairs if (n, o) in pairs}
    reverse = {p: d for d, p in ids.items()}
    if len(ids) != len(reverse):
        raise ValueError("ambiguous publisher identifiers")
    excluded, indexed = set(), set()
    for keys, event in events:
        if event["source"] == "retractions":
            doi = next((k[4:] for k in keys if k.startswith("doi:")), None)
            pmid = next((k[5:] for k in keys if k.startswith("PMID:")), None)
            if doi and pmid:
                if doi in ids and ids[doi] != pmid:
                    excluded.add(doi)
                if pmid in reverse and reverse[pmid] != doi:
                    excluded.add(reverse[pmid])
            if pmid in reverse:
                indexed.add((pmid, event.get("notice")))
            notice = event.get("notice")
            if notice and doi and notice != doi:
                issued.add(notice)
                if (notice, doi) in pairs:
                    reversed_pairs.add((notice, doi))
            if pending.pop((doi, event.get("notice")), None):
                stats["already_listed"] += 1
        yield keys, event

    def identifier(original, notice):
        pmid = ids.get(original)
        if pmid and (original in excluded or (pmid, notice) in indexed):
            stats["pmid_withheld"] += 1
            return None
        return pmid

    # One announcement can identify hundreds of papers. Retain every key
    # while counting one record and one finding per notice on the same line.
    targets, dates = defaultdict(list), {}
    for (original, notice), stamp in sorted(pending.items()):
        if dates.setdefault(notice, stamp) != stamp:
            raise ValueError("conflicting dates for one publisher retraction notice")
        if directions is not None:
            veto = reason((original, notice), directions, issued, reversed_pairs)
            if veto:
                # Crossref links can point backwards. Retain the deposited
                # direction for inspection without guessing either work's status.
                record = dict(source="retractions", origin="crossref-publisher",
                              kind="notice_direction", id=f"pair:{notice} {original}",
                              date=stamp, notice=None, reason=veto,
                              record_doi=notice, target_doi=original)
                stats["review_pairs"] += 1
                stats[veto] += 1
                yield ["doi:" + original, "doi:" + notice], record
                if pmid := identifier(original, notice):
                    stats["review_pmids"] += 1
                    yield ["PMID:" + pmid], dict(record, via="pmc-identifiers", target_pmid=pmid)
                continue
        targets[notice].append("doi:" + original)
    stats.update(added_links=sum(map(len, targets.values())), added_notices=len(targets))
    for notice, keys in sorted(targets.items()):
        record = dict(source="retractions", origin="crossref-publisher", id="doi:" + notice,
                      kind="retraction", notice=notice, date=dates[notice])
        yield keys, record
        for key in keys:
            original = key[4:]
            pmid = identifier(original, notice)
            if not pmid:
                continue
            stats["pmid_links"] += 1
            yield ["PMID:" + pmid], dict(record, via="pmc-identifiers", original_doi=original,
                                          original_pmid=pmid)


def include(events, observed, inputs, coverage):
    """Use the frozen supplement only on or after its capture date. Keep older archives reproducible."""
    if observed < OBSERVED:
        return events
    from scripts import pmc_identifiers as pmc, publisher_directions as guard
    pairs, stats = links()
    inputs["publisher_updates"] = dict(url=URL, observed=OBSERVED, published_from=FIRST, sha256=SHA,
                                       projection=PROJECTED.name, identifiers=dict(
                                           url=pmc.URL, archive_sha256=pmc.ARCHIVE, sha256=pmc.SHA))
    inputs["publisher_updates"]["directions"] = dict(url=URL, rule=guard.RULE,
                                                     sha256=guard.SHA, projection=guard.PROJECTED.name)
    coverage["retractions"]["scope"] += (f" Publisher links by DOI and unique PMC identifier matches, "
                                          f"frozen {OBSERVED}. Unclear direction requires review of both DOIs.")
    coverage["retractions"]["publisher"] = stats
    return enrich(events, pairs, stats, pmc.verified(), guard.verified(pairs))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new .jsonl.gz file for independent review")
    args = parser.parse_args()
    rows = b"".join(project(_fetch))
    with args.out.open("xb") as dest, gzip.GzipFile(filename="", fileobj=dest, mode="wb", mtime=0) as gz:
        gz.write(rows)
    print(json.dumps({"sha256": sha256(rows).hexdigest(), "matches": sha256(rows).hexdigest() == SHA}))
