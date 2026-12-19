"""Do new public snapshots change which notices can be matched?

Separate raw Watch links from application output and PubMed indexing from
publication. All inputs are local. See notice-calendar-plan.json for the design.
"""

import argparse
from collections import Counter, defaultdict
from datetime import date, timedelta
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from . import notice_links as links
from .notice_links import require

HERE = Path(__file__).resolve().parent
PLAN = "6267c567107c2d753b49b356fd5d16277d86ad0b0d9623dee6e5764f83461d7d"
DECEMBER = "088426076bce4ad6f2d6cee1e67697ce8f9ec992bbd899828e312218b4680def"
CAPTURE = "7bfc53e8414cf14bd2c4c6b21af558d563adbeb4e8a1a7e73e0d0084baf0be91"
OBSERVATIONS = HERE / "notice-calendar.json.gz"
DAYS = [date(2026, 10, 16) + timedelta(weeks=w) for w in range(9)] + [date(2026, 12, 17)]
MODES = ("bundled", "weekly")


def read(file, expected):
    with (gzip.open(file, "rb") if file.suffix == ".gz" else file.open("rb")) as stream:
        data = stream.read(4 << 20)
    require(sha256(data).hexdigest() == expected, "source digest changed")
    return json.loads(data)


def protocol():
    plan = read(HERE / "notice-calendar-plan.json", PLAN)
    require(sha256(Path(links.__file__).read_bytes()).hexdigest() == plan["scorer"], "unexpected scorer")
    return plan


def panel(month):
    if month == "12":
        doc = read(HERE / "pubmed-2026-12-17.json.gz", DECEMBER)
        qs, records = doc["queries"], {int(k): r for k, r in doc["records"].items()}
        plan = protocol()
        for pt in plan["types"]:
            require(qs[pt]["term"] == f'"{pt}"[pt] AND ' + plan["query"], "unexpected selection")
    else:
        qs, records = links.load(month)
    first = date(2026, int(month), 1)
    last = DAYS[-1] if month == "12" else first.replace(month=first.month + 1) - timedelta(days=1)
    entry = {}
    for q in qs.values():
        require(len(set(q["ids"])) == len(q["ids"]), "repeated PMID")
        for uid in q["ids"]:
            days = records[uid]["entry"]
            day = date.fromisoformat(days[0].replace("/", "-")) if len(days) == 1 else None
            if day is not None and first <= day <= last:
                entry[uid] = day
    rows, details = {}, {}
    for label, pt, forward, reverse in (
        ("retractions", "Retraction Notice", "Retraction of", "Retraction in"),
        ("errata", "Published Erratum", "Erratum for", "Erratum in"),
    ):
        pairs, stats = links.linked(records, qs[pt]["ids"], forward, reverse)
        eligible = [(n, u) for n, u in pairs if label == "retractions" or not links.retracted(records[u])]
        rows[label] = {(n, u): entry[n] for n, u in eligible if n in entry}
        details[label] = dict(stats, excluded=len(pairs) - len(eligible), bad_dates=len(eligible) - len(rows[label]))
    return records, rows, details


def sample():
    """Represent each pair by the current original aliases and the notice's DOI set."""
    result = {}
    for month in ("10", "11", "12"):
        records, rows, _ = panel(month)
        for (n, u), day in rows["retractions"].items():
            if day > DAYS[0]:
                require((n, u) not in result, "repeated pair across months")
                result[n, u] = (day, set(links.keys(u, records[u])), set(records[n]["doi"]))
    return result


def checked_rows(path, spec):
    digest = sha256()
    seen = set()
    with gzip.open(path, "rb") as rows:
        for line in rows:
            digest.update(line)
            keys, event = json.loads(line)
            require(event["id"] not in seen, "duplicate Watch record")
            seen.add(event["id"])
            yield keys, event
    require(digest.hexdigest() == spec["projection_sha256"] and len(seen) == spec["indexable"],
            "unexpected Watch projection")


def capture(bm, weekly, projections):
    from scripts.radar_inputs import notices

    plan = protocol()
    records, _, _ = panel("12")
    scans = {}
    for mode in MODES:
        expected = plan["catalogs"][mode]
        options = () if mode == "bundled" else ("--shards", weekly, "--expect", expected)
        with TemporaryDirectory() as tmp:
            seen, meta = links.screen(bm, Path(tmp), records, expected, options)
        require(not meta["combined_disagreements"], "alias mismatch")
        # Retain only publication links. Identical identifiers are queried on both runs.
        hits = [[uid, sorted({doi or "" for _, k, doi in seen[uid, "both"] if k == "retraction"})]
                for uid in sorted(records) if any(k == "retraction" for _, k, _ in seen[uid, "both"])]
        scans[mode] = dict(meta=meta, hits=hits)
    require(scans["bundled"]["meta"]["files"] == scans["weekly"]["meta"]["files"], "different documents")
    selected = {alias for _, names, _ in sample().values() for alias in names}
    stamps = read(HERE / "notice_sources.json", plan["snapshots"])
    require([s["day"] for s in stamps] == [s.isoformat() for s in DAYS[:-1]], "different schedule")
    watch = {}
    for i, day in enumerate(DAYS):
        if i < len(stamps):
            file = projections / "notice-series" / (day.isoformat() + ".jsonl.gz")
            rows = checked_rows(file, stamps[i])
        else:
            file = projections / "weekly/1215-retractions.csv.gz"
            require(sha256(file.read_bytes()).hexdigest() == plan["last_watch_projection_gzip"],
                    "unexpected last snapshot")
            rows = notices(file)
        # Raw Watch category only. Mixed histories and temporary removals are adjudicated separately in scans.
        watch[day.isoformat()] = sorted({
            (alias, e["notice"] or "") for keys, e in rows if e["kind"] == "retraction"
            for alias in keys if alias in selected
        })
    return dict(protocol_sha256=PLAN, december_sha256=DECEMBER, scans=scans, watch=watch)


def arrivals(pairs, watch):
    require(sorted(watch) == [d.isoformat() for d in DAYS], "missing capture date")
    active = defaultdict(set)
    for i, day in enumerate(DAYS):
        for item in watch[day.isoformat()]:
            active[tuple(item)].add(i)
    dates = Counter()
    changes = Counter()
    cohorts = defaultdict(list)
    for day, aliases, notices in pairs.values():
        require(DAYS[0] < day <= DAYS[-1], "notice outside the analysis window")
        seen = set()
        for key in aliases:
            for doi in notices:
                seen.update(active.get((key, doi), set()))
        dates[DAYS[min(seen)].isoformat() if seen else "unseen"] += 1
        if seen:
            changes["before_entry"] += DAYS[min(seen)] < day
            changes["absent_at_last"] += len(DAYS) - 1 not in seen
        changes["no_notice_doi"] += not notices
        # Only the nine Fridays give full seven-day and 28-day intervals.
        first = next((i for i, stamp in enumerate(DAYS[:-1]) if day <= stamp), None)
        if first is None:
            changes["after_last_friday"] += 1
            continue
        cohorts[first].append([i in seen for i in range(first, len(DAYS) - 1)])
    progress = {}
    for weeks in (0, 1, 4):
        kept = [v for group in cohorts.values() for v in group if len(v) > weeks]
        progress[str(7 * weeks)] = dict(
            eligible=len(kept), censored=len(pairs) - len(kept), first=sum(x[0] for x in kept),
            later=sum(x[weeks] for x in kept), gained=sum(not x[0] and x[weeks] for x in kept),
            lost=sum(x[0] and not x[weeks] for x in kept),
        )
    return dict(pairs=len(pairs), first_seen=dates, counts=changes, follow_up_days=progress,
                by_first_friday={DAYS[i].isoformat(): [sum(v[j] for v in group) for j in range(len(group[0]))]
                                 for i, group in sorted(cohorts.items())},
                cohort_sizes={DAYS[i].isoformat(): len(group) for i, group in sorted(cohorts.items())})


def outcome(notices, signals):
    if not signals:
        return "missed"
    if not notices:
        return "unverifiable"
    return "exact" if signals.intersection(notices) else "other"


def partition(records, pairs, scans):
    """Pair every difference before weighting by distinct notices."""
    bins = {m: Counter() for m in MODES}
    effects = defaultdict(list)
    movements = []
    also_linked = Counter()
    for n, u in sorted(pairs["retractions"]):
        flags = []
        for m in MODES:
            signals = scans[m].get(u, set())
            result = outcome(records[n]["doi"], signals)
            exact = result == "exact"
            flags.append(int(exact))
            bins[m][result] += 1
            if not exact and signals:
                # A single original can have multiple confirmed notices.
                # A cue matching another notice does not satisfy this pair.
                also_linked[m] += any(
                    tag == "Retraction in" and v in records and ["Retraction of", u] in records[v]["links"]
                    and signals.intersection(records[v]["doi"])
                    for tag, v in records[u]["links"]
                )
        delta = flags[1] - flags[0]
        effects[n].append(delta)
        if delta:
            movements.append([n, u, delta])
    rows = list(effects.values())
    count = sum(map(len, rows))
    return dict(
        pairs=count, notices=len(effects),
        notice_doi=sum(bool(records[n]["doi"]) for n, _ in pairs["retractions"]),
        outcomes=bins, gained=sum(d > 0 for _, _, d in movements), lost=sum(d < 0 for _, _, d in movements),
        changes=movements, largest_notice=max(map(len, rows), default=0), matches_another_notice=also_linked,
        pair_difference=sum(map(sum, rows)) / count if rows else None,
        equal_notice_difference=sum(sum(v) / len(v) for v in rows) / len(rows) if rows else None,
        controls=len(pairs["errata"]),
        control_flags={m: sum(bool(scans[m].get(u)) for _, u in pairs["errata"]) for m in MODES},
    )


def summarize(data):
    plan = protocol()
    require(data["protocol_sha256"] == PLAN and data["december_sha256"] == DECEMBER, "unexpected trial")
    records, pairs, details = panel("12")
    parts, scans, meta = {}, {}, {}
    for k, result in data["scans"].items():
        meta[k] = result["meta"]
        require(meta[k]["catalog"] == plan["catalogs"][k] and not meta[k]["combined_disagreements"],
                "unexpected release or mixed query")
        scans[k] = {uid: set(dois) for uid, dois in result["hits"]}
        require(len(scans[k]) == len(result["hits"]) and scans[k].keys() <= records.keys(), "invalid scan")
    require(meta["bundled"]["files"] == meta["weekly"]["files"], "unpaired input")
    for span in plan["partition"]:
        start, end = map(date.fromisoformat, span.split("/"))
        group = {k: [pair for pair, d in rows.items() if start <= d <= end] for k, rows in pairs.items()}
        parts[span] = partition(records, group, scans)
    for label, name in (("retractions", "pairs"), ("errata", "controls")):
        require(sum(r[name] for r in parts.values()) == len(pairs[label]), "incorrect time partition")
    return dict(
        plan_sha256=PLAN, december_sha256=DECEMBER, observations_sha256=CAPTURE,
        december_links=details, december=parts, screens=meta, watch=arrivals(sample(), data["watch"]),
        scope="Retrospective metadata only. Raw Watch counts include records the client may flag for history "
              "review. All notice relationships use present-day PubMed identifiers.",
    )


def table(data):
    """Keep every original-notice pair, even when the original has another correct notice."""
    records, pairs, _ = panel("12")
    signals = {k: {uid: set(dois) for uid, dois in v["hits"]} for k, v in data["scans"].items()}
    rows = ["entry_date\tnotice_pmid\toriginal_pmid\tnotice_doi\toriginal_doi\tbundled\tweekly"]
    for day, n, u in sorted((day, *pair) for pair, day in pairs["retractions"].items()):
        notices, articles = records[n]["doi"], records[u]["doi"]
        require(all(doi.startswith("10.") and doi.isprintable() for doi in notices + articles),
                "unexpected DOI format")
        scores = [outcome(notices, signals[k].get(u, set())) for k in MODES]
        rows.append("\t".join([day.isoformat(), str(n), str(u), "|".join(notices), "|".join(articles), *scores]))
    return ("\n".join(rows) + "\n").encode("utf-8")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--bm", type=Path, help="installed program with PyArrow")
    cli.add_argument("--weekly", type=Path, help="reviewed weekly radar catalog")
    cli.add_argument("--projections", type=Path, help="directory with notice-series and weekly projections")
    cli.add_argument("--tsv", type=Path, help="write every December retraction pair to a new file")
    args = cli.parse_args()
    selected = (args.bm, args.weekly, args.projections)
    if any(selected) and not all(selected):
        cli.error("supply all three paths to reconstruct the captures")
    data = read(OBSERVATIONS, CAPTURE)
    if args.bm:
        fresh = capture(*(p.resolve(strict=True) for p in selected))
        require(json.loads(json.dumps(fresh)) == data, "repeated captures disagree")
    result = summarize(data)
    if args.tsv:
        rows = table(data)
        with args.tsv.open("xb") as stream:
            stream.write(rows)
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
