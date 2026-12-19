"""Cross-check reciprocal PubMed notice links against Radar and paper/live-shield offline."""

import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


PANELS = {
    "02": "90c33e116870e58224726949dac8fe3f1d26fb5d820947ed18b8ed6be67e014d",
    "03": "ae585ba69813543a515797daf85960706be7e0feff5db15120f75ef56089bcfa",
    "05": "8d99760a67750a9bac8c7a3838ac0df62be55581efc79679a0d44ed7ee0a7272",
    "07": "1e9205c75a652dd772ee7188731b5815ed8e1c87a582b3a3dd2d5110de558419",
    "10": "4c2eb621d884bab1353781216c989797d7a770ba363bce29b092cc0e70a8709a",
    "11": "bc39ff18489b0c745deb3096cec6584f8a9eda7809599c623cf757d3bb3a6f5a",
}
BASELINE = "c8e4b6e2d0b2c79e1ff6e2a46e29c6f5f17e740c7ad4dd86211cbd01c7524e6b"
DOI_ONLY = "fb870bb0a29baf6eebd5139df7f479ab391cde0bf1f6d863a5e12df203c17ceb"
MAPPED = "1de0bb79478c52afdbca9c4f09eb37094c9d143060afd86d9e9eba4a3c205aae"
REVIEWED = "79062d6e7300cc1c3ce311f68fad324f5453cf7a5d99faaf0c41ab946a82b919"
CATALOG = "21dcd7be522da8e29e1d21d906d1ce4d3740d86ac288546a2cc16540605db715"
CROSSREF = "4183a06a5da34ebddd7ecd08cdab1013c9c9ca015014aedcde6d3972b9d29840"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(month):
    expected = PANELS[month]
    with gzip.open(Path(__file__).with_name("pubmed-2026-" + month + ".json.gz")) as stream:
        raw = stream.read(1 << 20)
    require(sha256(raw).hexdigest() == expected, "wrong PubMed projection")
    doc = json.loads(raw)
    return doc["queries"], {int(k): v for k, v in doc["records"].items()}


def linked(records, ids, forward, reverse):
    links = [(n, u) for n in ids for kind, u in records[n]["links"] if kind == forward]
    identified = {(n, u) for n, u in links if u}
    pairs = sorted((n, u) for n, u in identified if [reverse, n] in records[u]["links"])
    return pairs, dict(
        notices=len(ids),
        forward=len(links),
        missing_pmid=sum(not u for _, u in links),
        identified_unique=len(identified),
        reciprocal=len(pairs),
        nonreciprocal=len(identified) - len(pairs),
        originals=len({u for _, u in pairs}),
    )


def retracted(record):
    return any("retract" in t.lower() for t in record["pt"] + [k for k, _ in record["links"]])


def keys(uid, record):
    return ["PMID:" + str(uid), *("doi:" + d for d in record["doi"])]


def documents(folder, records):
    labels, fields, combined = {}, [], []
    for uid, record in sorted(records.items()):
        aliases = keys(uid, record)
        for key in aliases:
            tag, value = key.split(":", 1)
            fields.append("@article{ref%d,%s={%s}}" % (len(fields), tag.lower(), value))
            labels[1, len(fields)] = uid, tag.lower()
        combined.append(" | ".join(aliases))
        labels[2, len(combined)] = uid, "both"
    files = []
    for name, lines in (("fields.bib", fields), ("paired.qmd", combined)):
        f = folder / name
        f.write_bytes(("\n".join(lines) + "\n").encode())
        files.append(f)
    return labels, files


def screen(bm, folder, records, expected, options=()):
    labels, files = documents(folder, records)
    exe = shutil.which(str(bm))
    require(exe, "missing bm command")

    def command(*args):
        raw = subprocess.check_output([exe, "--mode", "offline", *args], timeout=180)
        return json.loads(raw)

    result = command("radar", *files, *options, "--limit", "100000", "--json")
    digest = result["release"]["manifest_sha256"]
    require(not result["omitted"] and digest == expected, "wrong catalog or truncated screen")
    pack = command("pack", "run", "paper/live-shield", *files, *options, "--set", "limit=100000")
    require(pack["result"] == dict(result, status="supported"), "pack and radar disagree")
    seen = defaultdict(set)
    for row in result["findings"]:
        if row["source"] == "retractions":
            key = labels[row["file"], row["line"]]
            value = row["id"], row["kind"], row["notice"]
            if row["kind"] == "temporary_removal":
                require(
                    row["id"].isdigit() and row.get("temporary_removal") is True
                    and row.get("reported_kind") == "retraction",
                    "missing Watch category for a temporary removal",
                )
            require(value not in seen[key], "duplicate notice on one line")
            seen[key].add(value)
    inconsistent = [uid for uid in records if seen[uid, "pmid"] | seen[uid, "doi"] != seen[uid, "both"]]
    return seen, dict(
        catalog=digest,
        lines=len(labels),
        pack_receipt=pack["receipt_sha256"],
        files=[item["decoded_sha256"] for item in result["inputs"]],
        combined_disagreements=inconsistent,
    )


def compare_source(path, records, seen, expected=CROSSREF):
    """Independent join against identifier projections of the public CSV."""
    aliases = defaultdict(list)
    checksum = sha256()
    with gzip.open(path) as stream:
        for row in stream:
            checksum.update(row)
            names, event = json.loads(row)
            for name in names:
                aliases[name].append((event["id"], event["kind"], event["notice"]))
    require(checksum.hexdigest() == expected, "wrong notice projection")
    mismatches = []
    for uid, record in sorted(records.items()):
        for name in keys(uid, record):
            findings = set(aliases[name])
            if {"retraction", "reinstatement"} <= {kind for _, kind, _ in findings}:
                findings = {(n, "notice_history", doi) for n, _, doi in findings}
            actual = seen[uid, name.split(":", 1)[0].lower()]
            # Compare the underlying Watch category here only. The scorer
            # below counts a temporary-removal warning as no retraction cue.
            source = {(n, "retraction" if k == "temporary_removal" else k, doi)
                      for n, k, doi in actual if n.isdigit()}
            if source != findings:
                mismatches.append(name)
    return mismatches


def score(records, pairs, seen):
    def cue(uid, field):
        return any(kind == "retraction" for _, kind, _ in seen[uid, field])

    missing, wrong, exact = [], [], []
    for n, u in pairs:
        if not cue(u, "both"):
            missing.append([n, u])
        elif any(kind == "retraction" and d in records[n]["doi"] for _, kind, d in seen[u, "both"]):
            exact.append([n, u])
        elif records[n]["doi"]:
            wrong.append([n, u])
    return dict(
        pairs=len(pairs),
        with_notice_doi=sum(bool(records[n]["doi"]) for n, _ in pairs),
        with_original_doi=sum(bool(records[u]["doi"]) for _, u in pairs),
        by_pmid=sum(cue(u, "pmid") for _, u in pairs),
        by_doi=sum(cue(u, "doi") for _, u in pairs),
        combined=len(pairs) - len(missing),
        mixed=sum(any(k == "notice_history" for _, k, _ in seen[u, "both"]) for _, u in pairs),
        notice_itself=sum(cue(n, "both") for n in {n for n, _ in pairs}),
        exact_notice=len(exact),
        exact_notice_ids=len({n for n, _ in exact}),
        exact_pairs_sha256=sha256(json.dumps(exact, separators=(",", ":")).encode()).hexdigest(),
        different_or_unavailable=wrong,
        missed=missing,
    )


def outcomes(records, pairs, observed):
    """Score the same source pairs three ways. No DOI on the notice means no exact credit."""
    rows = {}
    for notice, original in pairs:
        row = {}
        for field in ("doi", "pmid", "both"):
            hits = {d for _, k, d in observed[original, field] if k == "retraction"}
            if hits & set(records[notice]["doi"]):
                row[field] = "exact"
            elif hits:
                row[field] = "other" if records[notice]["doi"] else "unverifiable"
            else:
                row[field] = "missed"
        rows[notice, original] = row
    return rows


def audit(bm, folder, projection=None, *, month="10", expected=CATALOG, options=(), witnesses=None):
    queries, records = load(month)
    r = queries["Retraction Notice"]["ids"]
    e = queries["Published Erratum"]["ids"]
    positive, r_stats = linked(records, r, "Retraction of", "Retraction in")
    control, e_stats = linked(records, e, "Erratum for", "Erratum in")
    eligible = [(n, u) for n, u in control if not retracted(records[u])]
    observed, screen_stats = screen(bm, folder, records, expected, options)
    if witnesses is not None:
        witnesses.update(outcomes(records, positive, observed))
    if projection:
        require(
            expected in (BASELINE, DOI_ONLY, MAPPED, REVIEWED, CATALOG),
            "need the December 11 Retraction Watch catalog",
        )
        screen_stats["watch_mismatches"] = compare_source(projection, records, observed)
    flags = [[n, u] for n, u in eligible if any(k == "retraction" for _, k, _ in observed[u, "both"])]
    notices = set(r) | set(e)
    for kind, field in (("notice_direction", "direction_reviews"), ("temporary_removal", "temporary_reviews")):
        affected = {u for u in records if any(k == kind for _, k, _ in observed[u, "both"])}
        if not affected:
            continue
        screen_stats[field] = dict(
            records=sorted(affected),
            notices=sorted(notices & affected),
            originals=[[n, u] for n, u in positive if u in affected],
            controls=[[n, u] for n, u in eligible if u in affected],
        )
    roles = {"10": "development", "07": "confirmation", "05": "direction_confirmation", "02": "final_confirmation"}
    return dict(
        panel_sha256=PANELS[month],
        identifiers=len(records),
        overlap=len(set(r) & set(e)),
        month="2026-" + month,
        role=roles.get(month, "held_out"),
        links=dict(retractions=r_stats, errata=e_stats),
        screen=screen_stats,
        original=score(records, positive, observed),
        control=dict(eligible=len(eligible), excluded=len(control) - len(eligible), flagged=flags),
        notice_ids_flagged=sorted(
            n for n in notices if any(k == "retraction" for _, k, _ in observed[n, "both"])
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bm", default="bm")
    parser.add_argument("--month", choices=sorted(PANELS), default="10")
    parser.add_argument("--projection", type=Path, help="optional 2026-12-11.jsonl.gz from notice_replay")
    parser.add_argument("--shards", type=Path)
    parser.add_argument("--expect")
    args = parser.parse_args()
    if args.shards and not args.expect:
        parser.error("external catalogs require --expect")
    opts = ("--shards", args.shards, "--expect", args.expect) if args.shards else ()
    with tempfile.TemporaryDirectory() as tmp:
        report = audit(
            args.bm,
            Path(tmp),
            args.projection,
            month=args.month,
            expected=args.expect or CATALOG,
            options=opts,
        )
    print(json.dumps(report, sort_keys=True, indent=2))
