"""Offline count of alert policies on the anchor panel. No clinical or reviewer labels."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
import gzip
import json
from pathlib import Path
import sqlite3
import sys

from benchmarks import fragility_backtest as study
from biomount import clinvar_variants, policy
from biomount.projects import json_bytes
from biomount.snapshots import digest


PANEL_DIGEST = "39601acb8b16771ef4eabce152eef354c7d45bb0228e0647b1ab5cc9cb5d28d0"


def panel_data(args):
    """The small replay pins the actual row bytes, not just self-reported projection IDs."""
    if args.projection:
        with gzip.open(args.projection, "rb") as source:
            raw = source.read(32 << 20)
        if digest(raw) != PANEL_DIGEST:
            raise ValueError("unexpected replay input")
        lines = iter(raw.splitlines())
        return json.loads(next(lines)), map(json.loads, lines)
    selection, stream = study.releases("anchor", None, args.archives)
    if args.save_projection:
        def line(row):
            return (json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode()
        raw = line(selection) + b"".join(map(line, stream))
        if digest(raw) != PANEL_DIGEST:
            raise ValueError("anchor panel differs from pinned replay input")
        with args.save_projection.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
        stream = map(json.loads, raw.splitlines()[1:])
    return selection, stream


def sql_control(before, after):
    """A custom SQL baseline gets the same projected fields and label mapping."""
    def fields(rows):
        if len(rows) != 1:
            return None, None, None
        row = rows[0]
        vid, stars = row["variation_id"], row["review_stars"]
        return (vid if type(vid) is int else None, clinvar_variants.classification(row["classification"]),
                stars if type(stars) is int else None)

    with closing(sqlite3.connect(":memory:")) as conn:
        conn.execute("CREATE TABLE pairs (id PRIMARY KEY, v0, c0, s0, v1, c1, s1)")
        conn.executemany("INSERT INTO pairs VALUES (?,?,?,?,?,?,?)",
                         ((key, *fields(before[key]), *fields(after[key])) for key in before))
        rows = dict(conn.execute("""
            SELECT id, c0 <> c1 OR (s0 >= 2) <> (s1 >= 2) FROM pairs
            WHERE v0 > 0 AND v0 = v1 AND c0 IS NOT NULL AND c1 IS NOT NULL
              AND s0 BETWEEN 0 AND 4 AND s1 BETWEEN 0 AND 4
        """))
    return set(rows), {key for key, changed in rows.items() if changed}


def interval(origin, target, before, after):
    """Apply the same identity and coverage requirements to every screen."""
    if target <= origin or before.keys() != after.keys():
        raise ValueError("expected ordered releases with the same allele keys")
    gaps = Counter()
    changes = {k: set() for k in ("comparable", "classification", "cross_two_stars", "any_star")}
    for key, rows in before.items():
        old = study.observation(rows)
        if isinstance(old, str):
            gaps["origin_" + old] += 1
            continue
        flags = study.changes(old, study.observation(after[key]))
        if isinstance(flags, str):
            gaps["target_" + flags] += 1
            continue
        changes["comparable"].add(key)
        if flags["classification"]:
            changes["classification"].add(key)
        if flags["review"]:
            changes["cross_two_stars"].add(key)
        if rows[0]["review_stars"] != after[key][0]["review_stars"]:
            changes["any_star"].add(key)
    classes, threshold, stars = (changes[k] for k in ("classification", "cross_two_stars", "any_star"))
    changes["rule_break"] = classes | threshold
    if sql_control(before, after) != (changes["comparable"], changes["rule_break"]):
        raise ValueError("SQL and Python disagree on comparable or changed identities")
    changes["classification_or_any_star"] = classes | stars
    changes["both_predicates_broken"] = classes & threshold
    return {"origin": origin, "target": target, "slots": len(before), "gaps": gaps, "sets": changes}


def summarize(folds):
    # Subtract sets *within* each interval. A missed event may have a match on the same
    # allele at another date, so distinct allele counts need not be additive.
    gaps, events, alleles = Counter(), Counter(), defaultdict(set)
    methods = ("classification", "cross_two_stars", "any_star", "classification_or_any_star")
    for fold in folds:
        gaps.update(fold["gaps"])
        sets = fold["sets"]
        rule = sets["rule_break"]
        for name, ids in sets.items():
            events[name] += len(ids)
            alleles[name].update(ids)
        for name in methods:
            for label, ids in (("matched", sets[name] & rule), ("missed", rule - sets[name]),
                               ("extra", sets[name] - rule)):
                events[name, label] += len(ids)
                alleles[name, label].update(ids)

    def count(key):
        return {"events": events[key], "alleles": len(alleles[key])}

    return {
        "slots": sum(f["slots"] for f in folds), "gaps": gaps,
        "comparable": count("comparable"), "rule_break": count("rule_break"),
        "both_predicates_broken": count("both_predicates_broken"),
        "screens": {name: {"alerts": count(name), **{k: count((name, k)) for k in ("matched", "missed", "extra")}}
                    for name in methods},
    }


def compare(stream):
    """Same inclusion dates as the anchor backtest. No comparison across a missing release."""
    provenance, folds = [], []
    previous = None
    for target, rows, n, sha in stream:
        provenance.append([target, n, sha])
        if previous and previous[0] >= study.CUTOFF["anchor"]:
            folds.append(interval(previous[0], target, previous[1], rows))
        previous = (target, rows)
    if len(folds) < 2:
        raise ValueError("need multiple eligible release intervals")
    peak = max(folds, key=lambda f: len(f["sets"]["rule_break"]))
    return {
        "projections_sha256": digest(json_bytes(provenance)),
        "sql_control": "same comparable and rule-break identity sets in every interval",
        "all": summarize(folds),
        "excluded_peak_target": peak["target"],
        "without_peak_interval": summarize([f for f in folds if f is not peak]),
        "intervals": [{"origin": f["origin"], "target": f["target"], "slots": f["slots"], "gaps": f["gaps"],
                       **{key: len(ids) for key, ids in f["sets"].items()}} for f in folds],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archives", type=Path, help="pinned 2019–2020 variant_summary archives")
    source.add_argument("--projection", type=Path, help="replay the pinned public projection (.jsonl.gz)")
    parser.add_argument("--save-projection", type=Path, help="save a new projection from --archives")
    parser.add_argument("--verify", type=Path, help="require an exact match with this result JSON")
    args = parser.parse_args()
    if args.projection and args.save_projection:
        parser.error("--save-projection requires --archives")
    with policy.mount("offline"):
        selection, stream = panel_data(args)
        result = compare(stream)
    if result["projections_sha256"] != study.PROJECTIONS["anchor"]:
        raise ValueError("projected records differ from the fixed anchor panel")
    data = json_bytes(dict(format="biomount.release-screen.v1", panel="anchor",
                           target="classification code changed or review crossed two stars",
                           unit="AlleleID by adjacent release pair", alleles=selection["alleles"],
                           ids_sha256=selection["ids_sha256"], **result))
    if args.verify:
        if args.verify.read_bytes() != data:
            raise ValueError("release comparison differs from the recorded result")
        print("Verified", digest(data))
    else:
        sys.stdout.buffer.write(data)


if __name__ == "__main__":
    main()
