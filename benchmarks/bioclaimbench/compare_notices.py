"""Pair installed Radar versions on reciprocal PubMed original/notice links.

Use absolute paths to the installed bm commands. Only the offline judge
imports the label files. Each executable sees generated citation metadata.
"""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import tempfile

from benchmarks.bioclaimbench import notice_links as notices

STAGES = {"before": notices.BASELINE, "doi": notices.DOI_ONLY, "mapped": notices.MAPPED}
ORIGINAL_MONTHS = ("03", "07", "10", "11")
REVIEW_MONTHS = tuple(sorted((*ORIGINAL_MONTHS, "05")))


def compare(witnesses):
    """Separate new cues from new exact-notice matches and report losses in both directions."""
    population = set(witnesses["before"])
    notices.require(
        population and all(set(v) == population for v in witnesses.values()),
        "different or empty source populations",
    )
    order = list(STAGES)
    tests = ["publisher", "identifiers"]
    if "reviewed" in witnesses:
        order.append("reviewed")
        tests.append("direction_check")
        if "context" in witnesses:
            order.append("context")
            tests.append("temporary_context")
    notices.require(witnesses.keys() == set(order), "missing or unexpected release")
    result = {}
    for field in ("doi", "pmid", "both"):
        ids = sorted(population)
        rows = [[n, u, *(witnesses[k][n, u][field] for k in order)] for n, u in ids]
        stages = {k: dict(Counter(q[field] for q in values.values())) for k, values in witnesses.items()}
        changes = {}
        for i, pair in enumerate(tests):
            transitions = [(r[2 + i], r[3 + i]) for r in rows]
            changes[pair] = {
                "exact_gained": sum(a != "exact" and b == "exact" for a, b in transitions),
                "exact_lost": sum(a == "exact" and b != "exact" for a, b in transitions),
                "cue_gained": sum(a == "missed" and b != "missed" for a, b in transitions),
                "cue_lost": sum(a != "missed" and b == "missed" for a, b in transitions),
            }
        result[field] = dict(
            stages=stages,
            changes=changes,
            paired_sha256=sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
        )
    return result


def run(commands, *, projection, reports=None):
    panels, seen = {}, set()
    versions = dict(STAGES)
    months = ORIGINAL_MONTHS
    if "reviewed" in commands:
        versions["reviewed"] = notices.REVIEWED
        months = REVIEW_MONTHS
    if "context" in commands:
        notices.require("reviewed" in commands, "context comparison requires the direction check")
        versions["context"] = notices.CATALOG
        months = sorted(notices.PANELS)
    notices.require(commands.keys() == versions.keys(), "missing or unexpected release")
    frozen = json.loads((reports / "paired.json").read_bytes()) if reports else None
    reviewed = (json.loads((reports / "paired-review.json").read_bytes())
                if reports and "context" in commands else None)
    for month in months:
        witnesses, controls, notice_flags = {}, {}, {}
        for name, digest in versions.items():
            witnesses[name] = {}
            with tempfile.TemporaryDirectory() as folder:
                doc = notices.audit(
                    commands[name],
                    Path(folder),
                    projection,
                    month=month,
                    expected=digest,
                    witnesses=witnesses[name],
                )
            if reports:
                expected = json.loads((reports / f"pubmed-{month}-{name}.json").read_bytes())
                notices.require(doc == expected, f"screen changed for {month} {name}")
            review = doc["screen"]
            notices.require(
                not review["watch_mismatches"] and not review["combined_disagreements"],
                f"inconsistent source or identifier lookup for {month} {name}",
            )
            controls[name] = doc["control"]
            notice_flags[name] = doc["notice_ids_flagged"]
            original = doc["original"]
            rows = list(witnesses[name].values())
            notices.require(
                len(rows) == original["pairs"]
                and sum(r["both"] == "exact" for r in rows) == original["exact_notice"]
                and all(
                    sum(r[f] != "missed" for r in rows) == original[k]
                    for f, k in (("pmid", "by_pmid"), ("doi", "by_doi"), ("both", "combined"))
                ),
                f"different scoring units for {month} {name}",
            )
            if frozen and name == "mapped" and month in ORIGINAL_MONTHS:
                original_panel = dict(
                    role=doc["role"],
                    links=doc["links"],
                    controls=controls,
                    notices=notice_flags,
                    outcome=compare(witnesses),
                )
                notices.require(original_panel == frozen["panels"][month], "earlier comparison changed")
            if reviewed and name == "reviewed" and month in REVIEW_MONTHS:
                prior = reviewed["panels"][month]
                notices.require(
                    prior["role"] == doc["role"] and prior["links"] == doc["links"]
                    and prior["controls"] == controls and prior["notices"] == notice_flags
                    and prior["outcome"] == compare(witnesses),
                    "direction comparison changed",
                )
                for field in prior["outcome"]:
                    rows = [[n, u, *(v[n, u][field] for v in witnesses.values())]
                            for n, u in sorted(witnesses["before"])]
                    notices.require(rows == prior["witnesses"][field], "direction witnesses changed")
        notices.require(seen.isdisjoint(witnesses["before"]), "notice pair repeated across months")
        seen.update(witnesses["before"])
        panels[month] = dict(
            role=doc["role"],
            links=doc["links"],
            controls=controls,
            notices=notice_flags,
            outcome=compare(witnesses),
        )
        if "reviewed" in versions:
            # Keep the paired public identifiers for an audit of changed decisions.
            panels[month]["witnesses"] = {
                field: [
                    [n, u, *(witnesses[s][n, u][field] for s in versions)]
                    for n, u in sorted(witnesses["before"])
                ]
                for field in panels[month]["outcome"]
            }
            for field, rows in panels[month]["witnesses"].items():
                raw = json.dumps(rows, separators=(",", ":")).encode()
                notices.require(
                    sha256(raw).hexdigest() == panels[month]["outcome"][field]["paired_sha256"],
                    "paired records differ",
                )
    return dict(stages=versions, pairs=len(seen), panels=panels)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for stage in STAGES:
        p.add_argument("--" + stage, required=True, type=Path)
    p.add_argument("--projection", required=True, type=Path, help="Retraction Watch 2026-12-11.jsonl.gz")
    p.add_argument("--reviewed", type=Path, help="also test the direction check and May confirmation set")
    p.add_argument("--context", type=Path, help="also test temporary removal handling and February confirmation")
    p.add_argument("--reports", type=Path, help="check recorded receipts and the frozen paired.json here")
    args = p.parse_args()
    commands = {k: getattr(args, k) for k in STAGES}
    if args.reviewed:
        commands["reviewed"] = args.reviewed
    if args.context:
        commands["context"] = args.context
    print(
        json.dumps(
            run(commands, projection=args.projection, reports=args.reports),
            indent=2,
            sort_keys=True,
        )
    )
