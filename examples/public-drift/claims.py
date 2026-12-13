"""Replay public VCV revisions offline. Check field comparisons, not clinical decisions."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import sys

from monitor import ROOT, REFERENCE, REFERENCE_SHA256, panel

sys.path.insert(0, str(ROOT))
from benchmarks.recheck_vcv import REVIEW, classify, offline_cli, validate


def rules_for(pairs):
    """Derive conditions exclusively from the first revision of each record."""
    claims = []
    for pair in pairs:
        old = pair["a"]
        target = {"record": f"gene/{pair['panel_gene']}/record.json", "variation_id": old["id"]}
        claims.append({
            "id": f"VCV{old['id']:09d}",
            "all": [
                {**target, "field": "clinvar.classification", "op": "==", "value": classify(old["class"])},
                {**target, "field": "clinvar.review_status",
                 "op": ">=" if REVIEW[old["review"]] >= 2 else "<", "value": 2},
            ],
        })
    return {"format": "biomount.claim.v2", "claims": claims}


def check_results(pairs, rows):
    # This fixed panel has complete review labels and unambiguous category names.
    # Compare raw provider fields, independently of the drift and claim results.
    by_id = {row["id"]: row for row in rows}
    if len(by_id) != len(rows) or len(rows) != len(pairs):
        raise ValueError("missing or duplicate results for the public VCV panel")
    counts = Counter()
    for pair in pairs:
        a, b = pair["a"], pair["b"]
        key = f"VCV{a['id']:09d}"
        same_group = (REVIEW[a["review"]] < 2) == (REVIEW[b["review"]] < 2)
        failed = [i for i, same in enumerate((a["class"] == b["class"], same_group), 1) if not same]
        holds = not failed
        status = "still_holds" if holds else "now_false"
        row = by_id.get(key, {})
        if (row.get("baseline") is not True or row.get("current") is not holds
                or row.get("status") != status or row.get("failed_premises") != failed):
            raise ValueError(f"evaluation disagrees with archived provider fields for {key}")
        counts[status] += 1
    return dict(counts)


def run(work):
    pairs = panel(replay=True)
    work.mkdir(mode=0o700, parents=True)
    rules = work / "rules.json"
    rules.write_text(json.dumps(rules_for(pairs), indent=2) + "\n", encoding="utf-8")
    check = validate(REFERENCE, work)
    if check["pairs_sha256"] != REFERENCE_SHA256 or check["discrepancies"]:
        raise ValueError("review the VCV fixture and frozen field projections")
    out = work / "evaluation"
    common = (
        "--baseline", work / "frozen" / check["baseline"],
        "--current", work / "drift/snapshots" / check["current"],
        "--rules", rules,
    )
    # Known counterexamples must trip the gate. All proofs and receipts must replay.
    result = offline_cli(work, "impact", "evaluate", *common, "--out", out, "--fail-on", "any", codes=(1,))
    offline_cli(work, "audit", "claims", *common, "--verify", out, "--expect", result["evaluation_id"],
                "--fail-on", "undetermined")
    rows = json.loads((out / "claims.json").read_bytes())["claims"]
    return {"pairs": len(pairs), "pairs_sha256": REFERENCE_SHA256, "statuses": check_results(pairs, rows),
            "evaluation_id": result["evaluation_id"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="new directory for local snapshots and proofs")
    work = parser.parse_args().work.resolve()
    os.chdir(ROOT)  # Use the same checkout for every offline CLI subprocess.
    print(json.dumps(run(work), indent=2))
