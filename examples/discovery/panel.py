"""Reopen label checks across the entire frozen GRCh38 panel without scoring any agent."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path

import biomount as bm

from .demo import PANEL

SUPPORTS = ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic")
REFUTES = ("Benign", "Likely benign", "Benign/Likely benign")
CONFLICTS = ("Conflicting classifications of pathogenicity", "Conflicting interpretations of pathogenicity",
             "Conflicting classifications of pathogenicity; other",
             "Conflicting classifications of pathogenicity; risk factor",
             "Conflicting interpretations of pathogenicity, other",
             "Conflicting interpretations of pathogenicity, risk factor")
STATES = ("undetermined", "supported", "falsified", "conflicted")


def capture(root, *, earlier_only=False):
    """Use the same declarations for both editions, including previously absent rows."""
    from benchmarks.bioclaimbench.panel import PINS
    older, later = (PANEL / (date + ".tsv") for date in ("2020-12", "2026-12"))
    ids = []
    for path in (older, later):
        if sha256(path.read_bytes()).hexdigest() != PINS[path.name]:
            raise ValueError("unexpected projection digest")
        with path.open(encoding="utf-8", newline="") as stream:
            ids.append({row["#AlleleID"] for row in csv.DictReader(stream, delimiter="\t")
                        if row["Assembly"] == "GRCh38"})
    if ids[0] - ids[1]:
        raise ValueError("this example requires a complete later panel")
    current = older if earlier_only else later
    with bm.session("labels", root=root, public=True) as session:
        data = session.bind_table(current, key="#AlleleID", before=older, where={"Assembly": "GRCh38"},
                                  identity=["VariationID", "HGNC_ID", "Chromosome", "PositionVCF",
                                            "ReferenceAlleleVCF", "AlternateAlleleVCF"],
                                  observed_on=None if earlier_only else "2026-12-03", retracted=False)
        for allele in sorted(ids[1]):
            session.claim("A" + allele, data[allele].ClinicalSignificance.classify(
                supports=SUPPORTS, refutes=REFUTES, conflicts=CONFLICTS))
        if (session.events[0]["baseline"], session.events[0]["current"]) != (PINS[older.name], PINS[current.name]):
            raise ValueError("table changed during capture")
    return bm.open_session(session.lock, expect_lock=session.receipt["sha256"]), ids


def run(root):
    review, ids = capture(root)
    pairs = Counter((r["baseline"], r["current"]) for r in review.rows.values())
    events = review.radar["events"]
    return {"lock_sha256": review.pin, "radar_sha256": review.radar["radar_sha256"],
            "earlier_rows": len(ids[0]), "later_rows": len(ids[1]), "current": review.radar["summary"],
            "events": dict(Counter(row["event"] for row in events)),
            "new_support_without_earlier_row": sum(row["event"] == "now_supported" and row["id"][1:] not in ids[0]
                                                   for row in events),
            "matrix": {a: {b: pairs[a, b] for b in STATES} for a in STATES},
            "labels": dict(supports=SUPPORTS, refutes=REFUTES, conflicts=CONFLICTS),
            "scope": "Selected GRCh38 aggregate labels only. No interpretation of clinical significance."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    print(json.dumps(run(parser.parse_args().out), indent=2))
