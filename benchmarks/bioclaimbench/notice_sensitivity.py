"""Check concentration of gains without rerunning or changing the paired judge."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean

from benchmarks.bioclaimbench import notice_links as notices


def grouped(rows, left, right):
    """Measure the change in exact matches, weighting each notice once as a sensitivity check."""
    groups = defaultdict(list)
    for row in rows:
        a, b = row[left], row[right]
        groups[row[0]].append(int(b == "exact") - int(a == "exact"))
    yes = sum(d > 0 for group in groups.values() for d in group)
    no = sum(d < 0 for group in groups.values() for d in group)
    loo = [
        (yes - no - sum(g)) / (len(rows) - len(g))
        for g in groups.values()
        if len(g) < len(rows)
    ]
    return dict(
        pairs=len(rows),
        notices=len(groups),
        largest_group=max(map(len, groups.values())),
        exact_gained=yes,
        exact_lost=no,
        pair_delta=(yes - no) / len(rows),
        notice_delta=mean(mean(g) for g in groups.values()),
        leave_one_notice_out=[min(loo), max(loo)] if loo else None,
    )


def summarize(paired):
    """Verify the paired records and cohort membership against the independent PubMed projections."""
    versions = dict(before=notices.BASELINE, doi=notices.DOI_ONLY, mapped=notices.MAPPED,
                    reviewed=notices.REVIEWED, context=notices.CATALOG)
    panels = paired["panels"]
    notices.require(paired["stages"] == versions and panels.keys() == notices.PANELS.keys(),
                    "need all five stages and six panels")
    results = {}
    used = set()
    for months in (("10",), ("03", "11"), ("07",), ("05",), ("02",)):
        combined = defaultdict(list)
        for month in months:
            q, records = notices.load(month)
            pairs, _ = notices.linked(records, q["Retraction Notice"]["ids"], "Retraction of", "Retraction in")
            ids = {n for n, _ in pairs}
            notices.require(used.isdisjoint(ids), "overlapping notice populations")
            used.update(ids)
            panel = panels[month]
            for field in ("doi", "pmid", "both"):
                rows = panel["witnesses"][field]
                digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
                notices.require(
                    digest == panel["outcome"][field]["paired_sha256"]
                    and [tuple(r[:2]) for r in rows] == pairs
                    and all(len(r) == len(versions) + 2
                            and set(r[2:]) <= {"exact", "other", "unverifiable", "missed"} for r in rows),
                    "wrong paired records",
                )
                combined[field].extend(rows)
        results["+".join(months)] = {
            key: {field: grouped(rows, start, end) for field, rows in combined.items()}
            for key, start, end in (("watch_to_current", 2, -1), ("mapping_only", 3, 4),
                                    ("direction_only", 4, 5), ("temporary_only", 5, 6))
        }
    notices.require(sum(g["watch_to_current"]["both"]["pairs"] for g in results.values()) == paired["pairs"],
                    "wrong paired total")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paired", type=Path)
    print(json.dumps(summarize(json.loads(parser.parse_args().paired.read_bytes())), indent=2, sort_keys=True))
