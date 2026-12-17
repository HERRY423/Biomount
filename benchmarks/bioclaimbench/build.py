"""Rebuild the small challenge from local ClinVar archives and the synthetic RNA pair."""

import argparse
import csv
from pathlib import Path

from benchmarks import fragility_backtest as history
from biomount.projects import json_bytes
from biomount.snapshots import Snapshot, digest

ROOT = Path(__file__).resolve().parent


def sample(stream):
    """At most one distinct allele per outcome group and adjacent release pair."""
    selected, seen, provenance = [], set(), []
    metadata = {v["released"][:10]: v for v in history.catalog().values()}
    previous = None
    for day, rows, count, sha in stream:
        provenance.append([day, count, sha])
        if previous is not None:
            old_day, old = previous
            taken = set()
            for key in sorted(old, key=lambda k: digest(f"{day}|{k}".encode())):
                if key in seen:
                    continue
                a, b = history.observation(old[key]), history.observation(rows[key])
                if isinstance(a, str):
                    continue
                delta = history.changes(a, b)
                if delta == "missing":
                    group = "missing"
                elif isinstance(delta, str):
                    continue
                else:
                    group = "class" if delta["classification"] else "review" if delta["review"] else "stable"
                if group in taken:
                    continue
                taken.add(group)
                seen.add(key)
                case = {"id": key, "variation_id": a[0], "assembly": "GRCh38"}
                for side, stamp, state, fields in (("t0", old_day, a, old), ("t1", day, b, rows)):
                    case[side] = {"revision": stamp, "archive_sha256": metadata[stamp]["sha256"],
                                  "class": state[1] if fields[key] else None,
                                  "value": fields[key][0]["review_stars"] if fields[key] else None}
                selected.append(case)
        previous = day, rows
    if digest(json_bytes(provenance)) != history.PROJECTIONS["anchor"]:
        raise ValueError("unexpected historical projection")
    return sorted(selected, key=lambda c: c["id"])


def rna_controls(work):
    """Bind previously computed synthetic q values. Preserve each full source table digest."""
    import json
    ids = json.loads((work / "workspace/workspace.json").read_bytes())
    cases = {}
    for side, revision in (("t0", "baseline"), ("t1", "current")):
        snap = Snapshot(work / "snapshots" / ids[revision])
        for kind, keys in (("differential", ("feature_id",)), ("enrichment", ("pathway", "direction"))):
            path = f"transcriptome/cells-demo/{kind}.tsv"
            raw = snap.read(path)[1]
            for row in csv.DictReader(raw.decode().splitlines(), delimiter="\t"):
                if row["cell_type"] != "Alpha" or row["status"] != "tested":
                    continue
                if kind == "differential" and row["feature_id"] != "f01":
                    continue
                key = "/".join(["synthetic", "Alpha", kind, *(row[k] for k in keys)])
                if side == "t0" and float(row["q_value"]) < .05:
                    cases[key] = {"id": key}
                if key in cases:
                    if side in cases[key]:
                        raise ValueError("ambiguous RNA control")
                    cases[key][side] = {"revision": revision, "table_sha256": digest(raw),
                                        "value": float(row["q_value"])}
    if len(cases) != 3 or not all("t1" in c for c in cases.values()):
        raise ValueError("expected three paired RNA controls")
    return [cases[k] for k in sorted(cases)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument("--rna", type=Path, required=True)
    args = parser.parse_args()
    _, releases = history.releases("anchor", None, args.archives)
    expected = json_bytes({"historical": sample(releases), "synthetic": rna_controls(args.rna)})
    if (ROOT / "challenge.json").read_bytes() != expected:
        raise ValueError("challenge differs from source replay")
    print("Challenge verified", digest(expected))
