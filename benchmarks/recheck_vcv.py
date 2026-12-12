"""Replay independently captured, version-addressed public ClinVar records through the offline CLI."""

import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

from biomount.config import DEFAULT_GENES

SOURCE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml"
COLUMNS = ("#AlleleID", "VariationID", "GeneSymbol", "Assembly", "Chromosome", "PositionVCF", "ReferenceAlleleVCF",
           "AlternateAlleleVCF", "ClinicalSignificance", "ReviewStatus", "NumberSubmitters", "LastEvaluated")
SCALE = {"Benign": 0, "Likely benign": 1, "Uncertain significance": 2, "Likely pathogenic": 3, "Pathogenic": 4}
ABBREVIATIONS = ("B", "LB", "VUS", "LP", "P")
REVIEW = {"practice guideline": 4, "reviewed by expert panel": 3, "criteria provided, multiple submitters, no conflicts": 2,
          "criteria provided, single submitter": 1, "criteria provided, conflicting classifications": 1,
          "criteria provided, conflicting interpretations": 1, "no assertion criteria provided": 0,
          "no assertion provided": 0, "no classification provided": 0, "no classification for the single variant": 0}


def classify(raw):
    if raw in SCALE:
        return ABBREVIATIONS[SCALE[raw]]
    if raw in ("Conflicting interpretations of pathogenicity", "Conflicting classifications of pathogenicity"):
        return "conflicting"
    return {"Benign/Likely benign": "B/LB", "Pathogenic/Likely pathogenic": "P/LP"}.get(raw)


def expected(a, b):
    old, new = classify(a), classify(b)
    if old is None or new is None:
        return "NOT_COMPARABLE", None
    if old == new:
        return "VERSION_ONLY", None
    if new == "conflicting":
        return "CONTRADICTED", "lateral"
    if a in SCALE and b in SCALE:
        return "CHANGED", "up" if SCALE[b] > SCALE[a] else "down"
    ranks = {letter: rank for rank, letter in enumerate(ABBREVIATIONS)}
    if old != "conflicting":
        lo = [ranks[k] for k in old.split("/")]
        hi = [ranks[k] for k in new.split("/")]
        if max(lo) < min(hi):
            return "CHANGED", "up"
        if min(lo) > max(hi):
            return "CHANGED", "down"
    return "CHANGED", "lateral"


def offline_cli(out, *args, codes=(0,)):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(out / "data"), BIOMOUNT_CACHE_DIR=str(out / "cache"))
    proc = subprocess.run([sys.executable, "-m", "biomount", *map(str, args)], env=env, capture_output=True, text=True)
    if proc.returncode not in codes:
        raise ValueError(proc.stderr or f"biomount exited with {proc.returncode}")
    return json.loads(proc.stdout)


def validate(pairs_path, out):
    pairs_bytes = pairs_path.read_bytes()
    source = json.loads(pairs_bytes)
    pairs = source["pairs"]
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    project = out / "project.json"
    project.write_text(json.dumps({"format": "biomount.project.v1", "name": "public-clinvar-control",
                                   "assembly": "GRCh38", "genes": DEFAULT_GENES}), encoding="utf-8")
    releases = {}
    for side in ("a", "b"):
        tsv = out / ("projection-" + side + ".tsv")
        with tsv.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow((*COLUMNS, "VCV"))
            for pair in pairs:
                r = pair[side]
                writer.writerow([r["allele"], r["id"], ";".join(r["genes"]), r["assembly"], r["chrom"], r["pos"],
                                 r["ref"], r["alt"], r["class"], r["review"], r["submitters"], r["date"], r["accession"]])
        releases[side] = "vcv-selection-" + side + "-" + hashlib.sha256(tsv.read_bytes()).hexdigest()[:12]
        offline_cli(out, "data", "install", "clinvar-variants", "--input", tsv, "--release", releases[side], "--source-url", SOURCE)
        if side == "a":
            baseline = Path(offline_cli(out, "freeze", "--project", project, "--store", out / "frozen")["directory"])
    directory = out / "drift"
    offline_cli(out, "recheck", baseline, "--against", "current", "--use", "clinvar=" + releases["b"], "--out", directory, codes=(0, 1))
    report = json.loads((directory / "drift.json").read_bytes())
    other = directory / "snapshots" / report["current"]["snapshot_id"]
    start = time.perf_counter()
    again = offline_cli(out, "recheck", baseline, "--against", other, "--out", directory, codes=(0, 1))
    seconds = time.perf_counter()-start
    if again["drift_id"] != report["drift_id"]:
        raise ValueError("current capture and explicit snapshot replay differ")
    rows = {(i["entity"]["label"], i.get("variation_id"), i["evidence"]): i for i in report["items"]}
    discrepancies, counts, movements, star_changes = [], Counter(), Counter(), 0
    for pair in pairs:
        a, b, gene = pair["a"], pair["b"], pair["panel_gene"]
        key = gene, a["id"]
        item = rows.get((*key, "clinvar.classification"), {})
        want = expected(a["class"], b["class"])
        counts[item.get("status", "missing")] += 1
        movements[a["class"] + " → " + b["class"]] += 1
        if (item.get("status"), item.get("direction")) != want:
            discrepancies.append({"id": a["id"], "field": "classification", "expected": want})
        for field, values in (("review_status", (REVIEW.get(x["review"]) for x in (a, b))),
                              ("submitters", (int(x["submitters"]) if x["submitters"] is not None else None for x in (a, b))),
                              ("last_evaluated", (x["date"] for x in (a, b)))):
            old, new = values
            observed = rows.get((*key, "clinvar." + field), {})
            if (old, new) != (observed.get("from"), observed.get("to")) or not observed:
                discrepancies.append({"id": a["id"], "field": field})
            if field == "review_status" and old is not None and new is not None and old != new:
                star_changes += 1
                if not observed.get("material"):
                    discrepancies.append({"id": a["id"], "field": "review materiality"})
    return {"scope": "paired public VCV revisions; partial selections", "pairs_sha256": hashlib.sha256(pairs_bytes).hexdigest(),
            "panel_genes": len(DEFAULT_GENES), "represented_panel_genes": len({p["panel_gene"] for p in pairs}),
            "reviewed_variation_ids": len(pairs), "classification_status": dict(counts),
            "classification_transitions": dict(movements), "review_star_changes": star_changes, "discrepancies": discrepancies,
            "snapshot_comparison_seconds": round(seconds, 3), "baseline": baseline.name, "current": other.name,
            "drift_id": report["drift_id"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, default=Path(__file__).parent / "results" / "recheck-vcv-pairs.json")
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    result = validate(options.pairs, options.out.resolve())
    print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))
    return int(bool(result["discrepancies"]))


if __name__ == "__main__":
    raise SystemExit(main())
