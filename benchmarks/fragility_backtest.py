"""Offline release-to-release ClinVar backtest. Predict aggregate field changes, never clinical action."""

import argparse
from collections import Counter, defaultdict
from datetime import date
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from biomount import clinvar_history as ch, clinvar_variants, policy, temporal
from biomount.config import DEFAULT_GENES
from biomount.projects import json_bytes
from biomount.snapshots import digest


CATALOG = ROOT / "examples/clinvar-months/catalog.json"
PANEL = ROOT / "examples/clinvar-history/alleles.txt"
CATALOG_SHA = "83f218867096e5d14226bb836fcb99d2c51da8a348ae1d3e60663ec996e617d6"
PANEL_SHA = "a1385dc99f4439fd7ca46ef46d964d604a3922acf9efae1089bc8d7802df6a18"
ANCHOR = "2019-01"
LAST = "2020-12"
SAMPLE_SIZE = 4096
SEED = "biomount.fragility-sentinel.v1"
CUTOFF = {"reference": "2024-01-01", "anchor": "2020-01-01"}
PROJECTIONS = {
    "reference": "77114101a2569a8a6053199457647d54954b3b00e0dac7f4210e664c26104609",
    "anchor": "f7558b8e18628e34ab149a40dbe6df58d57707c98fe781744e36a2700a8ec10e",
}
PRIOR_WEIGHT = 50
MODELS = ("zero", "pooled", "review", "classification_review")
ENDPOINTS = ("classification", "review", "either")


def catalog():
    data = json.loads(CATALOG.read_bytes())
    if digest(json_bytes(data)) != CATALOG_SHA or digest(PANEL.read_bytes()) != PANEL_SHA:
        raise ValueError("changed archive catalog or reference panel")
    return dict(sorted(data.items(), key=lambda item: item[1]["released"]))


def sample(path, meta, excluded, size=SAMPLE_SIZE):
    """A fixed draw from the first archive. No row in a subsequent archive participates in selection."""
    ids, variations = Counter(), Counter()
    candidates = []
    excluded_genes = set(DEFAULT_GENES) | {"APP"}
    if path.is_symlink() or path.stat().st_size != meta["bytes"]:
        raise ValueError("incorrect anchor archive")
    with path.open("rb") as raw:
        check = hashlib.sha256()
        for block in iter(lambda: raw.read(1 << 20), b""):
            check.update(block)
        if check.hexdigest() != meta["sha256"]:
            raise ValueError("anchor archive digest mismatch")
        raw.seek(0)
        with gzip.GzipFile(fileobj=raw) as stream:
            names = stream.readline().decode("utf-8-sig").rstrip("\r\n").removeprefix("#").split("\t")
            if len(set(names)) != len(names):
                raise ValueError("ambiguous anchor fields")
            assembly, allele, variant, symbol = [names.index(k) for k in ("Assembly", "AlleleID", "VariationID", "GeneSymbol")]
            for raw_row in stream:
                cells = raw_row.rstrip(b"\r\n").split(b"\t")
                if len(cells) != len(names):
                    raise ValueError("invalid anchor row width")
                if cells[assembly] != b"GRCh38":
                    continue
                aid = int(cells[allele]) if cells[allele].isdigit() else 0
                vid = int(cells[variant]) if cells[variant].isdigit() else 0
                ids[aid] += 1
                variations[vid] += 1
                gene = cells[symbol].decode("utf-8")
                if (aid > 0 and vid > 0 and aid not in excluded and gene not in excluded_genes
                        and re.fullmatch("[A-Z][A-Z0-9.-]*", gene)):
                    candidates.append((aid, vid, gene))
    eligible = [(aid, gene) for aid, vid, gene in candidates if ids[aid] == variations[vid] == 1]
    if len(eligible) < size:
        raise ValueError("insufficient distinct baseline identities")
    chosen = sorted(eligible, key=lambda x: digest(f"{SEED}|{x[0]}".encode("ascii")))[:size]
    return sorted(allele for allele, _ in chosen), {"seed": SEED, "eligible": len(eligible),
                                                    "genes": len({gene for _, gene in chosen}),
                                                    "excluded_genes": sorted(excluded_genes)}


def releases(panel, history, archives):
    dates = catalog()
    ids = ch.panel(PANEL)
    selection = {"design": "retrospectively_selected_reference_panel"}
    versions = None
    if panel == "anchor":
        dates = {k: v for k, v in dates.items() if ANCHOR <= k <= LAST}
        ids, selection = sample(archives / dates[ANCHOR]["name"], dates[ANCHOR], set(ids))
        selection.update(design="first_release_hash_sample", anchor=ANCHOR)
    elif history is not None:
        versions = temporal.history(history / "store", ch.SOURCE)
        if len(versions) != len(dates):
            raise ValueError("expected one projection for each pinned archive")

    def stream():
        for i, (month, entry) in enumerate(dates.items()):
            if versions is None:
                projection = ch.project(archives / entry["name"], month, entry, ids)
            else:
                version = versions[i]
                projection = ch.read(version.path)
                if (version.effective != entry["released"][:10] or version.corrects or
                        dict(version.records()) != dict(ch.rows(projection))):
                    raise ValueError("projection differs from the timeline")
            if (projection["archive"] != ch.archive(month, entry) or projection["month"] != month
                    or projection["alleles"] != ids):
                raise ValueError("wrong ClinVar archive or alleles")
            observations = {k: v["records"] for k, v in ch.rows(projection)}
            yield entry["released"][:10], observations, projection["total_rows"], digest(json_bytes(projection))

    selection.update(alleles=len(ids), ids_sha256=digest(json_bytes(ids)))
    return selection, stream()


def observation(rows):
    if len(rows) != 1:
        return "ambiguous" if rows else "missing"
    row = rows[0]
    vid = row["variation_id"]
    if type(vid) is not int or vid <= 0:
        return "no_variation_id"
    label = clinvar_variants.classification(row["classification"] or "")
    stars = row["review_stars"]
    if label is None or type(stars) is not int or not 0 <= stars <= 4:
        return "unmapped"
    return vid, label, stars >= 2


def changes(before, after):
    if isinstance(after, str):
        return after
    if after[0] != before[0]:
        return "different_variation_id"
    change = before[1] != after[1]
    review = before[2] != after[2]
    return {"classification": change, "review": review, "either": change or review}


class Rates:
    """Empirical prior mean across all observed transitions. Fixed shrinkage, no parameter search."""

    def __init__(self):
        self.counts = defaultdict(Counter)

    def update(self, state, outcomes):
        for key in ((), state[2:], state[1:]):
            self.counts[key].update(outcomes)
            self.counts[key]["n"] += 1

    def forecast(self, state):
        total = self.counts[()]
        if not total["n"]:
            return None
        prediction = {}
        for endpoint in ENDPOINTS:
            pooled = total[endpoint] / total["n"]
            scores = {"zero": 0.0, "pooled": pooled}
            for model, group in (("review", state[2:]), ("classification_review", state[1:])):
                counts = self.counts[group]
                scores[model] = ((counts[endpoint] + PRIOR_WEIGHT * pooled) /
                                 (counts["n"] + PRIOR_WEIGHT)) if counts["n"] else pooled
            prediction[endpoint] = scores
        return prediction


def metric(bins):
    """A binary concordance comparison is allowed only within this single release pair."""
    total = Counter()
    for score, cells in sorted(bins.items()):
        stable, events = cells[False], cells[True]
        total["concordance"] += events * (total["stable"] + stable / 2)
        total["stable"] += stable
        total["events"] += events
        total["expected"] += score * (stable + events)
        total["error"] += stable * (score * score) + events * ((1 - score) * (1 - score))
    total["pairs"] = total["stable"] * total["events"]
    total["scored"] = total["stable"] + total["events"]
    return total


def _rounded(x):
    return round(x, 10) if x is not None else None


def _score(data, pooled):
    return {
        "expected_events": _rounded(data["expected"]),
        "brier": _rounded(data["error"] / data["scored"]) if data["scored"] else None,
        "brier_skill_vs_pooled": _rounded(1 - data["error"] / pooled["error"]) if pooled["error"] > 0 else None,
        "within_release_c": _rounded(data["concordance"] / data["pairs"]) if data["pairs"] else None,
    }


def summarize(folds, endpoint, affected):
    """Target deletion changes only the descriptive summary. It never changes the forecasts."""
    totals = {}
    for model in MODELS:
        total = totals[model] = Counter()
        for fold in folds:
            total.update(fold[endpoint][model])
    pooled = totals["pooled"]
    result = {"events": pooled["events"], "affected_alleles": len(affected),
              "target_releases_with_events": sum(f[endpoint]["pooled"]["events"] > 0 for f in folds),
              "case_control_pairs": pooled["pairs"], "models": {}}
    for model in MODELS:
        main = _score(totals[model], pooled)
        removed = []
        for fold in folds:
            remaining, baseline = totals[model].copy(), pooled.copy()
            remaining.subtract(fold[endpoint][model])
            baseline.subtract(fold[endpoint]["pooled"])
            removed.append(_score(remaining, baseline))
        for k in ("within_release_c", "brier_skill_vs_pooled"):
            values = [x[k] for x in removed if x[k] is not None]
            main[k + "_drop_one_target"] = [min(values), max(values)] if values else None
        result["models"][model] = main
    return result


def _fold(origin, target, predictions, before, after, affected):
    bins, counts = defaultdict(Counter), Counter(slots=len(before))
    movements = Counter()
    scored = []
    for key, original in before.items():
        if isinstance(original, str):
            counts["origin_" + original] += 1
            continue
        counts["eligible"] += 1
        outcomes = changes(original, after[key])
        if isinstance(outcomes, str):
            counts["censored_" + outcomes] += 1
            continue
        counts["comparable"] += 1
        scored.append((original, outcomes))
        if predictions[key] is None:
            continue
        counts["scored"] += 1
        if outcomes["classification"]:
            movements[original[1] + " -> " + after[key][1]] += 1
        for endpoint in ENDPOINTS:
            if outcomes[endpoint]:
                affected[endpoint].add(key)
            for model, score in predictions[key][endpoint].items():
                bins[endpoint, model, score][outcomes[endpoint]] += 1
    fold = {"origin": origin, "target": target, "counts": counts, "classification_movements": movements,
            "predictions_sha256": digest(json_bytes(predictions))}
    for endpoint in ENDPOINTS:
        fold[endpoint] = {
            model: metric({p: values for (e, m, p), values in bins.items() if (e, m) == (endpoint, model)})
            for model in MODELS
        }
    return fold, scored


def backtest(stream, cutoff):
    """Release-time replay. At t every target used in fitting is dated at or before t."""
    stream = iter(stream)
    rates, coverage = Rates(), Counter()
    affected, all_events = defaultdict(set), Counter()
    provenance, gaps, folds = [], [], []
    selection = set()
    at_test_start = None
    origin, entries, n, sha = next(stream)
    keys = set(entries)
    before = {k: observation(v) for k, v in entries.items()}
    provenance.append([origin, n, sha])
    while True:
        # Freeze all predictions first. Even the future risk-set membership is unavailable here.
        predictions = {k: rates.forecast(state) for k, state in before.items() if not isinstance(state, str)}
        try:
            target, rows, count, projection = next(stream)
        except StopIteration:
            break
        if target <= origin or set(rows) != keys:
            raise ValueError("expected increasing release dates and a fixed set of allele keys")
        provenance.append([target, count, projection])
        gaps.append((date.fromisoformat(target) - date.fromisoformat(origin)).days)
        holdout = origin >= cutoff
        if holdout and not folds:
            at_test_start = dict(rates.counts[()])
        after = {k: observation(v) for k, v in rows.items()}
        fold, updates = _fold(origin, target, predictions, before, after, affected if holdout else defaultdict(set))
        coverage.update(fold["counts"])
        if holdout:
            fold["training"] = dict(rates.counts[()])
            folds.append(fold)
            selection.update(k for k in predictions if not isinstance(changes(before[k], after[k]), str))
        for state, events in updates:
            rates.update(state, events)
            all_events.update(events)
        origin, before = target, after
    if not folds:
        raise ValueError("no eligible forecast dates at the chosen cutoff")
    peak = max(folds, key=lambda f: f["classification"]["pooled"]["events"])
    peak_counts = peak["classification"]["pooled"]
    largest = None
    if peak_counts["events"]:
        largest = {"target": peak["target"], "events": peak_counts["events"],
                   "pooled_expected": _rounded(peak_counts["expected"]),
                   "movements": dict(peak["classification_movements"])}
    test = Counter()
    for fold in folds:
        test.update(fold["counts"])
    coverage.pop("scored", None)
    report = {
        "first": provenance[0][0], "last": provenance[-1][0], "releases": len(provenance),
        "calendar_months": len({x[0][:7] for x in provenance}),
        "interval_days_min_max": [min(gaps), max(gaps)],
        "source_rows": sum(x[1] for x in provenance), "projections_sha256": digest(json_bytes(provenance)),
        "all_intervals": {**coverage, "changes": dict(all_events)},
        "training_before_first_forecast": at_test_start,
        "test": {"origin_cutoff": cutoff, "first_origin": folds[0]["origin"], "last_target": folds[-1]["target"],
                 "intervals": len(folds), "alleles_with_comparable_transitions": len(selection),
                 "counts": dict(test), "folds_sha256": digest(json_bytes(folds)), "peak_classification": largest,
                 "outcomes": {k: summarize(folds, k, affected[k]) for k in ENDPOINTS}},
    }
    return report, folds


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--panel", choices=tuple(CUTOFF), required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--history", type=Path, help="verified G3 directory containing store/ (reference only)")
    source.add_argument("--archives", type=Path, help="directory of the original, pinned local archives")
    dest = parser.add_mutually_exclusive_group()
    dest.add_argument("--out", type=Path, help="new compact result JSON, defaults to stdout")
    dest.add_argument("--verify", type=Path, help="compare against a compact result JSON")
    parser.add_argument("--folds", type=Path, help="new optional JSON with per-release counts and metric components")
    args = parser.parse_args(argv)
    if args.panel == "anchor" and not args.archives:
        parser.error("the anchor draw requires the original 2019 and 2020 archives")
    with policy.mount("offline"):
        selection, stream = releases(args.panel, args.history, args.archives)
        report, folds = backtest(stream, CUTOFF[args.panel])
    if report["projections_sha256"] != PROJECTIONS[args.panel]:
        raise ValueError("projected records do not reproduce the fixed study input")
    raw = json_bytes(dict(format="biomount.fragility-backtest.v1", panel=args.panel, selection=selection,
                          mode="retrospective_directory_release_replay", prior_weight=PRIOR_WEIGHT,
                          catalog_sha256=CATALOG_SHA, reference_ids_file_sha256=PANEL_SHA, **report))
    if args.verify and args.verify.read_bytes() != raw:
        raise ValueError("backtest differs from recorded results")
    if args.out:
        with args.out.open("xb") as stream:
            stream.write(raw)
    if args.folds:
        with args.folds.open("xb") as stream:
            stream.write(json_bytes(folds))
    if args.out or args.verify:
        print(json.dumps({"panel": args.panel, "result_sha256": digest(raw),
                          "verified": bool(args.verify), "test_observations": report["test"]["counts"]["scored"]}))
    else:
        sys.stdout.buffer.write(raw)


if __name__ == "__main__":
    main()
