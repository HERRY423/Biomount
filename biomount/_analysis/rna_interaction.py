"""Direct donor-level condition × cell-type comparisons and optional ranked pathway contrasts."""

from collections import defaultdict
from importlib import resources
import math

from . import execution, rna_gsea, rna_stats
from .local.projections import identifier
from .local.rna import _fields, _id
from .rna_analysis import _records, _sha, _table

FIELDS = ["comparison", "cell_type", "other_cell_type", "feature_id", "symbol", "gene_id", "n_numerator",
          "n_denominator", "status", "delta_delta_log2_cpm", "se", "p_value", "q_value"]
PATHWAYS = ["comparison", "other_cell_type", *rna_gsea.FIELDS]
RANKS = ["comparison", *rna_gsea.RANKS[1:]]


def configure(raw, record):
    if record["assay"] != "single-cell" or not record["design"]:
        raise ValueError("interactions require a single-cell contrast")
    _fields(raw, ("pairs",), ("gsea",))
    pairs, ranked = raw["pairs"], raw.get("gsea", False)
    if (not isinstance(pairs, list) or not pairs or type(ranked) is not bool or (ranked and "gsea" not in record)):
        raise ValueError("provide interaction pairs and configure gsea for optional interaction GSEA")
    names, seen = {}, set()
    for pair in pairs:
        _fields(pair, ("id", "left", "right"))
        key = identifier(pair["id"])
        left, right = _id(pair["left"]), _id(pair["right"])
        both = frozenset((left, right))
        if left == right or both in seen or key in names:
            raise ValueError("duplicate or self interaction comparison")
        names[key] = (left, right)
        seen.add(both)
    record["interactions"] = {"pairs": {k: list(names[k]) for k in sorted(names)}, "groups": {},
                              "estimand": "condition difference of within-donor left minus right log2(1 + CPM)",
                              "test": "two-sided donor permutation", "unit": "donor", "scope": "exploratory",
                              "correction": "BH across all tested pairs and features"}
    if ranked:
        options = {**record["gsea"]["settings"], "metric": rna_gsea.METRICS["permutation"],
                   "correction": "BH across all tested pairs and pathways"}
        record["interaction_gsea"] = {"settings": options, "rank_by": "delta_delta_log2_cpm", "groups": {}}


def _paired_libraries(left, right, design):
    arms = (design["numerator"], design["denominator"])
    a, b = ({(r["condition"], r["donor_id"]): r for r in side if r["status"] == "ok"} for side in (left, right))
    covered = [{d for c, d in a.keys() & b.keys() if c == arm} for arm in arms]
    common = covered[0] & covered[1]
    selected = [[(a[arm, d], b[arm, d]) for d in sorted(common if design["paired"] else donors)]
                for arm, donors in zip(arms, covered)]
    n, m = map(len, selected)
    summary = {"n_numerator": n, "n_denominator": m, "permutations": 0,
               "unmatched_libraries": len(a.keys() ^ b.keys()),
               "incomplete_pairs": len(covered[0] ^ covered[1]) if design["paired"] else 0}
    status = design["status"]
    batches = defaultdict(set)
    for arm in selected:
        for x, y in arm:
            for r in (x, y):
                if len(r["batch"]) != 1:
                    status = "mixed_batch_library"
                for label in r["batch"]:
                    batches[label].add(r["condition"])
    if min(n, m) < design["min_donors"]:
        status = "insufficient_donors"
    elif len(batches) > 1 and status in ("ready", "multiple_batches"):
        status = "confounded_design" if all(len(v) == 1 for v in batches.values()) else "multiple_batches_unsupported"
    return summary, selected, status


def _fit(key, names, groups, features, design):
    left, right = names
    if left not in groups or right not in groups:
        raise ValueError("interaction cell types must be present in the annotation vocabulary")
    summary, used, status = _paired_libraries(groups[left], groups[right], design)
    n, m = map(len, used)
    if status == "ready":
        labels, exact = rna_stats._labels(n, m, design["paired"])
        summary.update(permutations=len(labels), method="exact" if exact else "sampled", seed=None if exact else 0)
    rows = []
    for feature, symbol, gene in features:
        row = dict(comparison=key, cell_type=left, other_cell_type=right, feature_id=feature, symbol=symbol,
                   gene_id=gene, n_numerator=n, n_denominator=m, status=status, p_value=None, q_value=None)
        rows.append(row)
        if status != "ready":
            continue
        if any(sum(pair[i]["counts"][feature] for arm in used for pair in arm) < design["min_total"] for i in (0, 1)):
            row["status"] = "low_count"
            continue
        values = [math.log2(1 + 1_000_000 * a["counts"][feature] / a["total_counts"]) -
                  math.log2(1 + 1_000_000 * b["counts"][feature] / b["total_counts"])
                  for arm in used for a, b in arm]
        a, b = values[:n], values[n:]
        variance = (rna_stats._variance_of_mean([x - y for x, y in zip(a, b)]) if design["paired"] else
                    rna_stats._variance_of_mean(a) + rna_stats._variance_of_mean(b))
        offset = min(values)
        row.update(status="tested", delta_delta_log2_cpm=rna_stats._mean(a) - rna_stats._mean(b),
                   se=math.sqrt(variance), p_value=rna_stats._permutation([v - offset for v in values], n, labels, exact))
    summary["tested"] = sum(r["status"] == "tested" for r in rows)
    summary["status"] = ("tested" if summary["tested"] else "no_eligible_genes") if status == "ready" else status
    return summary, rows


def _code():
    root = resources.files("biomount").joinpath("_analysis")
    return [_sha(root.joinpath(k).read_text(encoding="utf-8")) for k in ("rna_stats.py", "rna_interaction.py")]


def _write(info, rows, fields, tables, filename):
    info["tested"] = rna_stats.adjust(r for data in rows.values() for r in data)
    for key, values in rows.items():
        info["groups"][key]["results_sha256"] = _sha(_records(fields, values))
    tables[filename] = _records(fields, (r for data in rows.values() for r in data))
    info["results_sha256"] = _sha(tables[filename])


def analyze(record, groups, features, tables, reuse):
    from .rna_tools import _typed
    info = record["interactions"]
    tests, diff = {}, record["differential"]["groups"]
    code = _code()
    for key, names in sorted(info["pairs"].items()):
        inputs = execution.digest([code, key, names, [diff.get(n) for n in names]])
        old = reuse and reuse.old.get("interactions", {}).get("groups", {}).get(key)
        if old and old["inputs_sha256"] == inputs:
            summary = dict(old)
            rows = [_typed(r) for r in reuse.rows("interactions.tsv", "comparison", key)]
            if _sha(_records(FIELDS, rows)) != old["results_sha256"]:
                raise ValueError("invalid cached interaction results")
            reuse.reused["interactions"] += 1
        else:
            summary, rows = _fit(key, names, groups, features, record["design"])
        tests[key] = rows
        info["groups"][key] = {**summary, "inputs_sha256": inputs}
    _write(info, tests, FIELDS, tables, "interactions.tsv")


def pathways(record, tables, allowed, gene_sets, reuse):
    from .rna_tools import _rows, _typed
    info = record["interaction_gsea"]
    tests, rank_rows = {}, []
    estimates = defaultdict(list)
    for r in _rows(tables["interactions.tsv"]):
        row = _typed(r)
        row["delta_log2_cpm"] = row["delta_delta_log2_cpm"]
        estimates[r["comparison"]].append(row)
    implementation = _sha(resources.files("biomount").joinpath("_analysis").joinpath("rna_gsea.py").read_text(encoding="utf-8"))
    members = execution.digest({k: sorted(v) for k, v in gene_sets.items()})
    for key, (left, right) in sorted(record["interactions"]["pairs"].items()):
        inputs = record["interactions"]["groups"][key]["inputs_sha256"]
        context = execution.digest([_code(), implementation, inputs, info["settings"], sorted(allowed), record["mapping"]])
        reusable = reuse and reuse.hypotheses("interaction_gsea", key, context, gene_sets)
        group, ranks, rows = rna_gsea.analyze(estimates[key], allowed, gene_sets, info["settings"], reusable=reusable)
        tests[key] = [{**r, "comparison": key, "cell_type": left, "other_cell_type": right} for r in rows]
        ranked = [(key, *r[1:]) for r in ranks]
        rank_rows.extend(ranked)
        info["groups"][key] = {**group, "context_sha256": context, "inputs_sha256": execution.digest([context, members]),
                               "ranks_sha256": _sha(_table(RANKS, ranked))}
    tables["interaction-ranks.tsv"] = _table(RANKS, rank_rows)
    info["ranks_sha256"] = _sha(tables["interaction-ranks.tsv"])
    _write(info, tests, PATHWAYS, tables, "interaction-gsea.tsv")
