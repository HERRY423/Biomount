"""Exploratory donor-level label permutations and directional over-representation."""

from itertools import combinations, product
import math
import random


def adjust(rows):
    """Benjamini-Hochberg over every tested row, including sets with no hits."""
    tested = sorted((r for r in rows if r["p_value"] is not None), key=lambda r: r["p_value"])
    q = 1.0
    for rank in range(len(tested), 0, -1):
        row = tested[rank - 1]
        q = min(q, row["p_value"] * len(tested) / rank)
        row["q_value"] = q
    return len(tested)


def _labels(n, m, paired):
    # The first n observations are the numerator. For pairs, swap within each donor only.
    total = 2 ** n if paired else math.comb(n + m, n)
    if total <= 4096:
        labels = product(*zip(range(n), range(n, n + m))) if paired else combinations(range(n + m), n)
        return list(labels), True
    rng = random.Random(0)
    if paired:
        return [tuple(i + n * rng.getrandbits(1) for i in range(n)) for _ in range(4095)], False
    return [rng.sample(range(n + m), n) for _ in range(4095)], False


def _permutation(values, n, labels, exact):
    """Two-sided absolute difference in means. Scale by n*m to avoid repeated division."""
    size, total = len(values), math.fsum(values)
    threshold = abs(size * math.fsum(values[:n]) - n * total)
    tolerance = 1e-12 * max(1, n * total)
    if threshold <= tolerance:
        return 1.0
    extreme = sum(abs(size * math.fsum(values[i] for i in selected) - n * total) >= threshold - tolerance
                  for selected in labels)
    # Include the observed assignment once for a sampled randomization test.
    return (extreme + int(not exact)) / (len(labels) + int(not exact))


def _mean(values):
    # Center first so identical expression has exactly zero effect even for unequal arm sizes.
    base = values[0]
    return base + math.fsum(v - base for v in values) / len(values)


def _variance_of_mean(values):
    mean = _mean(values)
    return math.fsum((v - mean) ** 2 for v in values) / (len(values) * (len(values) - 1))


def effect(row):
    return row["log2_fold_change"] if row.get("log2_fold_change") is not None else row["delta_log2_cpm"]


def differential(libraries, features, design, *, cell_type=None):
    """Work on one cell type or one bulk cohort. Missing arms never acquire zero counts."""
    positive, negative = design["numerator"], design["denominator"]
    paired = design["paired"]
    arms = [{r["donor_id"]: r for r in libraries if r["condition"] == arm and r["status"] == "ok"}
            for arm in (positive, negative)]
    complete = arms[0].keys() & arms[1].keys()
    used = [[arm[k] for k in sorted(complete if paired else arm)] for arm in arms]
    n, m = map(len, used)
    summary = {"n_numerator": n, "n_denominator": m, "incomplete_pairs": len(arms[0].keys() ^ arms[1].keys()) if paired else 0,
               "tested": 0, "permutations": 0}
    status = design["status"]
    if status == "ready" and min(n, m) < design["min_donors"]:
        status = "insufficient_donors"
    native = design.get("engine") in ("DESeq2", "edgeR")
    if status == "ready" and native and any(len(r["batch"]) > 1 for arm in used for r in arm):
        status = "mixed_batch_library"
    if status == "ready" and not native:
        labels, exact = _labels(n, m, paired)
        summary.update(permutations=len(labels), method="exact" if exact else "sampled", seed=None if exact else 0)
    if libraries:
        cell_type = libraries[0]["cell_type"]
    if not cell_type:
        raise ValueError("a group label is required when no libraries remain")
    rows = []
    for f, symbol, gene in features:
        row = {"cell_type": cell_type, "feature_id": f, "symbol": symbol, "gene_id": gene,
               "n_numerator": n, "n_denominator": m, "status": status, "delta_log2_cpm": None, "se": None,
               "p_value": None, "q_value": None}
        rows.append(row)
        if status != "ready" or native:
            continue
        # The independent filter uses pooled counts and is invariant to every label permutation.
        counts = [r["counts"][f] for arm in used for r in arm]
        if sum(counts) < design["min_total"]:
            row["status"] = "low_count"
            continue
        values = [math.log2(1 + 1_000_000 * r["counts"][f] / r["total_counts"]) for arm in used for r in arm]
        a, b = values[:n], values[n:]

        variance = (_variance_of_mean([x - y for x, y in zip(a, b)]) if paired
                    else _variance_of_mean(a) + _variance_of_mean(b))
        row.update(status="tested", delta_log2_cpm=_mean(a) - _mean(b),
                   se=math.sqrt(variance), p_value=_permutation(values, n, labels, exact))
    if native and status == "ready":
        from .rna_native import fit
        return fit(used, features, design, rows, summary)
    summary["tested"] = adjust(rows)
    summary["status"] = ("tested" if summary["tested"] else "no_eligible_genes") if status == "ready" else status
    return summary, rows


def upper_tail(population, members, draws, hits):
    """P[X >= hits] using integer hypergeometric weights and their adjacent ratios."""
    if hits <= max(0, members + draws - population):
        return 1.0
    term = math.comb(members, hits) * math.comb(population - members, draws - hits)
    tail = term
    for k in range(hits, min(members, draws)):
        term = term * (members - k) * (draws - k) // ((k + 1) * (population - members - draws + k + 1))
        tail += term
    return tail / math.comb(population, draws)


def enrichment(rows, gene_sets, allowed, params, *, reusable=None):
    """One BH family covers both directions and all mapped pathways in this stratum."""
    genes = {r["gene_id"]: r for r in rows if r["gene_id"] in allowed and r["status"] == "tested"}
    results, directions = [], {}
    for direction, sign in (("up", 1), ("down", -1)):
        selected = {g for g, r in genes.items() if r["q_value"] <= params["max_q"]
                    and sign * effect(r) > 0 and sign * effect(r) >= params["min_delta"]}
        directions.update(dict.fromkeys(selected, direction))
        for key, members in sorted(gene_sets.items()):
            if reusable and (key, direction) in reusable:
                results.append({**reusable[key, direction], "q_value": None})
                continue
            overlap = genes.keys() & members
            hits = sorted(selected & overlap)
            status = "tested" if overlap else ("no_overlap" if genes else "no_background")
            p = upper_tail(len(genes), len(overlap), len(selected), len(hits)) if overlap else None
            results.append({"cell_type": rows[0]["cell_type"], "pathway": key, "direction": direction,
                            "status": status, "universe_size": len(genes), "set_size": len(members),
                            "in_background": len(overlap), "selected": len(selected), "hits": len(hits),
                            "hit_ids": ";".join(hits), "p_value": p, "q_value": None})
    adjust(results)
    return {g: directions.get(g) for g in genes}, results
