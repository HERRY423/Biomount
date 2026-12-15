"""Preranked weighted GSEA with matched-size random gene sets, within each stratum."""

from itertools import combinations
import math
import random

from .rna_stats import adjust, effect

RANKS = ["cell_type", "rank", "gene_id", "score"]
FIELDS = ["cell_type", "pathway", "direction", "status", "universe_size", "set_size", "in_background",
          "es", "nes", "p_value", "q_value", "leading_edge", "null_mode", "permutations", "same_sign"]
METRICS = {"DESeq2": "Wald statistic", "edgeR": "signed sqrt(QL F)", "permutation": "delta_log2_cpm"}


def settings(opts, engine):
    params = {"min_size": 10, "max_size": 500, "permutations": 999, "seed": 0}
    if not isinstance(opts, dict) or opts.keys() - params.keys():
        raise ValueError("invalid GSEA options")
    params.update(opts)
    if (any(type(v) is not int for v in params.values()) or not 1 <= params["min_size"] <= params["max_size"]
            or not 1 <= params["permutations"] <= 100000 or not 0 <= params["seed"] < 2**32):
        raise ValueError("invalid GSEA size, permutation count or seed")
    return {**params, "metric": METRICS[engine], "weight": 1, "test": "preranked matched-size gene sets",
            "correction": "BH within cell type", "ties": "gene_id ascending"}


def _score(r, metric):
    if metric == METRICS["edgeR"]:
        # edgeR can report a slightly negative quasi-likelihood F with unit upper-tail
        # probability. Preserve the fit verbatim and use the null boundary for ranking.
        if r["statistic"] < 0:
            if r.get("p_value") != 1.0:
                raise ValueError("negative edgeR F requires a unit upper-tail probability")
            return 0.0
        return math.copysign(math.sqrt(r["statistic"]), effect(r)) if effect(r) else 0.0
    return r["statistic"] if metric == METRICS["DESeq2"] else effect(r)


def _walk(weights, hits):
    """Only immediately before / after a hit can the running sum have an extremum."""
    total = math.fsum(weights[i] for i in hits)
    misses = len(weights) - len(hits)
    peak = trough = running = 0.0
    top = bottom = 0
    for j, i in enumerate(hits):
        before = running - (i - j) / misses
        if before < trough:
            trough, bottom = before, j
        running += weights[i] / total if total else 1 / len(hits)
        after = running - (i - j) / misses
        if after > peak:
            peak, top = after, j + 1
    # A symmetric walk has no preferred direction.
    if math.isclose(peak, -trough, abs_tol=1e-14, rel_tol=1e-14):
        return 0.0, ()
    return (min(peak, 1.0), hits[:top]) if peak > -trough else (max(-1.0, trough), hits[bottom:])


def _null(weights, size, params):
    n, limit = len(weights), params["permutations"]
    exact = math.comb(n, size) <= limit
    rng = random.Random(f'{params["seed"]}/{n}/{size}')
    draws = (combinations(range(n), size) if exact else
             (sorted(rng.sample(range(n), size)) for _ in range(limit)))
    return [_walk(weights, hit)[0] for hit in draws], exact


def analyze(rows, allowed, sets, params, *, reusable=None):
    cell = rows[0]["cell_type"]
    eligible = [r for r in rows if r["gene_id"] in allowed and r["status"] == "tested"]
    ranks = sorted(((r["gene_id"], _score(r, params["metric"])) for r in eligible), key=lambda x: (-x[1], x[0]))
    index = {g: i for i, (g, _) in enumerate(ranks)}
    weights = [abs(score) for _, score in ranks]
    distinct = len({score for _, score in ranks})
    results, nulls = [], {}
    for name, members in sorted(sets.items()):
        if reusable and name in reusable:
            # Only the unadjusted hypothesis is reusable across family changes.
            results.append({**reusable[name], "q_value": None})
            continue
        hits = sorted(index[g] for g in members if g in index)
        m = len(hits)
        row = dict(cell_type=cell, pathway=name, direction="", universe_size=len(ranks), set_size=len(members),
                   in_background=m, p_value=None, q_value=None)
        results.append(row)
        status = ("no_background" if not ranks else "constant_rank" if distinct < 2 else "no_overlap" if not m
                  else "full_universe" if m == len(ranks) else
                  "size_out_of_range" if not params["min_size"] <= m <= params["max_size"] else None)
        if status:
            row["status"] = status
            continue
        es, leading = _walk(weights, hits)
        if not es:
            row.update(status="tested", es=0.0, nes=0.0, p_value=1.0)
            continue
        row.update(es=es, direction="up" if es > 0 else "down",
                   leading_edge=";".join(ranks[i][0] for i in leading))
        if m not in nulls:
            nulls[m] = _null(weights, m, params)
        null, exact = nulls[m]
        same = [abs(x) for x in null if x * es > 0]
        row.update(null_mode="exact" if exact else "sampled", permutations=len(null), same_sign=len(same))
        if not same:
            row.update(status="no_same_sign_null")
            continue
        extreme = sum(x >= abs(es) - 1e-12 for x in same)
        correction = int(not exact)
        row.update(status="tested", nes=es / (math.fsum(same) / len(same)),
                   p_value=(extreme + correction) / (len(same) + correction))
    tested = adjust(results)
    info = {"tested": tested, "status": "tested" if tested else "no_testable_sets",
            "ranked": len(ranks), "tied_excess": len(ranks) - distinct}
    if params["metric"] == METRICS["edgeR"]:
        info["negative_f_zero_rank"] = sum(r["statistic"] < 0 for r in eligible)
    return info, [(cell, i, g, score) for i, (g, score) in enumerate(ranks, 1)], results
