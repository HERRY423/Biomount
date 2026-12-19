"""Checks on declared study families. Missing observations never become zeros."""

from collections import Counter, defaultdict
import math

from . import predicate_core


def _flag(row, *names):
    flags = set()
    for name in names:
        value = row.get(name, "").strip().lower()
        if value in ("", "na", "."):
            continue
        if value in ("true", "1", "yes"):
            flags.add(True)
        elif value in ("false", "0", "no"):
            flags.add(False)
        else:
            raise ValueError("invalid filtering flag")
    if len(flags) > 1:
        raise ValueError("inconsistent filtering flags")
    return True in flags


def missing_reason(row, p, q):
    """A missing pair alone does not identify the biological or statistical cause."""
    cook = _flag(row, "cook_outlier", "cooksOutlier")
    filtered = _flag(row, "independent_filter", "independentFilteringExcluded")
    if q is not None:
        if cook or filtered:
            raise ValueError("included test has exclusion flags")
        if p is None:
            raise ValueError("BH adjustment without a raw p-value")
        return None
    if cook and (p is not None or filtered) or filtered and p is None:
        raise ValueError("inconsistent filtering diagnostics")
    if p is None:
        if cook:
            return "cook_outlier_reported"
        if "baseMean" in row and predicate_core._cell(row["baseMean"], True, "baseMean") == 0:
            return "zero_mean"
        return "raw_and_adjusted_missing"
    return "independent_filter_reported" if filtered else "adjusted_missing_unexplained"


def probabilities(row):
    if not {"pvalue", "padj"} <= row.keys():
        raise ValueError("BH needs both pvalue and padj")
    return tuple(predicate_core._cell(row[c], True, c) for c in ("pvalue", "padj"))


def _precision(column):
    # Trailing zeros may have been dropped by the writer. Use the highest
    # visible precision across a column, never loosen for a single coarse cell.
    count = max((len(str(x).split("e")[0].replace(".", "").strip("0")) for x in column), default=0)
    return min(count, 15) if count >= 6 else 0


def _rounding(x, digits):
    return 0. if not x or not digits else .5 * 10. ** (math.floor(math.log10(x)) - digits + 1)


def adjustment(pairs):
    """Propagate printed half-units through the reverse BH minimum."""
    if not pairs:
        raise ValueError("empty tested BH family")
    dp = _precision(p for p, _ in pairs)
    dq = _precision(q for _, q in pairs)
    low = high = 1.
    n = len(pairs)
    for i, (p, q) in enumerate(sorted(pairs, reverse=True)):
        if not 0 <= p <= q <= 1:
            raise ValueError("invalid BH probabilities")
        radius = _rounding(p, dp)
        low = min(low, (p - radius) * n / (n - i))
        high = min(high, (p + radius) * n / (n - i))
        slack = _rounding(q, dq) + 1e-12 * max(q, high)
        if not low - slack <= q <= high + slack:
            raise ValueError("inconsistent BH adjustment in tested family")
    return dp, dq


def bh_family(rows):
    pairs, excluded = [], {}
    for key, (_, row) in rows.items():
        p, q = probabilities(row)
        reason = missing_reason(row, p, q)
        if reason == "adjusted_missing_unexplained":
            raise ValueError("BH needs explicit independent filtering diagnostics for unadjusted tests")
        if reason:
            excluded[key] = reason
        else:
            pairs.append((p, q))
    precision = adjustment(pairs)
    return dict(tested=len(pairs), total=len(rows), excluded=excluded, precision=list(precision))


def summary(rows, *, check_bh=False):
    if check_bh:
        data = bh_family(rows)
        return dict(tested=data["tested"], total=len(rows), bh_valid=True, precision=data["precision"],
                    missing=dict(Counter(data["excluded"].values())))
    counts = Counter()
    for _, row in rows.values():
        if {"pvalue", "padj"} <= row.keys():
            reason = missing_reason(row, *probabilities(row))
            if reason:
                counts[reason] += 1
    return dict(total=len(rows), bh_valid=None, missing=dict(counts))


def replication(rows, *, donor, condition, model):
    """Screen declared units, without claiming to have fitted the model."""
    if model not in ("independent", "donor_blocked", "pseudobulk") or donor == condition:
        raise ValueError("declare donor, condition and an observation model")
    groups, by_donor = defaultdict(set), defaultdict(set)
    repeated = 0
    for _, row in rows.values():
        labels = [predicate_core._cell(row[k], False, k) for k in (donor, condition)]
        if None in labels:
            raise ValueError("missing design label")
        person, arm = labels
        repeated += person in groups[arm]
        groups[arm].add(person)
        by_donor[person].add(arm)
    paired = sum(len(s) > 1 for s in by_donor.values())
    reasons = []
    if len(groups) < 2 or any(len(x) < 2 for x in groups.values()):
        reasons.append("insufficient_independent_units")
    if repeated and model != "donor_blocked":
        reasons.append("pseudoreplication")
    if paired and model != "donor_blocked":
        reasons.append("unmodeled_pairing")
    if groups and model == "donor_blocked":
        # In a fixed donor + condition design every condition must be reachable
        # via shared units. More cells cannot connect completely aliased arms.
        pending = [next(iter(groups))]
        visited, units = set(), set()
        while pending:
            arm = pending.pop()
            if arm in visited:
                continue
            visited.add(arm)
            for person in groups[arm] - units:
                units.add(person)
                pending.extend(by_donor[person] - visited)
        if len(visited) != len(groups):
            reasons.append("aliased_condition_and_donor")
    return dict(check="replication", passed=not reasons, reasons=reasons, units=len(by_donor),
                units_per_condition=sorted(len(s) for s in groups.values()), repeated_rows=repeated,
                paired_units=paired, model=model)


def concordance(left, right, *, effect="log2FoldChange", adjusted="padj", cutoff=.05,
                right_effect=None, right_adjusted=None):
    """Compare identical row IDs under a host-declared matching contrast."""
    if not predicate_core.is_number(cutoff) or not 0 < cutoff <= 1 or effect == adjusted:
        raise ValueError("invalid direction comparison")
    right_effect = right_effect if right_effect is not None else effect
    right_adjusted = right_adjusted if right_adjusted is not None else adjusted
    if right_effect == right_adjusted:
        raise ValueError("invalid right comparison")
    both = left.keys() & right.keys()
    conflicts, missing, compared = [], 0, 0
    for key in sorted(both):
        values = [(predicate_core._cell(r[key][1][ef], True, ef),
                   predicate_core._cell(r[key][1][adj], True, "padj"))
                  for r, ef, adj in ((left, effect, adjusted), (right, right_effect, right_adjusted))]
        if any(v is None or q is None for v, q in values):
            missing += 1
        elif all(q < cutoff for _, q in values):
            compared += 1
            x, y = values[0][0], values[1][0]
            if x < 0 < y or y < 0 < x:
                conflicts.append(key)
    reasons = (["opposing_effects"] if conflicts else []) + ([] if compared else ["no_shared_significant_rows"])
    return dict(check="direction", passed=not reasons, reasons=reasons, matched=len(both),
                unmatched=len(left) + len(right) - 2 * len(both), missing=missing, compared=compared,
                conflicted_count=len(conflicts), conflicted=conflicts[:20])


def assess(sources, checks, side="current"):
    """Run declared design checks on complete tables. Do not include donor labels in the result."""
    def rows(alias):
        event = sources.events[alias]
        if event["kind"] != "table" or event.get("evidence_type") == "in_silico_prior":
            raise ValueError("design checks require observed tables")
        return sources.parsed[alias][side][1]

    if not isinstance(checks, list) or len(checks) > 16:
        raise ValueError("declare at most sixteen checks")
    results = []
    for item in checks:
        if not isinstance(item, dict):
            raise ValueError("use a design check object")
        spec = dict(item)
        kind = spec.pop("check")
        if kind == "replication" and set(spec) == {"table", "donor", "condition", "model"}:
            results.append(replication(rows(spec.pop("table")), **spec))
        elif (kind == "direction" and {"left", "right"} <= spec.keys() and spec["left"] != spec["right"]
              and spec.keys() <= {"left", "right", "effect", "adjusted", "right_effect", "right_adjusted", "cutoff"}):
            left, right = spec.pop("left"), spec.pop("right")
            a, b = sources.events[left], sources.events[right]
            if a[side] == b[side]:
                raise ValueError("declare distinct engine results")
            lhs, rhs = rows(left), rows(right)
            def selection(event):
                return {k.casefold(): v for k, v in event["where"].items()
                        if k.casefold() in ("assembly", "contrast", "taxon", "tissue", "condition")}
            if selection(a) != selection(b) or set(a["identity"]) != set(b["identity"]):
                raise ValueError("different declared scopes for engine comparison")
            if a["identity"] and any(lhs[k][1][c] != rhs[k][1][c]
                                     for k in lhs.keys() & rhs.keys() for c in a["identity"]):
                raise ValueError("different row identity across engines")
            results.append(concordance(lhs, rhs, **spec))
        else:
            raise ValueError("unknown or incomplete methodology check")
    return results


def enforce(sources, checks):
    report = {side: assess(sources, checks, side) for side in ("baseline", "current")}
    failures = [side + " " + reason for side, items in report.items() for item in items for reason in item["reasons"]]
    if failures:
        raise ValueError("methodology check failed " + ", ".join(failures))
    return report
