"""Evaluate the bounded language of each statement independently of field-level approvals."""

from collections import Counter
from itertools import groupby

from . import belnap, predicate_core, report_scope
from . import report_language as language

_STATS = ("padj", "pvalue", "FDR", "q_value")
_UNKNOWN = "undetermined"


def _links_equal(row):
    rule, proposed = row["rule"], row["suggestion"]
    return rule and len(proposed) == 5 and all(rule[k] == v for k, v in proposed.items())


def _observation(row, side):
    obs = row[side]
    if row["status"] in ("unlinked", "rejected"):
        return None, row["issue"] or row["status"]
    if not _links_equal(row):
        return None, "rule_differs_from_text"
    if not obs or obs["issue"]:
        return None, (obs or {}).get("issue") or "missing_comparator"
    if side == "current" and row["event"] == "not_refreshed":
        return None, "not_refreshed"
    return obs, None


def _logic(node, values):
    if type(node) is int:
        return values[node]
    op, children = next(iter(node.items()))
    return belnap.combine(op, [_logic(child, values) for child in children]).name


def _compare(matched, issue):
    return ("supported", None) if matched else ("falsified", issue)


def _references(part, rows):
    if "index" in part:
        return [part["index"]]
    if part["role"] == "significance":
        operators = (">", ">=") if part.get("negated") else ("<", "<=")
        return [
            i
            for i, row in enumerate(rows)
            if row["suggestion"].get("column") in _STATS and row["suggestion"].get("op") in operators
        ]
    return list(range(len(rows)))


def _evaluate(part, indexes, observations, scoped):
    role = part["role"]
    if role == "significance" and len(indexes) != 1:
        return _UNKNOWN, "unverified_significance"
    if any(observations[i][1] for i in indexes):
        return _UNKNOWN, next(observations[i][1] for i in indexes if observations[i][1])
    records = [observations[i][0] for i in indexes]
    first = records[0]
    if role == "subject":
        return "supported", None
    if role in ("predicate", "significance"):
        state = first["state"]
        return state, None if state == "supported" else role + "_" + state
    if role == "direction":
        return _compare(predicate_core.OPS[part["op"]](first["value"], 0), "direction_mismatch")
    if scoped:
        if not part["expected"] or not all(
            report_scope.observed(record["identity"], role) == part["expected"] for record in records
        ):
            return _UNKNOWN, "unverified_" + role
        return "supported", None
    values = [record["identity"].get(role) for record in records]
    if not part["expected"] or not all(values):
        return _UNKNOWN, "unverified_" + role
    observed = values[0]
    if role == "contrast":
        observed = language.contrast(observed)
        if not observed or observed[0] == observed[1] or len(set(part["expected"])) != 2:
            return _UNKNOWN, "unverified_contrast"
    elif role != "unit":
        observed = language.normalize(observed)
    return _compare(observed == part["expected"], role + "_mismatch")


def _gap(piece, reason):
    return {**{key: piece[key] for key in ("start", "end", "text")}, "reason": reason}


def _side(frame, rows, side, logic):
    observations = [_observation(r, side) for r in rows]
    names = [r["id"] for r in rows]
    parts, gaps, extra = [], frame["gaps"].copy(), []
    states = [obs["state"] if obs else _UNKNOWN for obs, issue in observations]
    # A shared identifier across unrelated tables does not establish one study population.
    sources = {r["rule"]["source"] for r in rows if r["rule"]}
    for part in frame["parts"]:
        indexes = _references(part, rows)
        state, issue = _evaluate(part, indexes, observations, "scope" in rows[0])
        if part["role"] == "unit" and not any(
            rows[i]["suggestion"].get("column") == "baseMean" or "origin" in (rows[i].get(side) or {}) for i in indexes
        ):
            state, issue = _UNKNOWN, "incompatible_unit"
        output = {k: v for k, v in part.items() if k != "index"}
        if indexes and observations[indexes[0]][0] is not None:
            first = observations[indexes[0]][0]
            if part["role"] == "direction":
                output.update(observed=first["value"], field="log2FoldChange", threshold=0)
            elif part["role"] == "significance" and len(indexes) == 1:
                criterion = rows[indexes[0]]["suggestion"]
                output.update(
                    observed=first["value"],
                    field=criterion["column"],
                    op=criterion["op"],
                    threshold=criterion["value"],
                )
            elif "expected" in part:
                output["observed"] = first["identity"].get(part["role"])
                if output["observed"] is None and "scope" in rows[0]:
                    output["observed"] = report_scope.observed(first["identity"], part["role"])
        parts.append(dict(output, check_ids=[names[i] for i in indexes], state=state, issue=issue))
        if part["role"] not in ("predicate", "subject"):
            extra.append(state)
        if state == _UNKNOWN:
            gaps.append(_gap(part, issue))
    text = rows[0]["span"]["text"]
    if len(sources) > 1:
        gaps.append({"start": 0, "end": len(text), "text": text, "reason": "unverified_join"})
    if not any(p["role"] in ("predicate", "direction") for p in parts) and not frame["gaps"]:
        gaps.append({"start": 0, "end": len(text), "text": text, "reason": rows[0]["issue"] or "no_explicit_rule"})
    gaps.sort(key=lambda g: (g["start"], g["end"]))
    combined = _logic(logic, states)
    state = belnap.combine("all", [combined, *extra]).name
    if gaps and state == "supported":
        state = _UNKNOWN
    covered = any(p["role"] in ("predicate", "direction") and p["state"] != _UNKNOWN for p in parts)
    coverage = "complete" if not gaps and covered else "partial" if covered else "unverified"
    issues = list(
        dict.fromkeys(
            [g["reason"] for g in gaps] + [p["issue"] for p in parts if p["issue"] and p["role"] != "predicate"]
        )
    )
    if state in ("falsified", "conflicted") and not issues:
        issues.append("expression_" + state)
    return {"state": state, "parts": parts, "unverified": gaps, "coverage": coverage, "issues": issues}


def _statement(name, rows, frame):
    span = rows[0]["span"]
    names = [r["id"] for r in rows]
    logic = frame["logic"] if frame["logic"] is not None else {"all": list(range(len(rows)))}
    current = _side(frame, rows, "current", logic)
    baseline = None
    event = "initial"
    if any(r["event"] == "not_refreshed" for r in rows):
        event = "not_refreshed"
    elif any(r["baseline"] for r in rows):
        baseline = _side(frame, rows, "baseline", logic)
        for old, part in zip(baseline["parts"], current["parts"]):
            part["baseline_state"] = old["state"]
        if baseline["coverage"] != "complete" or current["coverage"] != "complete":
            if baseline["coverage"] == "complete":
                event = "lost_coverage"
            elif current["coverage"] == "complete":
                event = "gained_coverage"
            else:
                event = "not_comparable"
        else:
            event = belnap.transition(belnap.Truth.of(baseline["state"]), belnap.Truth.of(current["state"]))
    changed = event in ("now_false", "now_falsified", "now_supported", "conflicted")
    accepted = all(row["status"] == "accepted" for row in rows)
    # An author can acknowledge a finding or override a field. Neither operation proves the prose.
    supported = current["coverage"] == "complete" and current["state"] == "supported"
    flagged = any(r["disposition"] in ("defer", "reopened") for r in rows)
    for row in rows:
        row.update(statement_id=name, semantic_attention=not supported or changed)
    return {
        "id": name,
        "paragraph": span["paragraph"],
        "line": span["line"],
        "column": span["column"],
        "span_sha256": span["sha256"],
        "check_ids": names,
        "logic": _logic_tree(logic, names),
        **current,
        "baseline_state": baseline["state"] if baseline else None,
        "event": event,
        "changed": changed,
        "monitored": accepted,
        "admissible": bool(accepted and supported and not flagged),
    }


def _logic_tree(node, names):
    if type(node) is int:
        return names[node]
    op, children = next(iter(node.items()))
    return {op: [_logic_tree(child, names) for child in children]}


def annotate(rows, frames):
    groups = groupby(rows, key=lambda r: (r["span"]["line"], r["span"]["column"]))
    statements = [_statement(f"S{i + 1:04}", list(group), frames[i]) for i, (_, group) in enumerate(groups)]
    confirmed = [s for s in statements if s["monitored"]]
    summary = {
        "statements": len(statements),
        "states": dict(Counter(s["state"] for s in statements)),
        "coverage": dict(Counter(s["coverage"] for s in statements)),
        "monitored": len(confirmed),
        "changed": sum(s["changed"] for s in confirmed),
        "attention": sum(not s["admissible"] or s["changed"] for s in confirmed),
        "admissible": sum(s["admissible"] for s in confirmed),
        "unverified_fragments": sum(len(s["unverified"]) for s in statements),
    }
    return statements, summary


def queue(statements, rows, paragraphs):
    """Keep field dispositions separate from unresolved statement findings in the same paragraph."""
    grouped = {p["paragraph"]: p for p in paragraphs}
    index = {r["id"]: r for r in rows}
    for paragraph in paragraphs:
        paragraph["statement_attention"] = []
    for claim in statements:
        if claim["monitored"] and (claim["changed"] or not claim["admissible"]):
            active = [key for key in claim["check_ids"] if index[key]["disposition"] != "acknowledge"]
            if active:
                grouped[claim["paragraph"]]["statement_attention"].append(claim["id"])
