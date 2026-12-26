"""Attach one reproducible, all-fields trace to a matching verdict. Never confer citation rights."""

from collections import Counter

from . import execution, report_scope, report_semantics

DEFINITE = ("supported", "falsified")
VERDICTS = (*DEFINITE, "undetermined", "conflicted")
SCOPE = "bounded_local_rules"


def answer_schema(pin):
    citation = {
        "type": "object",
        "additionalProperties": False,
        "required": ["source_sha256", "line", "fields"],
        "properties": {
            "source_sha256": pin,
            "row_sha256": pin,
            "line": {"type": "integer", "minimum": 1},
            "fields": {
                "type": "array",
                "items": {"type": "string", "minLength": 1, "maxLength": 256},
                "minItems": 1,
                "maxItems": 128,
                "uniqueItems": True,
            },
        },
    }
    return {
        "type": "object",
        "additionalProperties": False,
        "required": ["review_sha256", "span_sha256", "verdict"],
        "properties": {
            "review_sha256": pin,
            "span_sha256": pin,
            "verdict": {"type": "string", "enum": list(VERDICTS)},
            "citation": citation,
        },
    }


def _subset(record, *keys):
    return {k: record[k] for k in keys if k in record}


def _category(claim, rows):
    if claim["state"] == "conflicted" or any(part["state"] == "conflicted" for part in claim["parts"]):
        return "conflicted"
    issues = set(claim["issues"])
    if any(r["status"] == "rejected" for r in rows) or "rule_differs_from_text" in issues:
        return "author_override"
    if "not_refreshed" in issues:
        return "not_refreshed"
    if any(issue.startswith(("ambiguous_", "multiple_")) for issue in issues):
        return "ambiguous"
    if any(
        (issue.endswith("_mismatch") and issue != "direction_mismatch")
        or issue.startswith("unspecified_")
        or (issue.startswith("unverified_") and issue.removeprefix("unverified_") in report_scope.TABLE.values())
        or issue
        in (
            "unverified_join",
            "unverified_scope",
            "undeclared_polarity",
            "unreadable_direction_label",
            "operator_not_allowed",
            "incompatible_unit",
            "incompatible_effect_unit",
            "empty_scope",
        )
        for issue in issues
    ):
        return "inapplicable"
    if any(issue.startswith(("missing_", "no_matching_", "no_local_")) for issue in issues):
        return "missing_evidence"
    if any(issue.startswith(("invalid_", "precision_loss")) for issue in issues):
        return "invalid_input"
    if claim["coverage"] == "partial":
        return "partial"
    if not any(r["rule"] for r in rows):
        return "unparsed"
    return "unverified"


def _trace(report_sha256, claim, rows):
    """Use only evidence already resolved for this exact sentence and edition."""
    if claim["state"] not in DEFINITE or claim["coverage"] != "complete" or claim["unverified"]:
        return None
    if any(part["state"] not in DEFINITE for part in claim["parts"]):
        return None
    checks = []
    first = rows[0]
    for row in rows:
        obs, issue = report_semantics._observation(row, "current")
        if issue or obs["state"] not in DEFINITE or obs["value"] is None or not obs["field"]:
            return None
        if any(row["rule"][k] != first["rule"][k] for k in ("source", "key", "row")):
            return None
        if any(obs[k] != first["current"][k] for k in ("source_sha256", "line", "row_sha256", "identity")):
            return None
        checks.append(
            {
                "id": row["id"],
                "link_sha256": row["link_sha256"],
                **_subset(row["rule"], "column", "op", "value"),
                "field": obs["field"],
                "raw": obs["raw"],
                "observed": obs["value"],
                **_subset(obs, "origin"),
                "state": obs["state"],
            }
        )
    trace = {
        "report_sha256": report_sha256,
        "claim_id": claim["id"],
        **_subset(claim, "span_sha256", "linked_report_sha256", "linked_span_sha256", "state", "logic"),
        "address": _subset(first["span"], "line", "column", "paragraph"),
        **_subset(first["rule"], "source", "key", "row"),
        **_subset(first["current"], "source_sha256", "row_sha256", "line", "identity"),
        "scope": first["scope"],
        "fields": sorted({c["field"] for c in checks}),
        "checks": checks,
        "interpretation": [
            _subset(
                p,
                "role",
                "start",
                "end",
                "check_ids",
                "state",
                "op",
                "threshold",
                "expected",
                "precision",
                "literal",
                "tolerance",
                "rounding",
            )
            for p in claim["parts"]
            if p["role"] != "subject"
        ],
    }
    return trace


def annotate(report_sha256, statements, index, semantic):
    """Keep stored receipts compact. Materialize the trace from locked checks at the boundary."""
    counts = Counter()
    for claim in statements:
        rows = [index[key] for key in claim["check_ids"]]
        trace = _trace(report_sha256, claim, rows)
        category = trace["state"] if trace else _category(claim, rows)
        claim.update(verification=category, trace_sha256=execution.digest(trace) if trace else None)
        # A true branch of OR can mask a conflicted operand. Never issue a citation
        # until every operand can be traced to the same unambiguous record.
        if claim["admissible"] and not trace:
            claim["admissible"] = False
            semantic["admissible"] -= 1
            semantic["attention"] += int(not claim["changed"])
            for row in rows:
                row["semantic_attention"] = True
        counts[category] += 1
    return dict(counts)


def _inspection(row, sources, carried):
    """Use a unique, applicable current row only. Withhold on ambiguous, stale or partial matches."""
    if row["issue"] != "no_explicit_rule" or "key" not in row["suggestion"] or row.get("scope_issue"):
        return
    key = (row["suggestion"]["key"], row["suggestion"]["row"])
    scope = row.get("scope", {})
    candidates = [(slot, pair["current"]) for slot, pair in sources.items() if pair["current"].matches(key, scope)]
    if len(candidates) != 1 or candidates[0][0] in carried:
        return
    slot, edition = candidates[0]
    hint = edition.inspection(key, scope)
    if hint:
        row["inspection"] = dict(source=slot, **hint)


def route(statements, index, sources, carried):
    """Separate a complete contradiction from gaps. Fallback reading never supplies a trace."""
    counts = Counter()
    for claim in statements:
        verdict = claim["verification"]
        issues = set(claim["issues"])
        for key in claim["check_ids"]:
            obs = index[key]["current"]
            if obs and obs["issue"]:
                issues.add(obs["issue"])
        if verdict == "falsified":
            action = "review_contradiction"
        elif verdict == "supported":
            action = "check_citation_gate"
        elif verdict == "conflicted":
            action = "resolve_conflict"
        elif verdict == "inapplicable":
            action = "check_applicability"
        elif verdict == "ambiguous":
            action = "disambiguate_source"
        elif "missing_value" in issues:
            action = "withhold_missing_value"
        elif "missing_column" in issues:
            action = "check_column_mapping"
        elif verdict == "missing_evidence":
            action = "find_missing_evidence"
        elif verdict == "not_refreshed":
            action = "refresh_source"
        elif verdict in ("unparsed", "invalid_input"):
            action = "inspect_source_table"
        else:
            action = "review_unverified_text"
        if verdict == "unparsed" and len(claim["check_ids"]) == 1:
            _inspection(index[claim["check_ids"][0]], sources, carried)
        claim["next_action"] = action
        counts[action] += 1
    return dict(counts)


def preview(report_sha256, claim, rows, *, excerpts):
    if not claim.get("trace_sha256"):
        return None
    trace = _trace(report_sha256, claim, rows)
    if not trace or execution.digest(trace) != claim["trace_sha256"]:
        raise ValueError("trace does not match the reviewed statement")
    if not excerpts:
        trace = _subset(
            trace,
            "report_sha256",
            "linked_report_sha256",
            "linked_span_sha256",
            "claim_id",
            "span_sha256",
            "state",
            "logic",
            "address",
            "source_sha256",
            "row_sha256",
            "line",
        )
        trace["check_ids"] = claim["check_ids"]
    return dict(trace, trace_sha256=claim["trace_sha256"])


def _pin(value):
    from .review_bundle import _pin

    return _pin(value)


def _citation(item):
    if not isinstance(item, dict) or not {"source_sha256", "line", "fields"} <= item.keys() <= {
        "source_sha256",
        "line",
        "fields",
        "row_sha256",
    }:
        raise ValueError("expected a source pin, line and field names")
    _pin(item["source_sha256"])
    if "row_sha256" in item:
        _pin(item["row_sha256"])
    fields = item["fields"]
    if (
        type(item["line"]) is not int
        or item["line"] < 1
        or not isinstance(fields, list)
        or not 1 <= len(fields) <= 128
        or not all(isinstance(k, str) and 0 < len(k) <= 256 and k.isprintable() for k in fields)
        or len(set(fields)) != len(fields)
    ):
        raise ValueError("expected a positive source line and distinct fields")


def _audit(citation, trace, excerpts):
    if not citation:
        return ["missing_citation"]
    if not trace:
        return ["unverified_citation"]
    issues = []
    if citation["source_sha256"] != trace["source_sha256"]:
        issues.append("wrong_source")
    if citation["line"] != trace["line"] or citation.get("row_sha256", trace["row_sha256"]) != trace["row_sha256"]:
        issues.append("wrong_row")
    # Do not offer a column-name oracle when the host has withheld the underlying fields.
    if excerpts:
        expected, given = set(trace["fields"]), set(citation["fields"])
        if expected - given:
            issues.append("missing_fields")
        if given - expected:
            issues.append("extra_fields")
    else:
        issues.append("fields_redacted")
    return issues


def compare(pin, report_sha256, claim, rows, answer, *, excerpts):
    """A reader's verdict is immutable. A discrepancy sends both sides back for review."""
    if "verification" not in claim:
        raise ValueError("upgrade this review before attaching evidence")
    if (
        not isinstance(answer, dict)
        or set(answer)
        not in ({"review_sha256", "span_sha256", "verdict"}, {"review_sha256", "span_sha256", "verdict", "citation"})
        or answer["verdict"] not in VERDICTS
    ):
        raise ValueError("expected a verdict, review and statement pins, and optional citation")
    if answer["review_sha256"] != pin or answer["span_sha256"] != claim["span_sha256"]:
        raise ValueError("statement or review pin mismatch")
    if "citation" in answer:
        _citation(answer["citation"])
    trace = preview(report_sha256, claim, rows, excerpts=excerpts)
    if not trace:
        status = "unverified"
    elif answer["verdict"] not in DEFINITE:
        status = "abstained"
    elif answer["verdict"] != claim["state"]:
        status = "disagreement"
    elif any(r["disposition"] in ("defer", "reopened") for r in rows):
        status = "pending_review"
    else:
        status = "attached"
    result = {
        "claim_id": claim["id"],
        "review_sha256": pin,
        "span_sha256": claim["span_sha256"],
        "answer_sha256": execution.digest({"claim_id": claim["id"], "answer": answer}),
        "verdict": answer["verdict"],
        "state": claim["state"],
        "coverage": claim["coverage"],
        "verification": claim["verification"],
        **_subset(claim, "next_action"),
        "issues": claim["issues"],
        "status": status,
        "citation_issues": _audit(answer.get("citation"), trace, excerpts),
        "attachment": dict(trace, review_sha256=pin, purpose="review_only") if status == "attached" else None,
        "comparison": trace if status == "disagreement" else None,
    }
    if excerpts and "citation" in answer:
        result["submitted_citation"] = answer["citation"]
    return result


def batch(pin, view, index, payload, *, excerpts):
    if "verification" not in view["summary"]:
        raise ValueError("upgrade this review before attaching evidence")
    if (
        not isinstance(payload, dict)
        or set(payload) != {"review_sha256", "answers"}
        or payload["review_sha256"] != pin
        or not isinstance(payload["answers"], list)
        or len(payload["answers"]) > len(view["statements"])
    ):
        raise ValueError("expected a batch of answers for this review pin")
    submitted = {}
    for item in payload["answers"]:
        if (
            not isinstance(item, dict)
            or not isinstance(item.get("claim_id"), str)
            or item["claim_id"] in submitted
            or "review_sha256" in item
        ):
            raise ValueError("provide one answer per claim ID")
        key = item["claim_id"]
        submitted[key] = dict({k: v for k, v in item.items() if k != "claim_id"}, review_sha256=pin)
    results = []
    for claim in view["statements"]:
        answer = submitted.pop(claim["id"], None)
        if answer is None:
            results.append(
                {"claim_id": claim["id"], "span_sha256": claim["span_sha256"], "status": "omitted", "attachment": None}
            )
            continue
        rows = [index[k] for k in claim["check_ids"]]
        results.append(compare(pin, view["report"]["sha256"], claim, rows, answer, excerpts=excerpts))
    if submitted:
        raise ValueError("unknown pinned statement")
    return {
        "report_sha256": view["report"]["sha256"],
        "answers_sha256": execution.digest(payload),
        "summary": dict(Counter(a["status"] for a in results)),
        "citation_issues": dict(Counter(issue for a in results for issue in a.get("citation_issues", []))),
        "results": results,
    }


def needs_review(batch):
    """A missing citation can be supplied automatically. A wrong one needs explicit review."""
    return any(
        item["status"] != "attached" or set(item["citation_issues"]) - {"missing_citation"}
        for item in batch["results"]
    )


def _receipt(expected, response):
    if response is None:
        return "missing", None
    try:
        pin = execution.digest(response)
    except (TypeError, ValueError, RecursionError):
        return "mismatch", None
    return ("verified", pin) if execution.digest(expected) == pin else ("mismatch", None)


def audit(batch, receipts, inspect, *, prefetched):
    """Compare host-observed replies to local replay. Only the host can attest to collection."""
    if type(prefetched) is not bool or not isinstance(receipts, list) or len(receipts) > len(batch["results"]):
        raise ValueError("expected a receipt list and a boolean prefetch setting")
    received = {}
    for record in receipts:
        if (
            not isinstance(record, dict)
            or set(record) != {"claim_id", "response"}
            or not isinstance(record["claim_id"], str)
            or record["claim_id"] in received
        ):
            raise ValueError("expected one response per requested claim ID")
        received[record["claim_id"]] = record["response"]
    items, retry, unanswered = [], [], []
    for item in batch["results"]:
        key = item["claim_id"]
        expected = inspect(key)
        if item["status"] == "omitted":
            unanswered.append(key)
        elif not prefetched:
            expected["delivery"] = item
        status, digest = _receipt(expected, received.pop(key, None))
        if status != "verified":
            retry.append(key)
        items.append(
            {
                "claim_id": key,
                "span_sha256": item["span_sha256"],
                "receipt": status,
                "response_sha256": digest,
                "answer_status": item["status"],
            }
        )
    if received:
        raise ValueError("unexpected receipt claim ID")
    return {
        "report_sha256": batch["report_sha256"],
        "answers_sha256": batch["answers_sha256"],
        "prefetched": prefetched,
        "results": items,
        "expected": len(items),
        "verified": len(items) - len(retry),
        "answered": len(items) - len(unanswered),
        "retry_ids": retry,
        "unanswered_ids": unanswered,
        "delivery_complete": not (retry or unanswered),
    }
