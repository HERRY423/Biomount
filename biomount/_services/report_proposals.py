"""Suggest narrow, reversible edits and replay the complete manuscript before showing them."""

import re
from decimal import ROUND_HALF_UP, Decimal, InvalidOperation, localcontext

from . import execution, report_extract, report_rules, report_semantics, review_queue
from .snapshots import digest

_DIRECTIONS = (
    ("upregulated", "downregulated"),
    ("up-regulated", "down-regulated"),
    ("up regulated", "down regulated"),
    ("upregulation", "downregulation"),
    ("up-regulation", "down-regulation"),
    ("up regulation", "down regulation"),
    ("increased", "decreased"),
    ("increase", "decrease"),
    ("higher", "lower"),
    ("up", "down"),
    ("上调", "下调"),
    ("增加", "减少"),
    ("升高", "降低"),
    ("上升", "下降"),
    ("更高", "更低"),
    ("↑", "↓"),
)
_REVERSE = {word: pair[1 - i] for pair in _DIRECTIONS for i, word in enumerate(pair)}
_COMPLEMENT = {
    "<": ">=",
    ">=": "<",
    ">": "<=",
    "<=": ">",
    "≤": ">",
    "≥": "<",
    "小于": "大于等于",
    "大于等于": "小于",
    "大于": "小于等于",
    "小于等于": "大于",
}
_NUMERIC = {"log2FoldChange", "baseMean", "FDR", "padj", "pvalue", "q_value"}


def _value(literal, raw, percent, printed):
    """Keep an author's decimal precision. Never interpolate untrusted strings into Markdown."""
    value = Decimal(raw)
    with localcontext() as context:
        context.prec = 100
        if percent:
            value = value.scaleb(2)
        if printed:
            if "e" in literal.lower():
                return None
            quantum = Decimal(literal)
            value = value.quantize(quantum, rounding=ROUND_HALF_UP)
            if value == 0 and Decimal(raw) != 0:
                return None
            text = format(value, "f")
        else:
            text = str(value)
    if re.fullmatch(report_extract._NUMBER, text):
        return text
    return None


def _extra(row):
    column = row["rule"]["column"]
    declaration = row["current"].get("origin", {}).get("declaration")
    if declaration and column not in report_extract._MEASURES.values():
        return ((column, declaration["type"], declaration["unit"]),)
    return ()


def _numeric(part, row):
    rule, text = row["rule"], part["text"]
    if (rule["column"] not in _NUMERIC and not _extra(row)) or "tolerance" in part:
        return None
    prefix = ""
    if "table" in row["span"]:
        bare = re.fullmatch(report_extract._NUMBER + r"(?:\s*[%％])?", text)
        prefix = rule["column"] + (" ==" if bare else " ")
    match = report_extract.vocabulary(_extra(row))[0].fullmatch(prefix + text)
    if not match:
        return None
    if match[2] in _COMPLEMENT:
        group, replacement = 2, _COMPLEMENT[match[2]]
    elif rule["op"] == "==" or part.get("precision") == "reported":
        try:
            replacement = _value(match[3], row["current"]["raw"], match[4], rule["op"] == "between")
        except InvalidOperation:
            return None
        if rule["op"] == "==" and match[2] == "=" and replacement and "." in replacement:
            # A single '=' before an integer is exact. Retain exactness when the new
            # literal has decimal places and would otherwise acquire a tolerance.
            separator = text[match.end(2) - len(prefix) : match.start(3) - len(prefix)]
            return match.start(2) - len(prefix), match.end(3) - len(prefix), "==" + separator + replacement
        group = 3
    else:
        return None
    if replacement:
        return match.start(group) - len(prefix), match.end(group) - len(prefix), replacement
    return None


def _change(part, row):
    if part["role"] == "predicate":
        return _numeric(part, row)
    if part["role"] != "direction" or part["op"] not in ("<", ">") or row["current"]["value"] == 0:
        return None
    text = part["text"]
    word = _REVERSE.get(text.lower())
    if not word:
        return None
    if text.isupper():
        word = word.upper()
    elif text.istitle():
        word = word.title()
    return 0, len(text), word


def _candidate(claim, index):
    if claim["verification"] != "falsified" or not claim["trace_sha256"]:
        return None
    logic = claim["logic"]
    if isinstance(logic, dict) and ("all" not in logic or any(not isinstance(k, str) for k in logic["all"])):
        return None
    rows = [index[k] for k in claim["check_ids"]]
    if len({r["rule"]["column"] for r in rows}) != len(rows) or any(
        r["disposition"] in ("reopened", "defer") or (r["rule"]["column"] not in _NUMERIC and not _extra(r))
        for r in rows
    ):
        return None
    before = rows[0]["span"]["text"]
    edits = []
    for part in claim["parts"]:
        if part["state"] == "supported":
            continue
        if len(part["check_ids"]) != 1:
            return None
        key = part["check_ids"][0]
        replacement = _change(part, index[key])
        if not replacement:
            return None
        start, end, word = replacement
        a, b = part["start"] + start, part["start"] + end
        if not 0 <= start < end <= len(part["text"]) or edits and a < edits[-1]["end"]:
            return None
        edits.append(
            {"start": a, "end": b, "before": before[a:b], "after": word, "check_id": key, "reason": part["issue"]}
        )
    if not edits:
        return None
    after = before
    for edit in reversed(edits):
        after = after[: edit["start"]] + edit["after"] + after[edit["end"] :]
    if len(after) > 4096 or after == before:
        return None
    return {
        "claim_id": claim["id"],
        "span_sha256": claim["span_sha256"],
        "trace_sha256": claim["trace_sha256"],
        "edits": edits,
        "replacement": after,
        "replacement_sha256": digest(after.encode()),
    }


def _replace(raw, statements, choices):
    """Apply original code-point offsets right to left. Preserve BOM, line endings and all other bytes."""
    lines = raw.decode("utf-8-sig").splitlines(keepends=True)
    for claim in reversed(statements):
        if claim["id"] not in choices:
            continue
        item = choices[claim["id"]]
        n, start = claim["line"] - 1, claim["column"] - 1
        text = lines[n]
        end = start + item["length"]
        if digest(text[start:end].encode()) != item["span_sha256"]:
            raise ValueError("proposal no longer matches the addressed text")
        lines[n] = text[:start] + item["replacement"] + text[end:]
    return (b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + "".join(lines).encode()


def _same_evidence(previous, after):
    return (
        all(previous["rule"][key] == after["rule"][key] for key in ("source", "key", "row", "column"))
        and previous["scope"] == after["scope"]
        and all(
            previous["current"][k] == after["current"][k]
            for k in ("source_sha256", "line", "row_sha256", "field", "identity", "raw")
        )
    )


def annotate(raw, plan, sources, statements, index):
    """Re-parse the resulting prose and require full support at the same original evidence address."""
    candidates = {}
    for claim in statements:
        proposal = _candidate(claim, index)
        claim["proposal"] = None
        if proposal:
            proposal["length"] = len(index[claim["check_ids"][0]]["span"]["text"])
            candidates[claim["id"]] = proposal
    if not candidates:
        return 0
    target = _replace(raw, statements, candidates)
    frames = []
    try:
        markers = None
        if "markers" in plan:
            from . import report_symbols

            custom = next((s["current"].custom for s in sources.values()), ())
            markers = report_symbols.resolve(report_symbols.candidates(target, plan["assembly"], custom), sources)
        rows = report_rules.analyze(target, plan["assembly"], sources, {}, scoped=True, frames=frames, markers=markers)
    except ValueError:
        # A replacement that exceeds the input limits must not prevent review of the original.
        return 0
    review_queue.attach(rows, {})
    replayed, _ = report_semantics.annotate(rows, frames)
    if len(replayed) != len(statements):
        return 0
    updated = {r["id"]: r for r in rows}
    count = 0
    for claim, other in zip(statements, replayed):
        proposal = candidates.get(claim["id"])
        if not proposal or other["span_sha256"] != proposal["replacement_sha256"] or other["line"] != claim["line"]:
            continue
        if (
            other["coverage"] != "complete"
            or other["state"] != "supported"
            or len(other["check_ids"]) != len(claim["check_ids"])
        ):
            continue
        if not all(_same_evidence(index[a], updated[b]) for a, b in zip(claim["check_ids"], other["check_ids"])):
            continue
        proposal.update(rechecked_state="supported", requires_review=True)
        claim["proposal"] = dict(proposal, proposal_sha256=execution.digest(proposal))
        count += 1
    return count


def apply(raw, result, selection):
    """Resolve IDs only in the already replayed parent. Never accept caller-provided replacement text."""
    if not isinstance(selection, (list, tuple)) or not selection or not all(isinstance(s, str) for s in selection):
        raise ValueError("select at least one statement ID with a rechecked proposal")
    selected = set(selection)
    choices = {c["id"]: c["proposal"] for c in result["statements"] if c["id"] in selected and c.get("proposal")}
    if len(choices) != len(selection):
        raise ValueError("unknown, duplicate or unavailable proposal")
    target = _replace(raw, result["statements"], choices)
    records = [
        {k: item[k] for k in ("claim_id", "span_sha256", "trace_sha256", "replacement_sha256", "proposal_sha256")}
        for item in choices.values()
    ]
    return target, records
