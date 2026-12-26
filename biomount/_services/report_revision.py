"""Match reviews across edits without copying deleted prose or binding by row number."""

import re
from collections import Counter, defaultdict

from . import execution
from .snapshots import digest

CONTINUOUS = ("retained", "moved")


def _sections(raw, rows):
    """The complete ATX path and front matter scope a claim, even under identical subheadings."""
    lines = raw.decode("utf-8-sig").splitlines()
    wanted = {r["span"]["line"] for r in rows}
    context, path, front = {}, [], []
    in_front = bool(lines and lines[0].strip() == "---")
    fence = ""
    current = None
    metadata, lead = execution.digest([]), None
    for n, line in enumerate(lines, 1):
        stripped = line.strip()
        if in_front:
            front.append(line)
            in_front = n == 1 or stripped not in ("---", "...")
            if not in_front:
                metadata = execution.digest(front)
        elif fence:
            if stripped.startswith(fence) and not stripped.strip(fence[0]):
                fence = ""
        elif match := re.match(r"`{3,}|~{3,}", stripped):
            fence = match[0]
        elif not stripped:
            if lead:
                current, lead = None, None
        elif (heading := re.match(r"^(#{1,6})\s", stripped)) or (
            n < len(lines) and re.fullmatch(r"(?:=+|-+)", lines[n].strip())
        ):
            level = len(heading[1]) if heading else (1 if lines[n].strip().startswith("=") else 2)
            lead = None
            path = [(i, title) for i, title in path if i < level]
            path.append((level, digest(stripped.encode())))
            current = None
        if n in wanted:
            if current is None:
                current = execution.digest([metadata, path, lead])
            context[n] = current
            if stripped.endswith((":", "：")):
                lead, current = digest(stripped.encode()), None
    return context


def _keys(raw, rows, scoped):
    context = _sections(raw, rows)
    for row in rows:
        span = row["span"]
        table = span.get("table", {})
        # Include the inferred operator and target even when the author later adjusted a predicate.
        suggestion = row["suggestion"]
        field = [suggestion.get(key) for key in ("column", "op", "value")]
        text = span["sha256"]
        key = execution.digest([context[span["line"]], text, table.get("header_sha256"), table.get("column"), field])
        topic = None
        if "row" in suggestion and field[0]:
            topic = (suggestion["key"], suggestion["row"], field[0])
            if scoped:
                topic += (
                    execution.digest(row.get("scope", {})),
                    context[span["line"]],
                    table.get("header_sha256"),
                    table.get("column"),
                )
        yield (key, (text, table.get("column")), topic)


def _index(keys):
    tables = [defaultdict(list) for _ in range(3)]
    for i, group in enumerate(keys):
        for table, key in zip(tables, group):
            if key is not None:
                table[key].append(i)
    return tables


def _receipt(row):
    return {
        "id": row["id"],
        "line": row["span"]["line"],
        "span_sha256": row["span"]["sha256"],
        "status": row["status"],
    }


def align(pin, old_raw, before, raw, after, *, scoped=False):
    """Only a bijection of unchanged, context-bound predicates may inherit editorial decisions."""
    old, new = list(_keys(old_raw, before, scoped)), list(_keys(raw, after, scoped))
    previous, current = _index(old), _index(new)
    matches, accounted = [], set()
    for row, keys in zip(after, new):
        match = {"id": row["id"], "status": "added"}
        for level, key in enumerate(keys):
            candidates = previous[level].get(key)
            if not candidates:
                continue
            if len(candidates) != 1 or len(current[level][key]) != 1:
                match.update(
                    status="ambiguous",
                    candidate_count=len(candidates),
                    candidates=[before[i]["id"] for i in candidates[:8]],
                )
                break
            prior = before[candidates[0]]
            moved = any(prior["span"][k] != row["span"][k] for k in ("line", "column", "paragraph"))
            status = ("moved" if moved else "retained", "context_changed", "edited")[level]
            if scoped and level == 0:
                changed = (
                    prior["scope"] != row["scope"] or prior.get("linked_span_sha256") != row.get("linked_span_sha256")
                    if "scope" in prior
                    else prior["identity"] != row["identity"] or prior["rule"] != row["rule"]
                )
                if changed:
                    status = "context_changed"
            match.update(
                status=status,
                previous_id=prior["id"],
                previous_line=prior["span"]["line"],
                previous_span_sha256=prior["span"]["sha256"],
                previous_source=(prior["rule"] or {}).get("source"),
                previous_status=prior["status"],
            )
            if prior.get("requires_review"):
                match["pending_review"] = True
            accounted.add(prior["id"])
            break
        matches.append(match)
    removed = [_receipt(row) for row in before if row["id"] not in accounted]
    summary = dict(Counter(m["status"] for m in matches), removed=len(removed))
    return {
        "parent_sha256": pin,
        "previous_report_sha256": digest(old_raw),
        "report_sha256": digest(raw),
        "summary": summary,
        "matches": matches,
        "removed": removed,
    }


def transfer(plan, revision):
    plan["revision"] = revision
    for field in ("decisions", "followups"):
        previous = plan[field]
        plan[field] = {
            m["id"]: previous[m["previous_id"]]
            for m in revision["matches"]
            if m["status"] in CONTINUOUS and m["previous_id"] in previous
        }


def attach(plan, rows):
    revision = plan.get("revision")
    if not revision:
        return
    if revision["report_sha256"] != plan["report"]["sha256"] or len(revision["matches"]) != len(rows):
        raise ValueError("revision does not describe this report")
    for row, match in zip(rows, revision["matches"]):
        if match["id"] != row["id"]:
            raise ValueError("invalid revision check")
        pending = match["status"] not in CONTINUOUS or match.get("pending_review", False)
        row["requires_review"] = bool((pending or row.get("requires_review")) and row["id"] not in plan["decisions"])
        row["revision_status"] = match["status"]
        if row["requires_review"]:
            row["attention"] = True


def link_statements(result, revision):
    """Keep prior statement outcomes independent from the next release of the evidence."""
    prior = {k: claim for claim in result.get("statements", []) for k in claim["check_ids"]}
    for match in revision["matches"]:
        old = prior.get(match.get("previous_id"))
        if old:
            match.update(
                previous_statement=old["id"],
                previous_state=old["state"],
                previous_coverage=old["coverage"],
                previous_check_count=len(old["check_ids"]),
                previous_verification=old.get("verification"),
            )


def _outcome(before, after):
    if after["coverage"] != "complete":
        return "lost_coverage" if before["coverage"] == "complete" else "unresolved"
    if before["coverage"] != "complete":
        return "gained_coverage"
    if before["verification"] != before["state"] or after["verification"] != after["state"]:
        # In particular, true OR conflicted has a Boolean value, but does not resolve the conflict.
        return "unresolved"
    if before["state"] == "falsified":
        if after["state"] == "supported":
            return "resolved"
        if after["state"] == "falsified":
            return "remaining"
    if before["state"] == "supported" and after["state"] == "falsified":
        return "introduced"
    return "unchanged" if before["state"] == after["state"] else "unresolved"


def recheck(plan, statements, index):
    """Describe outcomes relative to the manuscript parent, separately from data transitions."""
    revision = plan["revision"]
    matches = {m["id"]: m for m in revision["matches"]}
    applied = {item["claim_id"]: item for item in revision.get("applied", [])}
    counts = Counter()
    for claim in statements:
        selection = applied.pop(claim["id"], None)
        links = [matches[k] for k in claim["check_ids"]]
        ids = {m.get("previous_statement") for m in links}
        before = None
        if selection:
            if selection["replacement_sha256"] != claim["span_sha256"]:
                raise ValueError("proposal replacement does not describe this report")
            if plan["parent_sha256"] == revision["parent_sha256"] and (
                claim["verification"] != "supported"
                or claim["monitored"]
                or not all(index[key].get("requires_review") for key in claim["check_ids"])
            ):
                raise ValueError("applied edits require a fully rechecked statement with fresh author decisions")
            before = {
                "id": claim["id"],
                "state": "falsified",
                "verification": "falsified",
                "coverage": "complete",
                "span_sha256": selection["span_sha256"],
            }
        elif (
            len(ids) == 1
            and None not in ids
            and all(m["status"] != "context_changed" for m in links)
            and len(links) == links[0]["previous_check_count"] == len({m["previous_id"] for m in links})
        ):
            m = links[0]
            before = {
                "id": m["previous_statement"],
                "state": m["previous_state"],
                "verification": m["previous_verification"],
                "coverage": m["previous_coverage"],
                "span_sha256": m["previous_span_sha256"],
            }
        outcome = _outcome(before, claim) if before else "unmatched"
        claim["recheck"] = {"previous": before, "outcome": outcome, "applied": bool(selection)}
        counts[outcome] += 1
    if applied:
        raise ValueError("unknown applied statement")
    return dict(counts)
