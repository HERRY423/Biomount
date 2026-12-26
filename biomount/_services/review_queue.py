"""Separate approval of a rule from resolution of a finding about that rule."""

from . import execution


def signature(row):
    """Moving a row in an otherwise identical release need not reopen a decision."""
    obs = row["current"] or {}
    return execution.digest(
        [
            row["span"]["sha256"],
            row["rule"],
            row["identity"],
            row["issue"] if not obs else None,
            *(obs.get(k) for k in ("identity", "state", "issue", "value")),
        ]
    )


def attach(rows, followups):
    """One editorial task per paragraph, retaining the individual evidence trails."""
    if followups.keys() - {r["id"] for r in rows}:
        raise ValueError("unknown follow-up check")
    paragraphs = {}
    for r in rows:
        note = followups.get(r["id"])
        if note and note["choice"] not in ("defer", "acknowledge", "open"):
            raise ValueError("invalid follow-up")
        reopened = bool(
            note and note["choice"] != "open" and (note.get("reopened") or note["observation"] != signature(r))
        )
        if reopened or note and note["choice"] == "open":
            r["attention"] = True
        elif note:
            r["attention"] = note["choice"] != "acknowledge"
        r["followup"] = note
        r["reopened"] = reopened
        r["disposition"] = "reopened" if reopened else note["choice"] if note else "open" if r["attention"] else "clear"
        p = r["span"]["paragraph"]
        entry = paragraphs.setdefault(
            p,
            {
                "paragraph": p,
                "line": r["span"]["line"],
                "checks": [],
                "changed": [],
                "attention": [],
                "unlinked": [],
                "reopened": [],
            },
        )
        entry["checks"].append(r["id"])
        if r["status"] == "unlinked":
            entry["unlinked"].append(r["id"])
        if r["status"] == "accepted":
            for flag in ("changed", "attention", "reopened"):
                if r[flag]:
                    entry[flag].append(r["id"])
    return list(paragraphs.values())


def record(plan, row, choice, pin, reason):
    if choice == "acknowledge" and row["status"] != "accepted":
        raise ValueError("only a monitored observation can be acknowledged")
    if row["status"] == "rejected" or not reason.strip():
        raise ValueError("a follow-up requires an active check and a reason")
    plan["followups"][row["id"]] = {
        "choice": choice,
        "reason": reason,
        "review_sha256": pin,
        "observation": signature(row),
    }


def carry(plan, rows, pin):
    """Keep outstanding work open even when the next edition repeats the new value."""
    for row in rows:
        name = row["id"]
        if row["reopened"]:
            # A later reversion cannot acknowledge the intervening change on behalf of the reviewer.
            plan["followups"][name]["reopened"] = True
        elif name not in plan["followups"] and row["status"] == "accepted" and row["attention"]:
            record(plan, row, "open", pin, "Outstanding review from the preceding edition")
