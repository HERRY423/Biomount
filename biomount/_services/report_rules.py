"""Link report spans, evaluate proposed predicates, and lock only author-reviewed checks."""

import csv
import io
from collections import Counter

from . import (
    belnap,
    evidence_session,
    execution,
    observed_facts,
    predicate_core,
    report_extract,
    report_sources,
)
from .snapshots import digest

_RESERVED = {"_check", "_link", "_source", "_row", "_line", "_issue"}
_TABLE = {"key": "_check", "where": {}, "identity": ["_link"], "delimiter": "\t", "check_bh": False}
_SIDES = ("baseline", "current")


def wanted_keys(raw, assembly, decisions, *, legacy=False, scoped=False, possible=(), markers=None, custom=()):
    """Collect possible names before streaming editions. Do not fuzzy-match a gene or a number."""
    if scoped:
        from . import report_scope, report_symbols

        items = report_extract.extract(raw, None, assembly, scoped=True, markers=markers, custom=custom)
        return report_scope.requests(items + report_symbols.requests(possible), decisions)
    wanted = set()
    for span in report_extract.spans(raw, legacy=legacy):
        if "table" in span:
            wanted.update(report_extract._table_key(span, assembly)[0])
            continue
        text = report_extract.plain(span["text"])
        wanted.update(report_extract.selectors(text, set(), assembly)[0])
        wanted.update(("gene", m[0]) for m in report_extract._SYMBOL.finditer(text))
    for decision in decisions.values():
        if decision["rule"]:
            rule = decision["rule"]
            wanted.add((rule["key"], rule["row"]))
    return wanted


def term(name, rule):
    return {"inputs": [{"handle": "@e1", "path": [name, rule["column"]]}], "op": rule["op"], "value": rule["value"]}


def validate(rule, slots):
    if (
        not isinstance(rule, dict)
        or set(rule) != {"source", "key", "row", "column", "op", "value"}
        or not all(
            isinstance(rule[k], str) and 0 < len(rule[k]) <= 256 and rule[k].isprintable()
            for k in ("source", "key", "row", "column", "op")
        )
        or rule["key"] not in report_sources.KEYS
        or rule["source"] not in slots
        or rule["column"] in _RESERVED
        or rule["op"] not in (*predicate_core.OPS, "between", "labels")
    ):
        raise ValueError("expected a complete rule with a known source, key, row, column and comparison")
    _, op, target, numeric = observed_facts.Sources.validate(term("R", rule))
    observed_facts.Sources.check_column(rule["column"], op, target, numeric)
    if type(target) is bool or (rule["column"] in ("AN", "donors", "submitters") and not numeric):
        raise ValueError("use a numeric comparison for counts and exact text for nominal fields")
    if rule["column"] == "stars" and (
        not numeric or any(x not in range(5) for x in (target if op == "between" else [target]))
    ):
        raise ValueError("review star thresholds must be integers from 0 to 4")


def _suggest(item, sources):
    if item["issue"]:
        return None, item["issue"], []
    key, row = item["selectors"][0]
    if len(row) > 256:
        return None, "invalid_identity", []
    column, op, value = item["test"]
    matches, alternatives, entities = [], [], []
    scope = item.get("scope")
    for name, editions in sources.items():
        if any((key, row) in s.index for s in editions.values()):
            entities.append(name)
        applicable = [s for s in editions.values() if s.matches((key, row), scope)]
        if applicable:
            alternatives.append(name)
            if any(column in s.fields for s in (applicable if scope else editions.values())):
                matches.append(name)
    if scope and not alternatives and entities:
        entities = [name for name in entities if any(column in s.fields for s in sources[name].values())] or entities
        if len(entities) > 1:
            return None, "scope_mismatch", entities
        # Preserve the source diagnostic without pointing to a different study's row.
        alternatives = entities
    if not matches and len(alternatives) == 1:
        # Keep the locator and row receipt even if this edition lacks the measured column.
        matches = alternatives
    if len(matches) != 1:
        issue = "ambiguous_source" if matches else "missing_column" if alternatives else "no_matching_row"
        if not sources:
            issue = "no_local_evidence"
        elif any((key, row) in s.excluded for pair in sources.values() for s in pair.values()) and not alternatives:
            issue = "assembly_mismatch"
        elif not alternatives and any((key, row) in s.filtered for pair in sources.values() for s in pair.values()):
            issue = "scope_mismatch"
        elif not alternatives and any(
            s.unreadable_keys((key, row)) for pair in sources.values() for s in pair.values()
        ):
            issue = "invalid_key_cells"
        return None, issue, matches or alternatives
    return {"source": matches[0], "key": key, "row": row, "column": column, "op": op, "value": value}, None, matches


def _observations(rule, sources, anchor, scope=None, scope_issue=None, *, direction=False):
    observations = {}
    for side, edition in sources[rule["source"]].items():
        if scope_issue:
            obs = {"issue": scope_issue, "value": None, "source_sha256": edition.meta["sha256"], "field": None}
        else:
            obs = edition.read(rule, scope, direction=direction)
        if (
            scope
            and anchor is not None
            and obs["issue"]
            and "line" not in obs
            and (
                obs["issue"].startswith("unverified_")
                or obs["issue"].endswith("_mismatch")
                and obs["issue"] != "assembly_mismatch"
            )
        ):
            obs.update(scope_issue=obs["issue"], issue="identity_mismatch")
        if "identity" in obs:
            if obs["issue"] in ("identity_mismatch", "invalid_identity"):
                observations[side] = obs
                continue
            if anchor is None:
                anchor = obs["identity"]
            elif obs["identity"] != anchor:
                obs.update(issue="identity_mismatch", value=None)
        observations[side] = obs
    return observations, anchor


def _projection(rows, side):
    fields = sorted({r["rule"]["column"] for r in rows})
    if len(fields) > 128:
        raise ValueError("too many different report fields")
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(["_check", "_link", "_source", "_row", "_line", "_issue", *fields])
    for r in rows:
        obs = r.get(side) or r["current"]
        writer.writerow(
            [
                r["id"],
                r["link_sha256"],
                obs["source_sha256"],
                obs.get("row_sha256"),
                obs.get("line"),
                obs["issue"],
                *(obs["value"] if f == r["rule"]["column"] else None for f in fields),
            ]
        )
    return stream.getvalue().encode()


def _transition(old, new):
    if old is None:
        return "initial"
    if old["issue"] and new["issue"]:
        return "not_comparable"
    if old["issue"]:
        return "gained_coverage"
    if new["issue"]:
        return "lost_coverage"
    if old["state"] == new["state"] == "undetermined":
        return "unresolved"
    return belnap.transition(belnap.Truth.of(old["state"]), belnap.Truth.of(new["state"]))


def _evaluate(rows):
    if not rows:
        return
    data = {side: _projection(rows, side) for side in _SIDES}
    event = dict(handle="@e1", kind="table", **_TABLE, **{k: digest(v) for k, v in data.items()})
    reader = observed_facts.Sources([event], {digest(v): v for v in data.values()})
    for row in rows:
        facts = reader.evaluate(term(row["id"], row["rule"]))
        for side in _SIDES:
            if row[side] is not None:
                row[side]["state"] = facts[side]["state"]
        old, new = row["baseline"], row["current"]
        event = _transition(old, new)
        paired = old is not None and not (old["issue"] or new["issue"])
        row.update(
            event=event,
            changed=paired and old["state"] != new["state"],
            value_changed=paired and old["value"] != new["value"],
            attention=(event not in ("unchanged", "initial") or new["state"] != "supported"),
        )


def _orient(item, rule, sources, decision):
    """Keep literal measurements unchanged. Only translate the direction word and its implicit test."""
    if "direction" not in item:
        return
    selected = rule or (decision or {}).get("rule")
    if not selected:
        return
    projection = sources[selected["source"]]["current"].mapping
    if not projection or projection.direction != "negative_is_up":
        return
    flip = {">": "<", "<": ">", ">=": "<=", "<=": ">="}
    part = item["direction"]
    part["op"] = flip[part["op"]]
    if item["implicit_direction"]:
        field, op, value = item["test"]
        item["test"] = (field, flip[op], value)
        if rule:
            rule["op"] = flip[op]


def analyze(raw, assembly, sources, decisions, *, legacy=False, frames=None, scoped=False, markers=None):
    symbols = {key for pair in sources.values() for s in pair.values() for kind, key in s.index if kind == "gene"}
    report_pin = digest(raw)
    custom = next((s["current"].custom for s in sources.values()), ())
    items = report_extract.extract(
        raw,
        symbols,
        assembly,
        legacy=legacy,
        frames=frames,
        scoped=scoped,
        markers=markers,
        custom=custom,
        track_direction=any(pair["current"].mapping for pair in sources.values()),
    )
    if decisions.keys() - {item["id"] for item in items}:
        raise ValueError("decision names an unknown report check")
    rows = []
    for item in items:
        name, span = item["id"], item["span"]
        rule, issue, matches = _suggest(item, sources)
        decision = decisions.get(name)
        _orient(item, rule, sources, decision)
        suggestion = {}
        if len(item["selectors"]) == 1:
            key, value = item["selectors"][0]
            suggestion.update(key=key, row=value)
        if item["test"]:
            column, op, target = item["test"]
            suggestion.update(column=column, op=op, value=target)
        row = {
            "id": name,
            "span": span,
            "candidates": matches,
            "suggestion": suggestion,
            "baseline": None,
            "current": None,
            "event": None,
            "changed": False,
            "value_changed": False,
            "attention": True,
            "confirmable": False,
            "reason": "",
            "decision_pin": None,
        }
        anchor = None
        if scoped:
            row["scope"] = item["scope"]
            if item.get("scope_issue") and any(p["current"].mapping for p in sources.values()):
                row["scope_issue"] = item["scope_issue"]
        if "marker" in item:
            row["linked_span_sha256"] = item["marker"]["linked_span_sha256"]
            row["requires_review"] = not decision
        if decision:
            if decision["span_sha256"] != span["sha256"] or decision["choice"] not in ("accept", "reject"):
                raise ValueError("decision does not match the report span")
            rule, anchor, issue = decision["rule"], decision["identity"], None
            row.update(reason=decision["reason"], decision_pin=decision["decision_pin"])
        if decision and decision["choice"] == "reject":
            row.update(status="rejected", attention=False)
        elif rule:
            validate(rule, sources)
            observations, anchor = _observations(
                rule, sources, anchor, item.get("scope"), item.get("scope_issue"), direction="direction" in item
            )
            row.update(observations)
            issues = [o["issue"] for o in observations.values() if o["issue"]]
            can_link = len(issues) < len(observations) and not set(issues).intersection(
                {"identity_mismatch", "invalid_identity", "assembly_mismatch", "ambiguous_row", "ambiguous_value"}
            )
            row.update(status="accepted" if decision else "proposed" if can_link else "unlinked", confirmable=can_link)
            issue = issues[-1] if issues else None
        else:
            row["status"] = "unlinked"
        link = execution.digest([report_pin, span, rule, anchor, row["decision_pin"]]) if rule else None
        if link and row.get("scope"):
            link = execution.digest([link, row["scope"]])
        row.update(rule=rule, issue=issue, identity=anchor, link_sha256=link)
        rows.append(row)
    _evaluate([r for r in rows if r["current"] is not None])
    return rows


def counts(rows):
    statuses = Counter(r["status"] for r in rows)
    spans = {(r["span"]["line"], r["span"]["column"]) for r in rows}
    linked = [r for r in rows if r["status"] in ("accepted", "proposed")]
    confirmed = [r for r in rows if r["status"] == "accepted"]

    def tally(group):
        return {
            "changed": sum(r["changed"] for r in group),
            "attention": sum(r["attention"] for r in group),
            "value_only": sum(r["value_changed"] and not r["changed"] for r in group),
            "events": dict(Counter(r["event"] for r in group)),
            "states": dict(Counter(r["current"]["state"] for r in group)),
        }

    return dict(
        spans=len(spans),
        checks=len(rows),
        linked=len(linked),
        linked_spans=len({(r["span"]["line"], r["span"]["column"]) for r in linked}),
        **{k: statuses[k] for k in ("accepted", "proposed", "unlinked", "rejected")},
        preview=tally([r for r in linked if r["status"] == "proposed"]),
        monitored=tally(confirmed),
    )


def bindings(rows):
    """Use the living report selector vocabulary, without making any observation public."""
    accepted = {r["id"]: r["rule"] for r in rows if r["status"] == "accepted"}
    return {
        "statuses": {name: name for name in accepted},
        "values": {
            name: {"claim": name, "handle": "@e1", "row": name, "column": rule["column"]}
            for name, rule in accepted.items()
        },
    }


def session(root, rows, *, verify=False, pin=None):
    """Only accepted predicates enter the ordinary private session and its dependency graph."""
    rows = [r for r in rows if r["status"] == "accepted"]
    if not rows:
        if pin is not None or (root / "biomount.lock").exists():
            raise ValueError("unexpected evidence session")
        return None
    before, after = (_projection(rows, side) for side in _SIDES)
    if not verify:
        with evidence_session.Session("review", root=root) as owner:
            data = owner._append("table", after, before=before, **_TABLE)
            for r in rows:
                rule = r["rule"]
                owner.claim(r["id"], data[r["id"]][rule["column"]]._test(rule["op"], rule["value"]))
        pin = owner.receipt["sha256"]
    from .session_review import load

    view = load(root / "biomount.lock", pin)
    if (
        view.config["public"]
        or len(view.events) != 1
        or view.events[0]["baseline"] != digest(before)
        or view.events[0]["current"] != digest(after)
        or set(view.rows) != {r["id"] for r in rows}
    ):
        raise ValueError("evidence session does not match report sources")
    from .living_report import _select

    selectors = bindings(rows)["values"]
    for r in rows:
        check = view.rows[r["id"]]
        _, leaf, reading = _select(view, selectors[r["id"]])
        if leaf != check["root"] or reading["identity"] != {"_link": r["link_sha256"]}:
            raise ValueError("report binding differs from the evidence session")
        if (
            execution.digest(view.config["nodes"][check["root"]]) != execution.digest(term(r["id"], r["rule"]))
            or check["baseline"] != (r["baseline"] or r["current"])["state"]
            or check["current"] != r["current"]["state"]
        ):
            raise ValueError("evidence session does not match report checks")
    return pin
