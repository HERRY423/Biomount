"""Local evidence selection and digest-bound proposals for active observation sessions."""

import json
from itertools import islice

from . import (belnap, claim_v3, claims, evidence_session as capture, execution,
               observed_facts, session_review, tool_views as views)
from .projects import json_bytes
from .readset import claim_id


def _sources(owner):
    if not owner._active or capture._ACTIVE.get() is not owner:
        raise ValueError("expected the active session")
    raw = b"".join(capture.log_line(e) for e in owner.events)
    events, objects = session_review._ledger(owner.root.resolve(), capture.digest(raw))
    return observed_facts.Sources(events, objects)


def _entries(obj, path=()):
    if len(path) > 16:
        return
    if isinstance(obj, dict):
        for key, child in obj.items():
            if observed_facts._valid(key) and (path or key != "provenance"):
                yield from _entries(child, (*path, key))
    elif isinstance(obj, list):
        for i, child in enumerate(obj):
            yield from _entries(child, (*path, i))
    elif path and (type(obj) in (bool, int, float) or observed_facts._valid(obj)):
        yield list(path), obj


def fields(owner, handle, *, row=None, offset=0):
    """Return a bounded page. Identifiers depend on the source receipt and exact selection."""
    if type(offset) is not int or not 0 <= offset <= 100000 or not isinstance(handle, str):
        raise ValueError("invalid field request")
    with owner._mutex:
        sources = _sources(owner)
    event = sources.events[handle]
    data = sources.parsed[handle]["current"]
    if event["kind"] == "tool":
        if row is not None:
            raise ValueError("row selection applies to tables only")
        entries = _entries(data)
    else:
        header, rows = data
        _, record = rows[row]
        entries = (([row, k], record[k]) for k in header if k != event["key"])
    page = []
    for path, value in islice(entries, offset, offset + 25):
        if isinstance(value, str) and len(value) > 500:
            value = None
        key = execution.digest([event["sha256"], path])
        page.append(dict(field=key, path=path, value=value))
    return {"handle": handle, "source_sha256": event["current"], "fields": page[:24],
            "next_offset": offset + 24 if len(page) > 24 else None}


def preview(name, root, nodes, sources, plan, facts, row, study, public):
    """Commit only to this subgraph so unrelated reads cannot change an approval."""
    sub = sorted(belnap._reachable(root, plan))
    readings = {k: facts[k] for k in sub if k in facts}
    handles = sorted({ref["handle"] for k in readings for ref in nodes[k]["inputs"]})
    result = {"id": name, "study": study, "public": public, "root": root, "nodes": {k: nodes[k] for k in sub},
              "observations": readings, "receipts": {h: sources.events[h]["sha256"] for h in handles},
              "baseline": row["baseline"], "current": row["current"], "event": row["event"]}
    return {**result, "proposal_sha256": execution.digest(result)}


def prepare(owner, name, expression):
    with owner._mutex:
        root, nodes = owner._compile(name, expression)
        sources = _sources(owner)
        plan, facts, radar = session_review._evaluate(sources, nodes, {name: root})
        result = preview(name, root, nodes, sources, plan, facts, radar["claims"][0], owner.name, owner.public)
        if len(json_bytes(result)) > 65536:
            raise ValueError("narrow the proposal")
        return result


def confirm(owner, proposal, expect, via):
    with owner._mutex:
        # Snapshot mutable caller input. Reparse graph and measurements under the same lock.
        raw = json_bytes(proposal)
        if len(raw) > 65536:
            raise ValueError("oversize proposal")
        item = claims._decode(raw)
        if not isinstance(item, dict) or not isinstance(expect, str) or item.get("proposal_sha256") != expect:
            raise ValueError("unexpected proposal digest")
        if not {"id", "root", "nodes"} <= item.keys() or not isinstance(item["root"], str):
            raise ValueError("invalid proposal")
        name, root, nodes = claim_id(item["id"]), item["root"], item["nodes"]
        if name in owner.roots:
            raise ValueError("duplicate claim name")
        sources = _sources(owner)
        plan, facts, radar = session_review._evaluate(sources, nodes, {name: root})
        expected = preview(name, root, nodes, sources, plan, facts, radar["claims"][0], owner.name, owner.public)
        if json_bytes(item) != json_bytes(expected):
            raise ValueError("proposal differs from the recorded observation")
        owner._commit(name, root, nodes)
        owner.reviewed[name] = {"proposal_sha256": expect, "via": via}
        return {"id": name, "proposal_sha256": expect, "current": item["current"], "confirmed": True}


def check_reviewed(model):
    approved = model.config.get("reviewed", {})
    if not isinstance(approved, dict) or not approved.keys() <= model.rows.keys():
        raise ValueError("invalid proposal receipts")
    for name, receipt in approved.items():
        if (not isinstance(receipt, dict) or set(receipt) != {"proposal_sha256", "via"}
                or receipt["via"] not in ("python", "mcp_form", "table_bridge")):
            raise ValueError("invalid confirmation")
        data = preview(name, model.config["roots"][name], model.config["nodes"],
                       model.sources, model.plan, model.facts, model.rows[name],
                       model.config["name"], model.config["public"])
        if receipt["proposal_sha256"] != data["proposal_sha256"]:
            raise ValueError("proposal confirmation no longer matches")


def schemas():
    string = views.STRING
    handle = {"type": "string", "pattern": "^@e[1-9][0-9]*$"}
    inventory = views.workspace_tool("session_fields", "List scalar fields on one captured tool result.",
        {"handle": handle, "offset": {"type": "integer", "minimum": 0, "maximum": 100000}},
        views.record_schema(handle=handle, source_sha256=string, fields=views.array_of(
            views.record_schema(field=string, path=views.array_of({}), value={})),
            next_offset={"type": ["integer", "null"]}), required=["handle"])
    test = {**views.record_schema(handle=handle, field=string, op={"enum": sorted(set(claims.OPS) - {"in"})},
            value={"type": ["number", "string", "boolean"]}, offset={"type": "integer"}, optional=("offset",)),
            "additionalProperties": False}
    proposal = views.workspace_tool("propose_claim",
        "Preview checks on recorded fields. Confirming the form adds one claim to this private session.",
        {"id": string, "tests": {**views.array_of(test), "minItems": 1, "maxItems": 8},
         "join": {"enum": ["all", "any", "merge"]}}, views.record_schema(
             id=string, proposal_sha256=string, current=string, confirmed={"type": "boolean"}),
        required=["id", "tests"], idempotent=False)
    proposal["annotations"]["readOnlyHint"] = False
    return [inventory, proposal]


def _propose(owner, args, reviews):
    tests, op = args["tests"], args.get("join", "all")
    if (set(args) - {"id", "tests", "join"} or op not in ("all", "any", "merge")
            or not isinstance(tests, list) or not 1 <= len(tests) <= 8):
        raise ValueError
    conditions, descriptions = [], []
    for test in tests:
        if (not isinstance(test, dict) or set(test) - {"handle", "op", "value", "field", "offset"}
                or test["op"] not in claims.OPS or test["op"] == "in"):
            raise ValueError
        handle = test["handle"]
        choices = fields(owner, handle, offset=test.get("offset", 0))
        field, = [x for x in choices["fields"] if x["field"] == test["field"]]
        locator = capture.Field(owner, handle, field["path"])
        conditions.append(locator._test(test["op"], test["value"]))
        descriptions.append([handle, field["path"], test["op"], test["value"], field["value"]])
    expr = conditions[0] if len(conditions) == 1 else owner._join(op, *conditions)
    item = prepare(owner, args["id"], expr)
    summary = {k: item[k] for k in ("id", "current", "proposal_sha256")}
    if not reviews.version:
        return {**summary, "confirmed": False, "review": "elicitation_required", "conditions": descriptions}
    # Show JSON-escaped data. A client response is a local capability, not proof of a person's identity.
    prompt = (f'Add "{item["id"]}" to this private session? Combine with {op}. '
              'Data rows contain handle, field path, operator, expected value, observed value. '
              f'{json.dumps(descriptions, ensure_ascii=True, allow_nan=False)}. '
              f'Result {item["current"]}. SHA-256 {item["proposal_sha256"]}')
    if len(prompt) > 2048:
        raise ValueError("narrow the request")
    refusal = reviews.confirm(prompt, "Add the displayed claim to this private session")
    if refusal:
        return {**summary, "confirmed": False, "review": refusal}
    return confirm(owner, item, item["proposal_sha256"], "mcp_form")


def call(owner, name, args, reviews):
    try:
        if not isinstance(args, dict):
            raise ValueError
        if name == "session_fields" and not set(args) - {"handle", "offset"}:
            value = fields(owner, **args)
        elif name == "propose_claim":
            value = _propose(owner, args, reviews)
        else:
            raise ValueError
        text = json.dumps(value, allow_nan=False)
        if len(text) > 65536:
            raise ValueError
        return {"structuredContent": value, "content": [{"type": "text", "text": text}]}
    except (TypeError, ValueError, OSError, KeyError, IndexError, OverflowError, RecursionError):
        return {"isError": True, "content": [{"type": "text", "text": "Invalid session field or proposal."}]}
