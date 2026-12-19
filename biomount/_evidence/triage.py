"""Plan the next observations without running tools, committing results or placing orders."""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
import math
from pathlib import Path

from . import belnap, execution, gap_planner, predicate_core
from .observation_actions import number, source_context
from .storage import json_bytes


def _location(view, reading):
    """Resolve an archived field back to the input edition, without disclosing a local path."""
    loc = {k: reading[k] for k in ("handle", "path", "key", "column", "tool", "receipt",
                                    "source_sha256", "evidence_type") if k in reading}
    meta = getattr(view, "table_context", {}).get(loc["handle"], {})
    if meta.get("alias"):
        loc["table"] = meta["alias"]
    if meta.get("assembly"):
        loc["assembly"] = meta["assembly"]
    if meta.get("projected"):
        loc["projection_sha256"] = loc["source_sha256"]
        loc["source_sha256"] = meta["current"]
    return loc


def _reading_id(item, contexts):
    field = (*item["path"][:-1], item.get("column", item["path"][-1]))
    return contexts[item["handle"]], field


def _targets(view, members, contexts):
    """Return one locator per physical field, even across thresholds and aliases."""
    seen, targets = set(), []
    for key in members:
        if key not in view.facts:  # Merge adjudication has its own polarity witnesses.
            continue
        fact = view.facts[key]["current"]
        for item in fact["observations"]:
            if fact["state"] == "undetermined" and len(fact["observations"]) > 1 and item["actual"] is not None:
                continue
            token = _reading_id(item, contexts)
            if token not in seen:
                targets.append(_location(view, item))
                seen.add(token)
    return targets


def _witness(view, values, root, bit):
    """A minimal polarity witness, with original field values and receipt pointers."""
    stack, seen, rows = [(root, bit)], set(), []
    while stack:
        key, polarity = stack.pop()
        if (key, polarity) in seen:
            continue
        seen.add((key, polarity))
        op, children = view.plan[key]
        if op == "predicate":
            fact = view.facts[key]["current"]
            row = {"node": key, "state": fact["state"], "observations": fact["observations"]}
            locations = [_location(view, v) for v in fact["observations"]]
            if any("projection_sha256" in loc for loc in locations):
                row["locations"] = locations
            rows.append(row)
        elif op == "not":
            stack.append((children[0], 3 - polarity))
        else:
            hits = [c for c in children if int(values[c]) & polarity]
            require_all = op == "all" and polarity == 1 or op == "any" and polarity == 2
            stack.extend((c, polarity) for c in reversed(hits if require_all else hits[:1]))
    return rows


def _prepare(view, policy, native):
    """Separate evidence-dependent work from the budget selected by a caller."""
    view.public()
    result = gap_planner.result(view, policy, native=native)
    retracted, sensitive = set(result["retracted_claims"]), set(result["sensitive_decisions"])
    conflicts, settled, held, inert, deferred, eligible = [], [], [], [], [], []
    contexts = source_context(view)
    values = None
    for name, row in view.rows.items():
        if row["current"] == "conflicted":
            if values is None:
                states = {k: d["current"]["state"] for k, d in view.facts.items()}
                values = (view.values if hasattr(view, "values") else
                          native.evaluate(view.plan, view.config["roots"], states) if native else
                          belnap.Radar(view.plan, view.config["roots"], states).values)
            root = row["root"]
            witnesses = {side: _witness(view, values, root, bit)
                         for bit, side in ((1, "support"), (2, "refute"))}
            support, refute = ({_reading_id(v, contexts) for r in rows for v in r["observations"]}
                               for rows in witnesses.values())
            # An aggregate conflict label can carry both bits by itself. Do
            # not present that single record as two independent sources.
            overlap = ("same_readings" if support == refute else "overlapping_readings" if support & refute
                       else "distinct_readings")
            conflicts.append({"claim": name, "witness_relation": overlap, **witnesses})
            if name in retracted:
                held.append({"claim": name, "reasons": ["retracted_source"]})
        elif row["current"] in ("supported", "falsified"):
            reasons = []
            if name in retracted:
                reasons.append("retracted_source")
            if name in sensitive:
                reasons.append("can_reopen_decision")
            if reasons:
                held.append({"claim": name, "reasons": reasons})
            else:
                settled.append({"claim": name, "state": row["current"]})

    for a in result["ranking"]:
        if a["effect"] == "inert":
            inert.append(dict(node=a["node"], inert_for=a["inert_for"]))
            continue
        summary = {k: a[k] for k in ("node", "label", "kind", "cost", "decision_bits", "p_no_result",
                                     "bits_per_cost", "gain_method", "members", "prior") if k in a}
        summary["targets"] = _targets(view, a["members"], contexts)
        reasons = a["review_reasons"]
        if reasons:
            held.append(dict(summary, reasons=reasons))
        elif not a["decision_bits"]:
            deferred.append(dict(node=a["node"], reason="no_individual_gain"))
        else:
            eligible.append(summary)

    groups = {"skip_settled": settled, "skip_inert": inert, "conflicts": conflicts, "review": held,
              "defer": deferred}
    return dict(lock_sha256=view.pin, policy_sha256=execution.digest(policy if policy is not None else {}),
                groups=groups, eligible=sorted(eligible, key=gap_planner.value_order),
                actions=len(result["ranking"]), cost_unit=result["cost_unit"])


def _page(data, groups, preview, cursor, snapshot):
    """Navigation only. Always select against the full budget before slicing a section."""
    def token(section, offset):
        return dict(section=section, offset=offset, check=execution.digest([
            "triage-page-v1", snapshot, data["lock_sha256"], data["policy_sha256"], data["constraints"],
            data["counts"], section, offset]))

    section, start = None, 0
    if cursor is not None:
        if not isinstance(cursor, dict):
            raise ValueError("invalid triage cursor")
        section, start = cursor.get("section"), cursor.get("offset")
        if (not isinstance(section, str) or section not in groups or type(start) is not int
                or not 0 <= start < len(groups[section]) or token(section, start) != cursor):
            raise ValueError("different preflight request or invalid page")
        data["page"] = cursor
    data["next_pages"] = []
    # Leave space for metadata in the 64 KiB MCP result. Never split a witness pair.
    remaining = 56 << 10
    for name, items in groups.items():
        data[name] = []
        if section and section != name:
            continue
        end = start
        for row in items[start:start + preview]:
            cost = len(json.dumps(row, allow_nan=False)) + 2
            if cost > remaining:
                if section and end == start:
                    raise ValueError("one entry exceeds the preview limit, use local triage")
                break
            data[name].append(row)
            remaining -= cost
            end += 1
        if end < len(items):
            data["truncated"].append(name)
            data["next_pages"].append(token(name, end))
    return data


def plan(view, policy=None, *, limit=None, fraction=None, budget=None, native=None, preview=None,
         cursor=None, _snapshot=None, _prepared=None):
    """Return an advisory allow-list, with conflicts and unsafe follow-ups held out."""
    view.public()
    if preview is not None and (type(preview) is not int or preview < 1):
        raise ValueError("expected a positive preview length")
    if limit is not None and (type(limit) is not int or not 0 <= limit <= 65536 or fraction is not None):
        raise ValueError("provide a nonnegative integer limit or a fraction")
    if limit is None:
        fraction = number(.10 if fraction is None else fraction, 0, 1)
    if budget is not None:
        budget = number(budget, 0, 1e15)
    prepared = _prepared if _prepared is not None else _prepare(view, policy, native)
    groups = dict(prepared["groups"])
    eligible, selected, deferred = prepared["eligible"], [], list(groups["defer"])
    cap = limit if limit is not None else math.ceil(Decimal(str(fraction)) * len(eligible))
    spent = Decimal(0)
    ceiling = Decimal(str(budget)) if budget is not None else None
    for a in eligible:
        cost = Decimal(str(a["cost"]))
        if len(selected) >= cap:
            deferred.append(dict(node=a["node"], reason="limit"))
        elif ceiling is not None and spent + cost > ceiling:
            deferred.append(dict(node=a["node"], reason="budget"))
        else:
            selected.append(a)
            spent += cost
    groups.update(proceed=selected, defer=deferred)
    data = {"lock_sha256": prepared["lock_sha256"], "policy_sha256": prepared["policy_sha256"],
            "counts": {k: len(v) for k, v in groups.items()}, "actions": prepared["actions"],
            "constraints": dict(limit=limit, fraction=fraction, budget=budget),
            "cost_unit": prepared["cost_unit"], "selected_cost": float(spent),
            "truncated": [], "advisory_only": True}
    if preview is not None:
        return _page(data, groups, preview, cursor, _snapshot)
    if cursor is not None:
        raise ValueError("a cursor requires a preview length")
    return {**data, **groups}


def command(argv):
    parser = argparse.ArgumentParser(prog="bm triage", description=__doc__, allow_abbrev=False)
    start = parser.add_mutually_exclusive_group(required=True)
    start.add_argument("--locked", type=Path, help="recheck live sources against a public session lock")
    start.add_argument("--snapshot", help="trusted SHA-256 for a frozen cache snapshot, without live source reads")
    parser.add_argument("--expect-lock", help="independently trusted lock SHA-256")
    parser.add_argument("--cache", type=Path, help="local SQLite index to populate or query")
    parser.add_argument("--previous", help="previous snapshot SHA-256 for incremental indexing")
    parser.add_argument("--query", type=Path, help="JSON predicate expression against the selected cache")
    parser.add_argument("--policy", type=Path, help="planning weights, costs, priors and joint outcomes")
    parser.add_argument("--native", type=Path, help="trusted local Rust library chosen by the host")
    count = parser.add_mutually_exclusive_group()
    count.add_argument("--limit", type=int, help="maximum number of actions")
    count.add_argument("--fraction", type=float, help="fraction of eligible checks, default 0.1")
    parser.add_argument("--budget", type=float, help="maximum total cost in the policy's units")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--out", type=Path, help="write the plan to a new file")
    group.add_argument("--verify", type=Path, help="compare the recomputed plan with a saved result")
    opts = parser.parse_args(argv)
    seen = set()
    for arg in argv:
        name = arg.partition("=")[0]
        if name.startswith("--"):
            if name in seen:
                parser.error("repeated option " + name)
            seen.add(name)
    for value in (opts.previous, opts.snapshot, opts.expect_lock):
        if value is not None and not value:
            parser.error("a digest cannot be empty")
    if opts.cache is None and any(x is not None for x in (opts.previous, opts.snapshot, opts.query)):
        parser.error("cache operations require --cache FILE")
    if opts.previous is not None and not opts.locked:
        parser.error("incremental indexing requires --locked")
    if opts.query and any(v is not None for v in (opts.policy, opts.limit, opts.fraction, opts.budget)):
        parser.error("a predicate lookup cannot use a planning policy or budget")
    native = None
    if opts.native:
        from .native_graph import Kernel
        native = Kernel(opts.native)
    options = dict(limit=opts.limit, fraction=opts.fraction, budget=opts.budget, native=native)
    policy = predicate_core._decode(predicate_core._read(opts.policy)) if opts.policy else {}
    if not isinstance(policy, dict):
        raise ValueError("expected a policy object")
    expected = opts.expect_lock
    if opts.locked:
        from . import session_review, study
        raw = study._v2(opts.locked, expected)
        if not raw or not study.is_session(raw):
            raise ValueError("triage requires a named or linked session lock")
        expected = sha256(raw).hexdigest()
    if opts.cache:
        from .epistemic_cache import EvidenceCache
        with EvidenceCache(opts.cache, native=native, readonly=opts.snapshot is not None) as cache:
            if opts.locked:
                index = cache.index(opts.locked, expect_lock=expected, previous=opts.previous)
                snapshot = index["snapshot_sha256"]
            else:
                snapshot = opts.snapshot
            if opts.query:
                query = predicate_core._decode(predicate_core._read(opts.query))
                data = cache.query(snapshot, query, expect_lock=expected)
            else:
                view = cache.open(snapshot, expect_lock=expected)
                data = dict(plan(view, policy, **options), snapshot_sha256=snapshot)
            if opts.locked:
                data["index"] = index
    else:
        view = session_review.load(opts.locked, expected, native=native)
        data = plan(view, policy, **options)
    data["plan_sha256"] = execution.digest(data)
    raw = json_bytes(data)
    if len(raw) > 4 << 20:
        raise ValueError("triage output exceeds 4 MiB, select a smaller study")
    if opts.verify and predicate_core._read(opts.verify) != raw:
        raise ValueError("triage differs from saved plan")
    if opts.out:
        from . import prose_page
        prose_page.write(opts.out, raw.decode())
    print(raw.decode(), end="")
    return 0
