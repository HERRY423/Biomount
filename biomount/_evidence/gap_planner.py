"""Counterfactual replay over verified evidence. No observation or receipt is modified."""

import argparse
import json
import math
from pathlib import Path

from . import belnap, execution
from .belnap import Truth
from .observation_actions import KINDS, source_context
from .predicate_core import _cell
from .storage import json_bytes

OPEN = (Truth.undetermined, Truth.conflicted)


def _minimize(plans, prices):
    # Keep only inclusion-minimal sets. A shared check is paid for once.
    kept = []
    for keys in sorted(set(plans), key=lambda s: (len(s), sorted(s))):
        if not any(item <= keys for item in kept):
            kept.append(keys)
    return sorted(kept, key=lambda s: (math.fsum(prices[k]["cost"] for k in s), len(s), sorted(s)))


def _cover(choices, prices):
    frontier = [frozenset()]
    for sets in choices:
        if not sets:
            return {"status": "unresolvable"}
        if len(frontier) * len(sets) > 1024:
            return {"status": "bound_exceeded"}
        if len(sets) == 1 and len(frontier) == 1:
            frontier[0] |= sets[0]
        else:
            frontier = _minimize((a | b for a in frontier for b in sets), prices)
    best = sorted(frontier[0])
    return {"status": "exact", "actions": best, "cost": math.fsum(prices[k]["cost"] for k in best)}


_POPCOUNT = getattr(int, "bit_count", lambda n: bin(n).count("1"))


def _subset(pool, count, take, rng):
    """Uniform subset by partitioning on successive bits of independent random ranks."""
    chosen = 0
    while 0 < take < count:
        first = pool & rng.getrandbits(pool.bit_length())
        size = _POPCOUNT(first)
        if size >= take:
            pool, count = first, size
        else:
            chosen |= first
            pool ^= first
            take -= size
            count -= size
    return chosen | pool if take else chosen


def _strata(ps, n, rng):
    """One draw in each stratum, randomly permuted. Only CDF boundaries need jitter."""
    remaining = (1 << n) - 1
    cdf, start, last = 0., 0, -1
    for p in ps[:-1]:
        cdf = min(1., cdf + p)
        edge = cdf * n
        i = int(edge)
        if i != last:
            last, jitter = i, rng.random()
        end = i + int(jitter < edge - i)
        group = _subset(remaining, n - start, end - start, rng)
        yield group
        remaining ^= group
        start = end
    yield remaining


def _bit_replay(scope, plan, current, actions, columns, width):
    """Evaluate many assignments at once, with separate support and refutation bits."""
    full = (1 << width) - 1
    constants = ((0, 0), (full, 0), (0, full), (full, full))
    values = {}
    for key, masks in columns.items():
        action = actions[key]
        for member in action["members"]:
            yes, no = constants[current[member]]
            for pattern, mask in zip(action["patterns"], masks):
                bits = pattern[member]
                yes = (yes | mask) if bits & 1 else (yes & ~mask)
                no = (no | mask) if bits & 2 else (no & ~mask)
            values[member] = yes, no
    for name in scope:
        if name in values:  # Includes independent adjudications of a conflicted merge.
            continue
        op, refs = plan[name]
        if op == "predicate":
            values[name] = constants[current[name]]
            continue
        yes, no = values[refs[0]]
        if op == "not":
            yes, no = no, yes
        else:
            for ref in refs[1:]:
                sy, sn = values[ref]
                yes = (yes & sy) if op == "all" else (yes | sy)
                no = (no & sn) if op == "any" else (no | sn)
        values[name] = yes, no
    return values[scope[-1]]


def _scenarios(scope, plan, current, keys, actions, *, sample_budget):
    """Exact single-action trials and bounded stratified estimates. No sampled skip."""
    import random
    from .decision_diagram import entropy

    n = min(4096, sample_budget // max(1, len(scope) + len(keys)))
    if n < 128:
        n = 0
    # Low bits encode joint draws. Give every individual outcome a distinct
    # higher bit. All other actions retain today's state at that bit.
    rng = random.Random(7341)
    columns, width = {}, n
    for key in keys:
        masks = _strata(actions[key]["probabilities"], n, rng)
        columns[key] = [mask | (1 << (width + j)) for j, mask in enumerate(masks)]
        width += len(columns[key])
    yes, no = _bit_replay(scope, plan, current, actions, columns, width)
    singles, pos = {}, n
    for i, key in enumerate(keys):
        end = pos + len(columns[key])
        singles[i] = [((yes >> b) & 1) | (((no >> b) & 1) << 1) for b in range(pos, end)]
        pos = end
    if not n:
        return singles, {}, 0
    mask = (1 << n) - 1
    yes, no = yes & mask, no & mask
    classes = (mask ^ (yes | no), yes & ~no, no & ~yes, yes & no)
    h = entropy(_POPCOUNT(c) / n for c in classes)
    gains = {}
    for i, key in enumerate(keys):
        rows = [[_POPCOUNT(c & m) for c in classes] for m in columns[key]]
        gains[i] = max(0., h - math.fsum(sum(row) / n * entropy(c / sum(row) for c in row)
                                         for row in rows if sum(row)))
    return singles, gains, n


def _shape(diagram, root, live):
    """Identical remaining decisions share a utility term even under different claim IDs."""
    ids, result = dict(enumerate(range(4))), []
    for node in live:
        i, branches = diagram.nodes[node]
        ids[node] = len(ids)
        result.append((diagram.keys[i], tuple(ids[c] for c in branches)))
    return (ids[root], tuple(result))


def _action_order(plan, roots, scopes, owner):
    """Keep sibling measurements together, even in column-major input files.

    A single shared order is needed for joint information across decisions.
    Start with larger dependency graphs before independent single-field claims.
    """
    order, seen, neighbors = {}, set(), {}
    for _, children in plan.values():
        if len(children) == 2 and all(k in owner for k in children):
            a, b = children
            neighbors.setdefault(owner[a], []).append(b)
            neighbors.setdefault(owner[b], []).append(a)
    for name in sorted(scopes, key=lambda k: (-len(scopes[k]), k)):
        stack = [roots[name]]
        while stack:
            k = stack.pop()
            if k in seen:
                continue
            seen.add(k)
            if k in owner:
                action = owner[k]
                if action not in order:
                    order[action] = len(order)
                    stack.extend(reversed(neighbors.get(action, ())))
            else:
                stack.extend(reversed(plan[k][1]))
    return order


def analyze(plan, roots, states, config=None, *, native=None, nodes=None, observations=None, priors=None,
            _cached=None, _sources=None, _blocks=None):
    """Exact single-action effects, decision sensitivities and bounded shared guarantees."""
    from .decision_diagram import Diagram, Limit, joint_gain
    from .observation_actions import prepare

    config = {} if config is None else config
    nodes = nodes or {}
    if _cached is not None:
        current = {k: Truth(v) for k, v in _cached.items()}
    elif native:
        current = native.evaluate(plan, roots, states)
    else:
        current = belnap.Radar(plan, roots, states).values
    candidates = {k for k in states if current[k] in OPEN}
    dependent = set(candidates)
    for k, (op, children) in plan.items():
        if any(child in dependent for child in children):
            dependent.add(k)
        elif op == "merge" and current[k] == Truth.conflicted:
            candidates.add(k)
            dependent.add(k)
    rank = {k: i for i, k in enumerate(plan)}
    aliases, local, scopes = {}, {}, {}
    for name, root in roots.items():
        if root not in dependent:
            continue
        closure = set(belnap._reachable(root, plan))
        local[name] = closure & candidates
        scopes[name] = sorted(closure, key=rank.get)
        leaves = (k for k in belnap._reachable(root, plan) if plan[k][0] == "predicate")
        for i, leaf in enumerate(leaves, 1):
            if leaf in candidates:
                aliases[f"{name}#{i}"] = leaf
    candidates = set().union(*local.values())
    weights, actions, owner, shared = prepare(config, roots, candidates, aliases, nodes,
                                              observations or {}, priors or {}, _sources or {}, current)
    for k, a in actions.items():
        members = a["members"]
        scenarios = {}
        for i, pattern in enumerate(a["patterns"]):
            label = Truth(pattern[members[0]]).name if len(members) == 1 else f"outcome_{i+1}"
            scenarios[label] = {}
        a.update(node=k, state=current[members[0]].name if len(members) == 1 else "grouped",
                 adjudication=any(m not in states for m in members), scenarios=scenarios,
                 expected_resolved_weight=0., guaranteed_weight=0., information_bits=0.,
                 decision_bits=0., joint_only_for=[], inert_for=[], unsearched=[], estimated_for=[])
    order = _action_order(plan, roots, scopes, owner)
    goals, options, method, decisions = {}, [], {}, {}
    flags = _blocks or {}
    retracted, sensitive = set(), set()
    if "retracted_source" in flags.values():
        retracted = {name for name, root in roots.items() if any(
            flags.get(k) == "retracted_source" for k in belnap._reachable(root, plan))}
    exact, sample_budget, total = True, 4_000_000, 0
    remaining, scenario_budget = 1_000_000, 4_000_000
    for name, members in local.items():
        root, scope, w = roots[name], scopes[name], weights[name]
        old = current[root]
        keys = sorted({owner[x] for x in members}, key=order.get)
        total += len(scope) + sum(len(actions[k]["patterns"]) for k in keys)
        if total > 1_000_000:
            raise ValueError("too many planning outputs, select fewer roots")
        diagram = Diagram(keys, actions, budget=min(remaining, 100_000))
        before = diagram.budget
        try:
            index = diagram.build(plan, scope, current, actions)
            live = diagram.reachable(index)
            active = {diagram.nodes[n][0] for n in live}
            single = diagram.one(index, live)
            gains = {}
            if old in OPEN:
                gains = (native.information(diagram, index, live) if native
                         else diagram.information(index, live))
            method[name] = {"method": "exact", "factors": len(live)}
            gains = {i: float(f"{gain:.12g}") for i, gain in gains.items()}
            shape = _shape(diagram, index, live)
        except (Limit, RecursionError):
            scenario_budget -= len(scope) * sum(len(actions[k]["patterns"]) for k in keys)
            if scenario_budget < 0:
                raise ValueError("too many scenario outputs, select fewer roots")
            active, shape = None, name
            single, gains, n = _scenarios(scope, plan, current, keys, actions, sample_budget=sample_budget)
            sample_budget -= n * (len(scope) + len(keys))
            method[name] = {"method": "stratified" if n else "single_only", "samples": n}
        if old in OPEN:
            if shape not in decisions or decisions[shape][0] < w:
                influenced = active if active is not None else range(len(keys))
                decisions[shape] = (w, {keys[i]: gains.get(i, 0.) for i in influenced})
            try:
                if active is None:
                    raise Limit
                choices, safe = diagram.guarantees(index, live)
                goals[name] = {"status": "exact", "minimal_sets": sorted(sorted(s) for s in choices)}
                options.append(safe)
            except (Limit, RecursionError):
                exact = False
                goals[name] = {"status": "unknown"}
        remaining -= before - diagram.budget
        for i, k in enumerate(keys):
            a = actions[k]
            outcomes = [Truth(v) for v in single.get(i, [old] * len(a["patterns"]))]
            for row, new in zip(a["scenarios"].values(), outcomes):
                row[name] = new.name
            if active is None:
                a["estimated_for" if gains else "unsearched"].append(name)
            elif i not in active:
                a["inert_for"].append(name)
            elif all(v == old for v in outcomes):
                a["joint_only_for"].append(name)
            if old not in OPEN and (active is None or i in active):
                sensitive.add(name)
            if old in OPEN:
                a["expected_resolved_weight"] += w * math.fsum(
                    p for p, v in zip(a["probabilities"], outcomes) if v not in OPEN)
                if all(v not in OPEN for v in outcomes):
                    a["guaranteed_weight"] += w
                a["information_bits"] += w * gains.get(i, 0.)
    contributions = {}
    for shape, (w, by_key) in decisions.items():
        for k, gain in by_key.items():
            if w:
                contributions.setdefault(k, []).append((w, shape, w * gain))
    joint_budget = [500_000]
    for k, a in actions.items():
        parts = contributions.get(k, [])
        a["gain_method"] = "exact"
        conditional = "no_result_for" in a
        if a["unsearched"] or a["estimated_for"]:
            a["gain_method"] = "unavailable" if a["unsearched"] or conditional else "stratified"
            a["decision_bits"] = None if conditional else max((p[2] for p in parts), default=0.)
        elif len(parts) == 1 and not conditional:
            a["decision_bits"] = parts[0][2]
        elif parts:
            try:
                a["decision_bits"] = joint_gain(k, [(w, s) for w, s, _ in parts], actions, order, joint_budget)
            except Limit:
                # A single exact marginal is a valid lower bound for a joint
                # decision, but the competing actions need an explicit review.
                a["decision_bits"] = 0. if conditional else max(p[2] for p in parts)
                a["gain_method"] = "lower_bound"
        changed = {name for side in a["scenarios"].values() for name, state in side.items()
                   if state != current[roots[name]].name}
        a["effect"] = ("direct" if changed else "joint_only" if a["joint_only_for"] else "unclassified"
                       if a["unsearched"] or a["estimated_for"] else "inert")
        a["decision_changes"] = sorted(n for n in changed if current[roots[n]] not in OPEN)
        related = set(next(iter(a["scenarios"].values()))) - set(a["inert_for"])
        reasons = {flags[k] for k in a["members"] if k in flags}
        if related & retracted:
            reasons.add("retracted_source")
        if related & sensitive:
            reasons.add("can_reopen_decision")
        if (a["adjudication"] or any(current[k] == Truth.conflicted for k in a["members"]) or
                any(current[roots[n]] == Truth.conflicted for n in related)):
            reasons.add("adjudicate_conflict")
        if a["estimated_for"] or a["unsearched"]:
            reasons.add("uncertain_sensitivity")
        if a["gain_method"] == "lower_bound":
            reasons.add("joint_information_bound")
        a["review_reasons"] = sorted(reasons)
        if reasons:
            a["kind"] = "review"
        a["outcomes"] = [{k: Truth(v).name for k, v in row.items()} for row in a.pop("patterns")]
        if a["unsearched"]:
            a["information_bits"] = a["decision_bits"] = None
        a["yield_per_cost"] = a["expected_resolved_weight"] / a["cost"] if a["cost"] else None
        a["bits_per_cost"] = a["decision_bits"] / a["cost"] if a["cost"] and a["decision_bits"] is not None else None

    def score(a):
        return (a["effect"] in ("inert", "unclassified"), -int(a["cost"] == 0 and a["expected_resolved_weight"] > 0),
                -(a["yield_per_cost"] or 0), -a["guaranteed_weight"], -(a["decision_bits"] or 0), a["node"])

    def priority(a):
        if a["effect"] == "inert":
            return (3, a["node"])
        if a["review_reasons"]:
            return (2, *value_order(a))
        return (0 if a["decision_bits"] else 1, *value_order(a))

    ranked = sorted(actions.values(), key=priority)
    useful = [a for a in ranked if a["effect"] in ("direct", "joint_only")]
    info = [a for a in useful if a["decision_bits"] and not a["review_reasons"]]
    return {"ranking": ranked, "goals": goals, "sensitivity": method, "shared_selectors": shared,
            "cost_unit": config.get("cost_unit", "units"),
            "top_by_resolution": [a["node"] for a in sorted(useful, key=score) if a["expected_resolved_weight"] > 0][:3],
            "review_required": [a["node"] for a in ranked if a["review_reasons"] and a["effect"] != "inert"],
            "sensitive_decisions": sorted(sensitive), "retracted_claims": sorted(retracted),
            "top_by_information": [a["node"] for a in sorted(info, key=lambda x: (-x["decision_bits"], x["cost"], x["node"]))[:3]],
            "top_by_value": [a["node"] for a in sorted(info, key=value_order)[:3]],
            "open_claims": sorted(n for n, k in roots.items() if current[k] in OPEN),
            "actions_by_kind": {kind: [a["node"] for a in useful if a["kind"] == kind] for kind in KINDS},
            "guaranteed_plan": _cover(options, actions) if exact else {"status": "unknown"},
            "assumptions": "Physical actions are independent unless grouped. Feasible outcome vectors have equal "
                           "prior mass by default. Information bits sum weighted claim gains. Decision bits measure "
                           "joint gain across affected decisions at nested priority levels, conditional on available "
                           "readings. Estimates cannot authorize pruning."}


def value_order(a):
    return (a["cost"] != 0, -(a["bits_per_cost"] or 0), -(a["decision_bits"] or 0), a["node"])


def _legacy(prepared):
    from . import claim_fields, claim_v3
    snaps, _, graph = prepared
    _, files = claim_v3.evaluate(*prepared)
    proof = json.loads(files["claims.json"])
    if proof["redacted"] or proof["contains_sample_data"]:
        raise ValueError("public evidence is required for gap analysis")
    roots = {x["id"]: x["root"] for x in graph["claims"]}
    plan = claim_v3._plan(graph)
    states = {}
    for k, node in proof["proof_tree"].items():
        if node["operator"] == "predicate":
            v = node["logical"]["current"]
            if node.get("reason") == "missing_workflow_cell":
                term = node["selector"]
                cell = snaps["current"].artifact["cells"][term["column"]]
                v = None if cell is None else claim_fields.truth(term, cell)
            states[k] = v
    return plan, roots, states, graph["nodes"]


def review_blocks(view):
    """Preserve missingness evidence without guessing why a statistical tool emitted NA."""
    if hasattr(view, "blocks"):
        return view.blocks
    blocks = {}
    for k, reading in view.facts.items():
        for item in reading["current"]["observations"]:
            handle = item["handle"]
            if view.sources.events[handle]["retracted"] is True:
                blocks[k] = "retracted_source"
                break
            if item.get("column") == "padj" and item.get("actual") is None:
                row = view.sources.parsed[handle]["current"][1].get(item["path"][0])
                if row and "pvalue" in row[1]:
                    p = _cell(row[1]["pvalue"], True, "pvalue")
                    blocks[k] = "pvalue_and_adjustment_missing" if p is None else "adjustment_missing"
    return blocks


def result(view, config=None, *, native=None):
    if isinstance(view, tuple):
        plan, roots, states, nodes = _legacy(view)
    else:
        view.public()
        plan, roots, nodes = view.plan, view.config["roots"], view.config["nodes"]
        states = {k: pair["current"]["state"] for k, pair in view.facts.items()}
        if native and hasattr(view, "sources") and getattr(view, "native", None) is not native:
            native.check_facts(view)
    observations = {} if isinstance(view, tuple) else {k: v["current"] for k, v in view.facts.items()}
    flags = {} if isinstance(view, tuple) else review_blocks(view)
    data = analyze(plan, roots, states, config, native=native, nodes=nodes,
                   observations=observations, priors=getattr(view, "priors", {}), _cached=getattr(view, "values", None),
                   _sources={} if isinstance(view, tuple) else source_context(view), _blocks=flags)
    for a in data["ranking"]:
        tests = [nodes[k] for k in a["members"]]
        a["predicate"] = tests[0]
        if len(tests) > 1:
            a["predicates"] = tests
        if a["label"] == a["node"] and a["model"] != "joint":
            fields = tests[0].get("inputs")
            if fields:
                a["label"] = " · ".join([fields[0]["handle"], *map(str, fields[0]["path"])])
            elif "field" in tests[0]:
                a["label"] = tests[0].get("column", tests[0]["field"])
    return data


def command(view, pin, argv, *, native=None):
    from . import claims, claim_v3, unified
    parser = argparse.ArgumentParser(prog="bm gaps", allow_abbrev=False, description=__doc__,
                                     epilog="Select a study with --locked FILE and optionally --expect-lock SHA256.")
    parser.add_argument("--policy", type=Path, help="local JSON with claim weights and action costs or priors")
    parser.add_argument("--native", type=Path, help="run the graph with a trusted local Rust library")
    parser.add_argument("--html", type=Path, help="create an offline review")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--out", type=Path)
    group.add_argument("--verify", type=Path)
    args = parser.parse_args(argv)
    if view is None:
        parser.error("provide --locked FILE")
    config = claims._decode(unified._read(args.policy)) if args.policy else {}
    if not isinstance(config, dict):
        raise ValueError("expected policy object")
    if args.native:
        from .native_graph import Kernel
        native = Kernel(args.native)
    data = result(view, config, native=native)
    data.update(lock_sha256=pin, policy_sha256=execution.digest(config))
    data["plan_sha256"] = execution.digest(data)
    raw = json_bytes(data)
    if len(raw) > claim_v3.MAX_BYTES:
        raise ValueError("gap report exceeds 4 MiB")
    if args.verify and unified._read(args.verify) != raw:
        raise ValueError("gap plan differs from verified evidence or policy")
    from . import prose_page
    if args.out:
        prose_page.write(args.out, raw.decode())
    if args.html:
        prose_page.write(args.html, render(data))
    print(raw.decode(), end="")
    return 0


def render(data):
    from html import escape
    def details(x):
        return escape(json.dumps(x, ensure_ascii=False, indent=2))
    actions = {item["node"]: (i, item["label"]) for i, item in enumerate(data["ranking"], 1)}

    def links(nodes):
        items = [f'<li><a href="#check-{i}">{escape(label)}</a></li>' for i, label in (actions[k] for k in nodes)]
        return "<ol>" + "".join(items) + "</ol>" if items else "<p>No eligible checks.</p>"

    plan = data["guaranteed_plan"]
    unit = escape(data["cost_unit"])
    if plan["status"] == "exact" and plan["actions"]:
        shared = (f"<h2>Minimum shared plan · {plan['cost']:g} {unit}</h2>" + links(plan["actions"]) +
                  "<p>This theoretical minimum includes any required reviews. It assumes the modeled outcomes.</p>")
    elif plan["status"] in ("bound_exceeded", "unknown"):
        shared = "<p>The joint search reached its limit. A minimum plan is unknown.</p>"
    elif plan["status"] == "unresolvable":
        shared = "<p>No set of the modeled checks guarantees a decision on every open claim.</p>"
    else:
        shared = "<p>All claims already have a decision.</p>"
    body = []
    for i, item in enumerate(data["ranking"], 1):
        outcomes = item["scenarios"]
        headers = "".join(f"<th>{escape(label)} ({p:.3g})</th>" for label, p in zip(outcomes, item["probabilities"]))
        table = "".join("<tr><th>" + escape(name) + "</th>" +
                        "".join(f"<td>{side[name]}</td>" for side in outcomes.values()) + "</tr>"
                        for name in next(iter(outcomes.values())))
        info = item["decision_bits"]
        reasons = ", ".join(item.get("review_reasons", []))
        note = f"<p>Review first · {escape(reasons)}</p>" if reasons else ""
        if item.get("prior"):
            note += f"<p>Simulation prior · {escape(item['prior']['model'])}</p>"
        body.append(f"""<section id="check-{i}" class="{item['effect']}"><small>{i:02} &nbsp; {item['kind'].upper()} · {item['effect']}</small>
<h2>{escape(item['label'])}</h2><p>Cost {item['cost']:g} {unit} · Expected resolved weight {item['expected_resolved_weight']:.3g}
· Decision bits {round(info, 4) if info is not None else 'unknown'}</p>{note}
<div class="scroll"><table><thead><tr><th>Claim</th>{headers}</tr></thead><tbody>{table}</tbody></table></div>
<details><summary>Assumptions and evidence selector</summary><pre>{details(item)}</pre></details></section>""")
    return """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';style-src 'unsafe-inline';base-uri 'none'">
<title>Biomount · Evidence gaps</title><style>
body{max-width:820px;margin:5vh auto;padding:0 18px;color:#193835;background:#f3f5ef;font:16px/1.55 system-ui;overflow-wrap:anywhere}
h1{font:normal clamp(2rem,5vw,3.6rem) Georgia,serif}section{background:#fff;padding:20px;margin:20px 0;border-radius:8px;border-left:5px solid #13695e}
h2{font-size:1.3rem;margin:6px 0}.inert{border-color:#879886}.joint_only,.unclassified{border-color:#b57623}
.scroll{overflow-x:auto}table{width:100%;text-align:left;border-collapse:collapse;margin:1rem 0}td,th{border-bottom:1px solid #dde3df;padding:.4rem}
summary{cursor:pointer}pre{white-space:pre-wrap}small,b,summary,a{color:#165449}
nav{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,290px),1fr));gap:12px}
nav section{margin:0;padding:16px}section:target{outline:2px solid #16765e}ol{padding-left:1.3rem}</style><b>BIOMOUNT / GAP REVIEW</b>
<h1>Which check could settle a claim?</h1>""" + (
        f"<p>{len(data['open_claims'])} open claims · {len(body)} candidate checks. "
        "These scenarios do not change the evidence. A review can also reopen a settled claim.</p>"
        "<nav><section><h2>Decision bits per cost</h2>" + links(data["top_by_value"]) +
        "</section><section><h2>Information gain</h2>" + links(data["top_by_information"]) +
        "</section></nav><section><h2>Review before proceeding</h2>" + links(data["review_required"]) +
        "</section><section>" + shared + "</section>" +
        f"<p>{escape(data['assumptions'])}</p>" + "".join(body)
        + "<details><summary>Per-claim alternatives and shared plan</summary><pre>"
        + details({"goals": data["goals"], "plan": plan}) + "</pre></details><p>Lock SHA-256 · "
        + data["lock_sha256"] + "</p></html>")
