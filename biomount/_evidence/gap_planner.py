"""Counterfactual replay over verified evidence. No observation or receipt is modified."""

import argparse
from collections import defaultdict
from itertools import product
import json
import math
from pathlib import Path

from . import belnap, claim_fields, claim_v3, claims, execution, unified
from .belnap import Truth, combine
from .projects import json_bytes

OPEN = (Truth.undetermined, Truth.conflicted)
OUTCOMES = (Truth.supported, Truth.falsified)
KINDS = ("data", "review", "measurement")


def _number(x, minimum, maximum):
    if type(x) not in (int, float) or not minimum <= x <= maximum or not math.isfinite(x):
        raise ValueError("invalid planning cost, probability or weight")
    return float(x)


def _policy(config, roots, candidates, aliases):
    if not isinstance(config, dict) or set(config) - {"actions", "weights"}:
        raise ValueError("expected planning actions and claim weights")
    weights, actions = config.get("weights", {}), config.get("actions", {})
    if not isinstance(weights, dict) or not weights.keys() <= roots.keys() or not isinstance(actions, dict):
        raise ValueError("invalid planning policy")
    overrides = {}
    for name, item in actions.items():
        k = aliases.get(name, name)
        if k not in candidates or k in overrides or not isinstance(item, dict) or set(item) - {
                "cost", "kind", "p_support", "label"}:
            raise ValueError("unknown, duplicate or invalid action")
        overrides[k] = item
    parameters = {}
    for k in candidates:
        x = overrides.get(k, {})
        kind, label = x.get("kind", "review"), x.get("label", k)
        if kind not in KINDS or not isinstance(label, str) or not label.isprintable() or not 1 <= len(label) <= 180:
            raise ValueError("invalid action label or category")
        parameters[k] = dict(kind=kind, label=label, cost=_number(x.get("cost", 1), 0, 1e9),
                             p_support=_number(x.get("p_support", .5), 0, 1))
    return {name: _number(weights.get(name, 1), 0, 1e9) for name in roots}, parameters


def _entropy(histogram):
    return -math.fsum(p * math.log2(p) for p in histogram if p > 0)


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


def analyze(plan, roots, states, config=None, *, native=None):
    """Run every one-action scenario, then bounded exact joint and information analysis."""
    engine = belnap.Radar(plan, roots, states)
    current = engine.values
    if native:
        native.check(plan, current)
    candidates = {k for k in engine.leaves if current[k] in OPEN}
    # An explicit merge of determinate but opposed reports requires adjudication.
    # Do not count both it and a missing input as independent choices.
    dependent = set(candidates)
    for k, (op, children) in plan.items():
        if any(child in dependent for child in children):
            dependent.add(k)
        elif op == "merge" and current[k] == Truth.conflicted:
            candidates.add(k)
            dependent.add(k)
    aliases, local, scopes = {}, {}, {}
    volume = 0
    for name, root in roots.items():
        closure = set(belnap._reachable(root, plan))
        keys = sorted(closure & candidates)
        volume += len(keys) * len(closure)
        if volume > 2_000_000:
            raise ValueError("too many counterfactual edges, narrow the study")
        if keys:
            local[name] = keys
            scopes[name] = sorted(closure, key=engine.rank.get)
            for i, leaf in enumerate(claim_v3._closure(root, plan), 1):
                if leaf in candidates:
                    aliases[f"{name}#{i}"] = leaf
    weights, actions = _policy({} if config is None else config, roots, candidates, aliases)
    for k, a in actions.items():
        a.update(node=k, state=current[k].name, adjudication=k not in engine.leaves,
                 scenarios={v.name: {} for v in OUTCOMES}, expected_resolved_weight=0.,
                 guaranteed_weight=0., information_bits=0., joint_only_for=[], inert_for=[], unsearched=[])
    budget, exact, goals, options = 2_000_000, True, {}, []
    for name, keys in local.items():
        root, scope, w = roots[name], scopes[name], weights[name]
        old = current[root]
        def simulate(changes):
            values = {}
            for node in scope:
                op, refs = plan[node]
                if node in changes:
                    values[node] = changes[node]
                elif op == "predicate":
                    values[node] = current[node]
                else:
                    values[node] = combine(op, (values[x] for x in refs))
            return values[root]

        for k in keys:
            a = actions[k]
            outcomes = []
            for value in OUTCOMES:
                new = simulate({k: value})
                if native and native.flip(k, value, root) != new:
                    raise ValueError("native counterfactual mismatch")
                a["scenarios"][value.name][name] = new.name
                outcomes.append(new)
            if old in OPEN:
                p = a["p_support"]
                a["expected_resolved_weight"] += w * math.fsum(
                    prob for prob, v in zip((p, 1-p), outcomes) if v not in OPEN)
                if all(v not in OPEN for v in outcomes):
                    a["guaranteed_weight"] += w

        # A no-op single change does not prove a branch is dead. Enumerate
        # partial assignments too, including each original, unresolved value.
        if len(keys) > 8 or 3**len(keys) * len(scope) > budget:
            if old in OPEN:
                exact = False
                goals[name] = {"status": "bound_exceeded"}
            for k in keys:
                actions[k]["unsearched"].append(name)
            continue
        budget -= 3**len(keys) * len(scope)
        bad, joint, outcomes = set(), defaultdict(float), {}
        for pattern in product((0, 1, 2), repeat=len(keys)):
            delta = {k: Truth(v) for k, v in zip(keys, pattern) if v}
            new = simulate(delta)
            outcomes[pattern] = new
            if new in OPEN:
                bad.add(frozenset(delta))
            if 0 not in pattern:
                prob = math.prod(actions[k]["p_support"] if v == 1 else 1 - actions[k]["p_support"]
                                 for k, v in zip(keys, pattern))
                joint[pattern] = prob
        if old in OPEN:
            choices = _minimize((frozenset(k for k, v in zip(keys, mask) if v)
                                 for mask in product((0, 1), repeat=len(keys))
                                 if frozenset(k for k, v in zip(keys, mask) if v) not in bad), actions)
            # Guarantee must also survive any other checks in a shared plan.
            # Belnap conflict replacement is not monotone in the information order.
            safe = _minimize((frozenset(k for k, v in zip(keys, mask) if v)
                              for mask in product((0, 1), repeat=len(keys))
                              if not any(frozenset(k for k, v in zip(keys, mask) if v) <= b for b in bad)), actions)
            options.append(safe)
            goals[name] = {"status": "exact", "minimal_sets": [sorted(s) for s in choices]}
        for i, k in enumerate(keys):
            a = actions[k]
            varied = any(value != outcomes[pattern[:i] + (0,) + pattern[i+1:]]
                         for pattern, value in outcomes.items() if pattern[i])
            if not varied:
                a["inert_for"].append(name)
            elif all(side[name] == old.name for side in a["scenarios"].values()):
                a["joint_only_for"].append(name)
            if old in OPEN:
                dist, pairs = defaultdict(float), defaultdict(float)
                for pattern, prob in joint.items():
                    dist[outcomes[pattern]] += prob
                    pairs[pattern[i], outcomes[pattern]] += prob
                p = a["p_support"]
                gain = _entropy(dist.values()) + _entropy([p, 1-p]) - _entropy(pairs.values())
                a["information_bits"] += w * max(0., gain)
    for a in actions.values():
        changed = {name for side in a["scenarios"].values() for name, state in side.items()
                   if state != current[roots[name]].name}
        a["effect"] = ("direct" if changed else "joint_only" if a["joint_only_for"] else
                       "unclassified" if a["unsearched"] else "inert")
        a["decision_changes"] = sorted(n for n in changed if current[roots[n]] not in OPEN)
        if a["unsearched"]:
            a["information_bits"] = None
        elif a["information_bits"] < 1e-12:
            a["information_bits"] = 0.
        a["yield_per_cost"] = a["expected_resolved_weight"] / a["cost"] if a["cost"] else None

    def score(a):
        return (a["effect"] in ("inert", "unclassified"), -int(a["cost"] == 0 and a["expected_resolved_weight"] > 0),
                -(a["yield_per_cost"] or 0), -a["guaranteed_weight"], -(a["information_bits"] or 0), a["node"])

    ranked = sorted(actions.values(), key=score)
    useful = [a for a in ranked if a["effect"] in ("direct", "joint_only")]
    info = sorted((a for a in useful if a["information_bits"] is not None and a["information_bits"] > 0),
                  key=lambda a: (-a["information_bits"], a["cost"], a["node"]))
    return {"ranking": ranked, "goals": goals,
            "top_by_resolution": [a["node"] for a in useful if a["expected_resolved_weight"] > 0][:3],
            "top_by_information": [a["node"] for a in info[:3]],
            "open_claims": sorted(n for n, k in roots.items() if current[k] in OPEN),
            "actions_by_kind": {kind: [a["node"] for a in ranked if a["kind"] == kind and a["effect"] in
                                      ("direct", "joint_only")] for kind in KINDS},
            "guaranteed_plan": _cover(options, actions) if exact else {"status": "bound_exceeded"},
            "assumptions": "Hypothetical independent binary resolutions. Defaults are equal odds, unit costs "
                           "and unit weights. Information is weighted marginal mutual information in bits. "
                           "The guarantee requires resolution even after additional modeled checks."}


def _legacy(prepared):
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


def result(view, config=None, *, native=None):
    if isinstance(view, tuple):
        plan, roots, states, nodes = _legacy(view)
    else:
        view.public()
        plan, roots, nodes = view.plan, view.config["roots"], view.config["nodes"]
        states = {k: pair["current"]["state"] for k, pair in view.facts.items()}
        if native:
            native.check_facts(view)
    # A field tested against two thresholds is one measurement. The planner
    # considers predicate outcomes, so surface dependence rather than quietly
    # promising an independent measurement budget.
    data = analyze(plan, roots, states, config, native=native)
    selectors = defaultdict(set)
    for item in data["ranking"]:
        key = item["node"]
        predicate = item["predicate"] = nodes[key]
        for ref in predicate.get("inputs", []):
            selectors[execution.digest(ref)].add(key)
        if "field" in predicate:
            selectors[execution.digest({k: v for k, v in predicate.items() if k not in ("op", "value")})].add(key)
        if item["label"] == key:
            fields = predicate.get("inputs")
            if fields:
                item["label"] = " · ".join([fields[0]["handle"], *map(str, fields[0]["path"])])
            elif "field" in predicate:
                item["label"] = predicate.get("column", predicate["field"])
    data["shared_selectors"] = sorted({tuple(sorted(group)) for group in selectors.values() if len(group) > 1})
    if data["shared_selectors"]:
        data["assumptions"] += " Some predicates read the same field. Group them before assigning physical costs."
    return data


def command(view, pin, argv):
    parser = argparse.ArgumentParser(prog="bm gaps", allow_abbrev=False, description=__doc__,
                                     epilog="Select a study with --locked FILE and optionally --expect-lock SHA256.")
    parser.add_argument("--policy", type=Path, help="local JSON with claim weights and action costs or priors")
    parser.add_argument("--native", type=Path, help="also replay with an explicitly trusted local Rust library")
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
    native = None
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
    if plan["status"] == "exact" and plan["actions"]:
        shared = (f"<h2>Minimum shared plan · {plan['cost']:g} cost units</h2>" + links(plan["actions"]) +
                  "<p>These checks together settle every open claim under the modeled outcomes.</p>")
    elif plan["status"] == "bound_exceeded":
        shared = "<p>The joint search reached its limit. A minimum plan is unknown.</p>"
    elif plan["status"] == "unresolvable":
        shared = "<p>No set of the modeled checks guarantees a decision on every open claim.</p>"
    else:
        shared = "<p>All claims already have a decision.</p>"
    body = []
    for i, item in enumerate(data["ranking"], 1):
        outcomes = item["scenarios"]
        table = "".join(f'<tr><th>{escape(name)}</th><td>{state}</td><td>{outcomes["falsified"][name]}</td></tr>'
                        for name, state in outcomes["supported"].items())
        info = item["information_bits"]
        body.append(f"""<section id="check-{i}" class="{item['effect']}"><small>{i:02} &nbsp; {item['kind'].upper()} · {item['effect']}</small>
<h2>{escape(item['label'])}</h2><p>Cost {item['cost']:g} · Expected resolved weight {item['expected_resolved_weight']:.3g}
· Weighted bits {round(info, 4) if info is not None else 'unknown'}</p>
<table><thead><tr><th>Claim</th><th>If supported</th><th>If refuted</th></tr></thead><tbody>{table}</tbody></table>
<details><summary>Assumptions and evidence selector</summary><pre>{details(item)}</pre></details></section>""")
    return """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';style-src 'unsafe-inline';base-uri 'none'">
<title>Biomount · Evidence gaps</title><style>
body{max-width:820px;margin:5vh auto;padding:0 18px;color:#193835;background:#f3f5ef;font:16px/1.55 system-ui;overflow-wrap:anywhere}
h1{font:normal clamp(2rem,5vw,3.6rem) Georgia,serif}section{background:#fff;padding:20px;margin:20px 0;border-radius:8px;border-left:5px solid #13695e}
h2{font-size:1.3rem;margin:6px 0}.inert{border-color:#879886}.joint_only,.unclassified{border-color:#b57623}
table{width:100%;text-align:left;border-collapse:collapse;margin:1rem 0}td,th{border-bottom:1px solid #dde3df;padding:.4rem}
summary{cursor:pointer}pre{white-space:pre-wrap}small,b,summary,a{color:#165449}
nav{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,290px),1fr));gap:12px}
nav section{margin:0;padding:16px}section:target{outline:2px solid #16765e}ol{padding-left:1.3rem}</style><b>BIOMOUNT / GAP REVIEW</b>
<h1>Which check could settle a claim?</h1>""" + (
        f"<p>{len(data['open_claims'])} open claims · {len(body)} candidate checks. "
        "These scenarios do not change the evidence. A review can also reopen a settled claim.</p>"
        "<nav><section><h2>Resolution per cost</h2>" + links(data["top_by_resolution"]) +
        "</section><section><h2>Information gain</h2>" + links(data["top_by_information"]) +
        "</section></nav><section>" + shared + "</section>" +
        f"<p>{escape(data['assumptions'])}</p>" + "".join(body)
        + "<details><summary>Per-claim alternatives and shared plan</summary><pre>"
        + details({"goals": data["goals"], "plan": plan}) + "</pre></details><p>Lock SHA-256 · "
        + data["lock_sha256"] + "</p></html>")
