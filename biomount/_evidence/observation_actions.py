"""Map predicates to measurements and enumerate only physically consistent outcomes."""

from collections import defaultdict
import math

from . import execution, predicate_core
from .belnap import Truth
from .predicate_core import claim_id

KINDS = ("data", "review", "measurement")
UNITS = ("units", "usd", "tokens")
PROBABILITY = ("pvalue", "padj", "FDR", "q_value", "AF", "INFO.AF")


def number(x, minimum=0, maximum=1e9):
    if type(x) not in (int, float) or not minimum <= x <= maximum or not math.isfinite(x):
        raise ValueError("invalid planning cost, probability or weight")
    return float(x)


def source_context(view, *, editions=False):
    """Bind a measurement to its raw edition and selector, even after projection."""
    result = {}
    for event in view.events:
        handle = event["handle"]
        meta = getattr(view, "table_context", {}).get(handle, {})
        identity = {k: event[k] for k in ("kind", "key", "where", "identity", "evidence_type",
                                          "arguments_sha256", "tool") if k in event}
        identity.update(assembly=meta.get("assembly"), retracted=event["retracted"] is True)
        if editions:
            # A watch can cross releases, never a change in selector or scope.
            identity.update(alias=meta.get("alias"), role=meta.get("role"), check_bh=event.get("check_bh"))
        else:
            identity.update(source=meta.get("current", event["current"]))
        result[handle] = execution.digest(identity)
    return result


def _physical(key, node, observations, sources):
    refs = node.get("inputs", ())
    if len(refs) == 1 and node["op"] not in ("meta", "posterior"):
        if key in observations:
            v = observations[key]["observations"][0]
            pin = sources.get(v["handle"], v["source_sha256"])
            # Two handles of the same table, with two aliases for a column.
            if "column" in v:
                return execution.digest([pin, v["key"], v["path"][0], v["column"],
                                         v.get("identity"), v.get("evidence_type")])
            return execution.digest([pin, v.get("tool"), v["path"]])
        return execution.digest(refs[0])
    if "field" in node and "op" in node:
        return execution.digest({k: v for k, v in node.items() if k not in ("op", "value")})
    return key


def _possible(members, nodes, observations):
    """One outcome per feasible truth vector, not one coin toss per comparison."""
    tests = [nodes.get(k, {}) for k in members]
    if len(members) == 1 and tests[0].get("op") == "labels":
        # A conclusive adjudication can only use declared support/refutation labels.
        outcomes = [(i,) for i, labels in enumerate(tests[0]["value"][:2], 1) if labels]
        if len(outcomes) == 2:
            return outcomes
        return [(0,), *outcomes, *([(3,)] if tests[0]["value"][2] else [])]
    if len(members) == 1 and (tests[0].get("op") in (None, "meta", "posterior", "in")
                              or type(tests[0].get("value")) in (bool, str)):
        return [(1,), (2,)]
    if len(members) > 128:
        raise ValueError("too many thresholds on one measurement")
    points, categories, kinds = set(), set(), set()
    for item in tests:
        op, target = item["op"], item["value"]
        if op == "between" or type(target) in (int, float):
            kinds.add("number")
            points.update(target if op == "between" else [target])
        elif type(target) is bool:
            kinds.add("bool")
        else:
            kinds.add("str")
            categories.update(sum(target, []) if op == "labels" else target if op == "in" else [target])
    if len(kinds) != 1:
        raise ValueError("incompatible types on one measurement")
    if points:
        item = tests[0]
        reading = observations[members[0]]["observations"][0] if members[0] in observations else {}
        field = reading.get("column", item["inputs"][0]["path"][-1] if "inputs" in item else item.get("column"))
        cap = math.nextafter(float(2**53), 0.)
        lo, hi = (0., 1.) if field in PROBABILITY else (-cap, cap)
        if reading.get("kind") == "tool":
            lo, hi = -math.inf, math.inf
        # Adjacent representable values make strict boundaries and singleton
        # intervals exact, even if two thresholds differ by only one ULP.
        samples = {y for p in points | {lo, hi} for y in (p, math.nextafter(p, -math.inf), math.nextafter(p, math.inf))
                   if math.isfinite(y) and lo <= y <= hi}
    elif "bool" in kinds:
        samples = (False, True)
    else:
        samples = [*sorted(categories), object()]  # unlisted nominal category

    def code(item, value):
        op, target = item["op"], item["value"]
        if op == "labels":
            return next((i for i, group in enumerate(target, 1) if value in group), 0)
        if op == "between":
            return 1 if target[0] <= value <= target[1] else 2
        if op == "in":
            return 1 if value in target else 2
        return 1 if predicate_core.OPS[op](value, target) else 2

    patterns = sorted({tuple(code(t, value) for t in tests) for value in samples})
    if not patterns or len(patterns) > 256:
        raise ValueError("expected a bounded set of feasible measurement outcomes")
    return patterns


def _probabilities(values, n):
    if not isinstance(values, list) or len(values) != n:
        raise ValueError("provide one probability per physical outcome")
    ps = [number(v, 0, 1) for v in values]
    if not math.isclose(math.fsum(ps), 1., rel_tol=0, abs_tol=1e-12):
        raise ValueError("outcome probabilities must sum to one")
    return [p / math.fsum(ps) for p in ps]


def prepare(config, roots, candidates, aliases, nodes, observations, priors, sources, current):
    if not isinstance(config, dict) or config.keys() - {"actions", "groups", "weights", "cost_unit"}:
        raise ValueError("expected planning actions, groups, weights and a cost unit")
    weights, options, groups = (config.get(k, {}) for k in ("weights", "actions", "groups"))
    if (not all(isinstance(d, dict) for d in (weights, options, groups)) or not weights.keys() <= roots.keys()
            or config.get("cost_unit", "units") not in UNITS):
        raise ValueError("invalid planning policy")
    selectors = defaultdict(list)
    for k in sorted(candidates):
        selectors[_physical(k, nodes.get(k, {}), observations, sources)].append(k)
    natural = {v[0]: v for v in selectors.values()}
    feasible = {k: _possible(v, nodes, observations) for k, v in natural.items()}
    owner = {v: k for k, members in natural.items() for v in members}
    actions, grouped = {}, set()
    for name, spec in groups.items():
        claim_id(name)
        if (name in candidates or not isinstance(spec, dict) or set(spec) != {"members", "outcomes"}
                or not isinstance(spec["members"], list) or not 2 <= len(spec["members"]) <= 256
                or not isinstance(spec["outcomes"], list) or not 1 <= len(spec["outcomes"]) <= 256):
            raise ValueError("expected group members and a joint outcome table")
        if any(not isinstance(x, str) for x in spec["members"]):
            raise ValueError("expected action IDs")
        members = [aliases.get(k, k) for k in spec["members"]]
        unique = set(members)
        if len(unique) != len(members) or not unique <= candidates or unique & grouped:
            raise ValueError("unknown or repeated group member")
        components = {owner[k] for k in members}
        if any(not set(natural[k]) <= unique for k in components):
            raise ValueError("cannot split a physical measurement across groups")
        patterns, probabilities, masks = [], [], []
        allowed = {k: set(feasible[k]) | {tuple(int(current[v]) for v in natural[k])} for k in components}
        for item in spec["outcomes"]:
            if (not isinstance(item, dict) or set(item) != {"p", "states"} or
                    not isinstance(item["states"], list) or len(item["states"]) != len(members)):
                raise ValueError("invalid joint outcome")
            # An unusable read leaves that physical measurement as it was.
            vector = tuple(int(current[k] if v is None else Truth.of(v)) for k, v in zip(members, item["states"]))
            pattern = dict(zip(members, vector))
            if pattern in patterns or any(tuple(pattern[v] for v in natural[k]) not in allowed[k] for k in components):
                raise ValueError("repeated or impossible joint outcome")
            missing = {k for k, state in zip(members, item["states"]) if state is None}
            if any(missing.intersection(natural[k]) and not missing.issuperset(natural[k]) for k in components):
                raise ValueError("a missing measurement must apply to every threshold on it")
            masks.append(sorted(k for k in components if all(pattern[v] == int(current[v]) for v in natural[k])))
            patterns.append(pattern)
            probabilities.append(item["p"])
        actions[name] = dict(members=members, patterns=patterns,
                             probabilities=_probabilities(probabilities, len(patterns)), model="joint")
        if any(masks):
            actions[name]["no_result_for"] = masks
        grouped.update(unique)
        owner.update(dict.fromkeys(members, name))
    for k, members in natural.items():
        if k not in grouped:
            patterns = [dict(zip(members, row)) for row in feasible[k]]
            actions[k] = dict(members=members, patterns=patterns,
                              probabilities=[1 / len(patterns)] * len(patterns), model="physical")
    overrides = {}
    for name, item in options.items():
        k = owner.get(aliases.get(name, name), name)
        if k not in actions or k in overrides or not isinstance(item, dict) or item.keys() - {
                "cost", "kind", "p_support", "p_no_result", "label", "probabilities", "prior"}:
            raise ValueError("unknown, duplicate or invalid action")
        overrides[k] = item
    for k, a in actions.items():
        x = overrides.get(k, {})
        kind, label = x.get("kind", "review"), x.get("label", k)
        if kind not in KINDS or not isinstance(label, str) or not label.isprintable() or not 1 <= len(label) <= 180:
            raise ValueError("invalid action label or category")
        cost = number(x.get("cost", 1))
        if 0 < cost < 1e-15:
            raise ValueError("planning cost is below numerical precision")
        a.update(kind=kind, label=label, cost=cost)
        linked = [priors[m] for m in a["members"] if m in priors]
        choices = x.keys() & {"p_support", "probabilities", "prior"}
        if len(choices) + len(linked) > 1 or (choices or linked) and a["model"] == "joint":
            raise ValueError("one probability model per physical action")
        if "prior" in choices:
            prior = x["prior"]
            if (not isinstance(prior, dict) or set(prior) != {"type", "model", "probabilities"} or
                    prior["type"] != "in_silico_prior" or not isinstance(prior["model"], str)
                    or not prior["model"].isprintable() or not 1 <= len(prior["model"]) <= 128):
                raise ValueError("invalid in-silico prior")
            a["prior"] = prior
            a["probabilities"] = _probabilities(prior["probabilities"], len(a["patterns"]))
        elif "probabilities" in choices:
            a["probabilities"] = _probabilities(x["probabilities"], len(a["patterns"]))
        elif "p_support" in choices or linked:
            if len(a["members"]) != 1 or [row[k] for row in a["patterns"]] != [1, 2]:
                raise ValueError("p_support requires a single binary test, provide joint probabilities")
            if linked:
                a["prior"] = linked[0]
            p = number(linked[0]["p_support"] if linked else x["p_support"], 0, 1)
            a["probabilities"] = [p, 1 - p]
        if len(a["members"]) == 1 and [row[k] for row in a["patterns"]] == [1, 2]:
            a["p_support"] = a["probabilities"][0]
        if a["model"] == "joint":
            if "p_no_result" in x:
                raise ValueError("declare missing panel readings in the joint table")
            continue
        unchanged = {m: int(current[m]) for m in a["members"]}
        if "p_no_result" in x:
            p = number(x["p_no_result"], 0, 1)
            a["probabilities"] = [v * (1 - p) for v in a["probabilities"]]
            if unchanged not in a["patterns"]:
                if len(a["patterns"]) >= 256:
                    raise ValueError("too many measurement outcomes")
                a["patterns"].append(unchanged)
                a["probabilities"].append(0.)
            a["probabilities"][a["patterns"].index(unchanged)] += p
        if unchanged in a["patterns"]:
            a["no_result_for"] = [[k] if v == unchanged else [] for v in a["patterns"]]
            a["p_no_result"] = a["probabilities"][a["patterns"].index(unchanged)]
    return ({name: number(weights.get(name, 1)) for name in roots}, actions, owner,
            sorted(v for v in natural.values() if len(v) > 1))
