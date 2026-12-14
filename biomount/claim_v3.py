"""Evaluate an acyclic three-valued claim graph against two verified snapshots."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from . import claim_fields, claim_index, claims, execution
from .projects import json_bytes
from .readset import claim_id
from .snapshots import digest
from .workspace import SIDES

FORMAT = "biomount.claim.v3"
MAX_BYTES = 4 << 20
MAX_NODES, MAX_EDGES, MAX_DEPTH, MAX_CLAIMS = 4096, 16384, 64, 4096


def _children(node):
    if not isinstance(node, dict):
        raise ValueError("expected an object node")
    for op in ("not", "all", "any"):
        if op not in node:
            continue
        refs = [node[op]] if op == "not" else node[op]
        if (len(node) != 1 or not isinstance(refs, list) or not refs or
                len({claim_id(x) for x in refs}) != len(refs)):
            raise ValueError("expected one operator and distinct child identifiers")
        return op, refs
    claim_fields.validate(node)
    return "predicate", []


def _plan(spec):
    if (not isinstance(spec, dict) or spec.get("format") != FORMAT or set(spec) != {"format", "nodes", "claims"}
            or not isinstance(spec["nodes"], dict) or not 1 <= len(spec["nodes"]) <= MAX_NODES
            or not isinstance(spec["claims"], list) or not 1 <= len(spec["claims"]) <= MAX_CLAIMS):
        raise ValueError(f"expected {FORMAT} with bounded nonempty nodes and claims")
    edges = {claim_id(k): _children(v) for k, v in spec["nodes"].items()}
    if sum(len(v) for _, v in edges.values()) > MAX_EDGES:
        raise ValueError("too many edges")
    ordered, heights, visiting, names = {}, {}, set(), set()

    def visit(key, depth):
        if key not in edges or key in visiting or depth > MAX_DEPTH:
            raise ValueError("unknown reference, cycle or excessive depth")
        if key not in ordered:
            visiting.add(key)
            op, children = edges[key]
            heights[key] = 1 + max((visit(child, depth + 1) for child in children), default=0)
            if heights[key] > MAX_DEPTH:
                raise ValueError("excessive graph depth")
            visiting.remove(key)
            ordered[key] = op, children
        return heights[key]

    for c in spec["claims"]:
        if not isinstance(c, dict) or set(c) != {"id", "root"} or claim_id(c["id"]) in names:
            raise ValueError("expected distinct claim identifiers and roots")
        names.add(c["id"])
        visit(claim_id(c["root"]), 1)
    if len(ordered) != len(edges):
        raise ValueError("unreachable nodes")
    return ordered


def parse(raw):
    if len(raw) > MAX_BYTES:
        raise ValueError("claim graph exceeds 4 MiB")
    spec = claims._decode(raw)
    _plan(spec)
    return spec


def migrate(raw):
    """Preserve v2 conjunction semantics and share equivalent typed leaves."""
    if len(raw) > MAX_BYTES:
        raise ValueError("claim rules exceed 4 MiB")
    nodes, roots = {}, []
    for claim in claims.parse(raw)["claims"]:
        children = {}
        for term in claim["all"]:
            key = "leaf-" + execution.digest(term)
            nodes[key] = term
            children[key] = None
        root = "all-" + execution.digest(list(children))
        nodes[root] = {"all": list(children)}
        roots.append({"id": claim["id"], "root": root})
    return parse(json_bytes({"format": FORMAT, "nodes": nodes, "claims": roots}))


def kleene(op, values):
    """None means unknown. Evidence completeness is tracked independently."""
    if op == "not":
        return None if values[0] is None else not values[0]
    decisive = op == "any"
    if decisive in values:
        return decisive
    return None if None in values else not decisive


def _closure(root, plan, selected=None):
    stack, seen, leaves = [root], set(), []
    while stack:
        key = stack.pop()
        if key in seen:
            continue
        seen.add(key)
        op, children = plan[key]
        if op == "predicate":
            leaves.append(key)
        else:
            stack.extend(reversed(selected[key] if selected else children))
    return leaves


def _receipts(observation):
    return {v for k, v in observation.items() if k == "receipt" or k.endswith("_receipt")}


def evaluate(snaps, report, spec):
    """Evaluate each node once. Emit one shared proof graph and root-specific receipts."""
    plan = _plan(spec)
    comparison = claim_fields.Comparison(snaps, report)
    private = comparison.private
    alias = {k: f"node-{i}" if private else k for i, k in enumerate(plan, 1)}
    proof, facts = {}, {}
    decisions = {s: {} for s in SIDES}
    witness = {s: {} for s in SIDES}
    project_effects = defaultdict(list)
    if not private:
        for effect in report.get("claims", []):
            project_effects[effect["item"]].append({"id": effect["id"], "effect": effect["effect"]})
    for key, (op, children) in plan.items():
        node = spec["nodes"][key]
        item = {"operator": op, "children": [alias[x] for x in children]}
        if op == "predicate":
            fact = comparison.observation(node, "pending")
            facts[key] = fact
            item.update(fact)
            # Directional project claims describe a comparison item. Their
            # effects cannot replace either side's threshold or a missing value.
            impacts = project_effects.get(fact.get("drift_item"))
            if impacts and node["field"] not in claim_fields.FREQUENCY_FIELDS:
                item["project_effects"] = impacts
            item["selector"] = {"field": node["field"]} if private else node
            for side in SIDES:
                result = fact[side]
                decisions[side][key] = None if fact.get("reason") else claim_fields.truth(node, result["actual"])
                if private and result:
                    item[side] = {k: v for k, v in result.items() if k != "actual"}
        else:
            for side in SIDES:
                values = [decisions[side][x] for x in children]
                result = decisions[side][key] = kleene(op, values)
                # One sufficient branch in declared order, no claim of global minimality.
                witness[side][key] = ([children[values.index(result)]]
                                      if (op == "all" and result is False) or (op == "any" and result is True)
                                      else children)
        item["logical"] = {s: decisions[s][key] for s in SIDES}
        proof[alias[key]] = item

    rows, dependencies, required = [], [], {s: {} for s in SIDES}
    # "pending" is an internal measurement label. Only verified complete roots
    # below can become citations, even when an operator has a decisive child.
    for reads in comparison.reads.values():
        reads.batch["citations"].clear()
    total = 0
    for ordinal, claim in enumerate(spec["claims"], 1):
        root = claim["root"]
        name = f"claim-{ordinal}" if private else claim["id"]
        leaves = _closure(root, plan)
        total += len(leaves)
        if total > 250000:
            raise ValueError("too many expanded claim premises")
        gaps = [alias[k] for k in leaves if facts[k].get("reason")]
        before, after = (decisions[s][root] for s in SIDES)
        status = ("undetermined" if gaps else "baseline_false" if not before else
                  "still_holds" if after else "now_false")
        rows.append({"id": name, "root": alias[root], "status": status, "unresolved": gaps,
                     "logical": {"baseline": before, "current": after},
                     "machine_grounded": not gaps, "human_endorsed": False,
                     "witness": {s: [alias[k] for k in _closure(root, plan, witness[s])] for s in SIDES}})
        if not gaps:
            for side, reads in comparison.reads.items():
                keys = {key for k in leaves for key in _receipts(facts[k][side])}
                required[side][name] = keys
                reads.batch["citations"][name] = sorted(keys)
        # Conservative invalidation, including missing or non-decisive branches.
        paths = {spec["nodes"][k]["record"] for k in leaves}
        for k in leaves:
            if "drift_item" in facts[k]:
                ref = report["items"][facts[k]["drift_item"]]["current_ref"]
                paths.add(snaps["current"].evidence_path(ref["record"]) or ref["record"])
        dependencies.append((name, {"sha256:" + digest(p.encode()) if private else p for p in paths}))

    rules = execution.digest(spec)
    manifest = claim_index.manifest(snaps["current"].id, rules, dependencies)
    files = {"dependencies.json": json_bytes(manifest)}
    for side, reads in comparison.reads.items():
        files[f"{side}.reads.json"] = reads.finish(required[side])
    counts = Counter(r["status"] for r in rows)
    result = {"format": "biomount.claim-evaluation.v3", "rules_sha256": rules,
              "software_sha256": execution.implementation().software_sha256,
              "snapshots": {s: snap.id for s, snap in snaps.items()}, "drift_id": report["drift_id"],
              "redacted": private, "contains_sample_data": report["contains_sample_data"],
              "files_sha256": {k: digest(v) for k, v in files.items()},
              "summary": {s: counts[s] for s in claims.STATUSES}, "proof_tree": proof, "claims": rows}
    result["evaluation_id"] = execution.digest(result)
    files["claims.json"] = json_bytes(result)
    return {k: result[k] for k in ("evaluation_id", "rules_sha256", "summary")}, files


def command(argv):
    if argv[:1] == ["migrate"]:
        from .capture import _publish
        parser = argparse.ArgumentParser(prog="bm claim v3 migrate", allow_abbrev=False)
        parser.add_argument("source", type=Path)
        parser.add_argument("--out", type=Path, required=True)
        args = parser.parse_args(argv[1:])
        with args.source.open("rb") as stream:
            spec = migrate(stream.read(MAX_BYTES + 1))
        _publish(args.out, spec)
        print(json.dumps({"format": FORMAT, "rules_sha256": execution.digest(spec)}))
        return 0
    parser = argparse.ArgumentParser(prog="bm claim v3", allow_abbrev=False, description=__doc__,
                                     epilog="Use bm claim v3 migrate INPUT --out FILE to convert v2 rules.")
    claims.options(parser)
    return claims.run(**vars(parser.parse_args(argv)), require_v3=True)
