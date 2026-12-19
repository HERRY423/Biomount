"""Evaluate an acyclic three-valued claim graph against two verified snapshots."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from . import claim_fields, claims, execution, readset
from .predicate_core import MAX_BYTES
from .projects import json_bytes
from .readset import claim_id
from .snapshots import digest
from .workspace import SIDES

FORMAT = "biomount.claim.v3"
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
    return _migrate(claims.parse(raw))


def _intern(nodes, node):
    """Use the same typed keys for migrated JSON and source expressions."""
    if "field" in node:
        key = "leaf-" + execution.digest(node)
    elif "all" in node:
        key = "all-" + execution.digest(node["all"])
    else:
        key = "node-" + execution.digest(node)
    nodes[key] = node
    if len(nodes) > MAX_NODES:
        raise ValueError("excessive graph size")
    return key


def _migrate(spec):
    """Lower an already validated flat document into the shared graph."""
    nodes, roots = {}, []
    for claim in spec["claims"]:
        children = dict.fromkeys(_intern(nodes, term) for term in claim["all"])
        root = _intern(nodes, {"all": list(children)})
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


def presentation(doc):
    """Expand shared leaves only for display. Preserve each evaluated root's truth and status."""
    nodes = doc["proof_tree"]
    plan = {k: (v["operator"], v["children"]) for k, v in nodes.items()}
    result = []
    count = 0
    for row in doc["claims"]:
        leaves = _closure(row["root"], plan)
        count += len(leaves)
        if count > 250000:
            raise ValueError("too many expanded claim premises")
        terms = []
        for key in leaves:
            item = nodes[key]
            term = {**item["selector"], "node": key}
            if "reason" in item:
                term["reason"] = item["reason"]
            for side in SIDES:
                term[side] = ({**item[side], "pass": item["logical"][side]} if item[side] else None)
            terms.append(term)
        result.append({**row, "premises": terms, "unresolved_premises": [
            i for i, key in enumerate(leaves, 1) if nodes[key].get("reason")]})
    return result


def _receipts(observation):
    return {v for k, v in observation.items() if k == "receipt" or k.endswith("_receipt")}


def evaluate(snaps, report, spec, *, _receipt_engine=None):
    """Evaluate each node once. Emit one shared proof graph and root-specific receipts."""
    pins = claims.study_pins.get()
    if pins and (any(snaps[side].id != pins[side] for side in SIDES)
                 or execution.digest(spec) != pins["graph_sha256"]):
        raise ValueError("evidence or graph changed after locking")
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
    manifest = readset.dependency_manifest(snaps["current"].id, rules, dependencies)
    files = {"dependencies.json": json_bytes(manifest)}
    for side, reads in comparison.reads.items():
        files[f"{side}.reads.json"] = reads.finish(required[side])
    counts = Counter(r["status"] for r in rows)
    engine = _receipt_engine or execution.claim_kernel()
    result = {"format": "biomount.claim-evaluation.v3", "rules_sha256": rules,
              "software_sha256": engine.software_sha256, "semantics": execution.CLAIM_SEMANTICS,
              "snapshots": {s: snap.id for s, snap in snaps.items()}, "drift_id": report["drift_id"],
              "redacted": private, "contains_sample_data": report["contains_sample_data"],
              "files_sha256": {k: digest(v) for k, v in files.items()},
              "summary": {s: counts[s] for s in claims.STATUSES}, "proof_tree": proof, "claims": rows}
    result["evaluation_id"] = execution.digest(result)
    files["claims.json"] = json_bytes(result)
    return {k: result[k] for k in ("evaluation_id", "rules_sha256", "summary")}, files


def verify(doc, files):
    """Verify an unredacted graph, selections and witnesses without a snapshot replay."""
    from . import readset

    def _require(ok):
        if not ok:
            raise ValueError("inconsistent claim graph or receipt")

    def _json(raw):
        parsed = json.loads(raw)
        _require(json_bytes(parsed) == raw)
        return parsed

    _require(set(files) == set(claims.GRAPH_FILES)
             and files["claims.json"] == json_bytes(doc)
             and execution.digest({k: v for k, v in doc.items() if k != "evaluation_id"}) == doc["evaluation_id"])
    _require(doc["format"] == "biomount.claim-evaluation.v3"
             and doc["redacted"] is False and doc["contains_sample_data"] is False
             and doc["files_sha256"] == {k: digest(v) for k, v in files.items() if k != "claims.json"})
    nodes, rows = doc["proof_tree"], doc["claims"]
    _require(len(rows) <= 250000)
    # Reconstruct the published public predicates and require the same acyclic rules.
    rules = {"format": FORMAT, "nodes": {},
             "claims": [{"id": r["id"], "root": r["root"]} for r in rows]}
    for k, node in nodes.items():
        op, refs = node["operator"], node["children"]
        _require(op in ("predicate", "all", "any", "not") and isinstance(refs, list))
        if op == "predicate":
            _require(not refs)
            rules["nodes"][k] = node["selector"]
        else:
            _require(op != "not" or len(refs) == 1)
            rules["nodes"][k] = {op: refs[0] if op == "not" else refs}
    _require(execution.digest(rules) == doc["rules_sha256"])
    plan = _plan(rules)
    batches = {s: _json(files[s + ".reads.json"]) for s in SIDES}
    witnesses = {s: {} for s in SIDES}
    for side in SIDES:
        batch = batches[side]
        _require(batch["format"] == readset.FORMAT and batch["snapshot_id"] == doc["snapshots"][side]
                 and batch["contains_sample_data"] is False)
        _require(set(batch["citations"]) == {row["id"] for row in rows if row["machine_grounded"]})
        for key, item in batch["reads"].items():
            _require(digest(json_bytes(item["selection"])) == key
                     and type(item["delivered"]) is int and type(item["fetched"]) is int
                     and 0 <= item["delivered"] <= item["fetched"])
        for key, (op, refs) in plan.items():
            node = nodes[key]
            if op == "predicate":
                if node.get("reason"):
                    outcome = None
                else:
                    observation = node[side]
                    receipt = batch["reads"][observation["receipt"]]
                    selection = receipt["selection"]
                    raw = json_bytes(observation["actual"])
                    _require(receipt["delivered"] > 0 and selection["byte_range"] == [0, len(raw)]
                             and selection["selection_size"] == len(raw)
                             and selection["payload_sha256"] == digest(raw))
                    outcome = claim_fields.truth(node["selector"], observation["actual"])
            else:
                values = [nodes[r]["logical"][side] for r in refs]
                outcome = kleene(op, values)
                short = (op == "all" and outcome is False) or (op == "any" and outcome is True)
                witnesses[side][key] = [refs[values.index(outcome)]] if short else refs
            _require(node["logical"][side] is outcome)
    deps = _json(files["dependencies.json"])
    _require(deps == readset.dependency_manifest(doc["snapshots"]["current"], doc["rules_sha256"],
                                           [(d["id"], d["dependencies"]) for d in deps["claims"]]))
    _require([d["id"] for d in deps["claims"]] == [row["id"] for row in rows])
    expanded = 0
    for row, dep in zip(rows, deps["claims"]):
        root = row["root"]
        leaves = _closure(root, plan)
        _require({nodes[k]["selector"]["record"] for k in leaves} <= set(dep["dependencies"]))
        expanded += len(leaves)
        _require(expanded <= 250000)
        gaps = [k for k in leaves if nodes[k].get("reason")]
        before, after = (nodes[root]["logical"][s] for s in SIDES)
        status = "undetermined" if gaps else "baseline_false" if not before else "still_holds" if after else "now_false"
        _require(row["status"] == status and row["unresolved"] == gaps and row["machine_grounded"] is (not gaps)
                 and row["human_endorsed"] is False and row["logical"] == nodes[root]["logical"])
        for side in SIDES:
            _require(row["witness"][side] == _closure(root, plan, witnesses[side]))
            if not gaps:
                keys = {v for k in leaves for v in _receipts(nodes[k][side])}
                batch = batches[side]
                _require(sorted(keys) == batch["citations"][row["id"]] and
                         all(batch["reads"][k]["delivered"] > 0 for k in keys))
    counts = Counter(r["status"] for r in rows)
    _require(doc["summary"] == {k: counts[k] for k in claims.STATUSES})
    return batches


def command(argv):
    if argv[:1] == ["migrate"]:
        from .capture import _publish
        parser = argparse.ArgumentParser(prog="bm claim migrate", allow_abbrev=False)
        parser.add_argument("source", type=Path)
        parser.add_argument("--out", type=Path, required=True)
        args = parser.parse_args(argv[1:])
        with args.source.open("rb") as stream:
            spec = migrate(stream.read(MAX_BYTES + 1))
        _publish(args.out, spec)
        print(json.dumps({"format": FORMAT, "rules_sha256": execution.digest(spec)}))
        return 0
    parser = argparse.ArgumentParser(prog="bm claim v3", allow_abbrev=False, description=__doc__,
                                     epilog="Use bm claim migrate INPUT --out FILE to convert v2 rules.")
    claims.options(parser)
    return claims.run(**vars(parser.parse_args(argv)), require_v3=True)
