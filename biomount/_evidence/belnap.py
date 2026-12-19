"""Four-valued evidence. Conjunction and disjunction use the truth order.
Merge joins observations of the SAME proposition in the information order.
"""

from collections import defaultdict
from enum import IntEnum
import heapq

from . import execution
from .predicate_core import claim_id


class Truth(IntEnum):
    undetermined = 0
    supported = 1
    falsified = 2
    conflicted = 3

    @classmethod
    def of(cls, value):
        if type(value) is cls:
            return value
        if value is None:
            return cls.undetermined
        if type(value) is bool:
            return cls.supported if value else cls.falsified
        if isinstance(value, str) and value in cls.__members__:
            return cls[value]
        raise ValueError("expected a four-valued observation")

    @property
    def support(self):
        return bool(self.value & 1)

    @property
    def refute(self):
        return bool(self.value & 2)

    def __bool__(self):
        raise TypeError("compare an evidence state explicitly")


def combine(op, values):
    states = [Truth.of(value) for value in values]
    if not states or op not in ("all", "any", "not", "merge"):
        raise ValueError("unknown operator or no operands")
    if op == "not":
        if len(states) != 1:
            raise ValueError("not takes one operand")
        return Truth(states[0].refute + 2 * states[0].support)
    positive = all if op == "all" else any
    negative = all if op == "any" else any
    return Truth(positive(v.support for v in states) + 2 * negative(v.refute for v in states))


def transition(old, new):
    if old == new:
        return "unchanged"
    if new == Truth.supported:
        return "now_supported"
    if new == Truth.conflicted:
        return "conflicted"
    if new == Truth.undetermined:
        return "lost_evidence"
    return "now_false" if old == Truth.supported else "now_falsified"


class Radar:
    """Keep a reverse index. Apply one atomic batch, then emit only changed roots."""

    def __init__(self, plan, roots, observations, *, restored=None):
        self.plan, self.roots = {}, dict(roots)
        self.users, self.outputs = defaultdict(list), defaultdict(list)
        self.values, self.rank = {}, {}
        self.leaves = set()
        from .evidence_session import MAX_NODES, MAX_CLAIMS
        if not 0 < len(plan) <= MAX_NODES or not 0 < len(roots) <= MAX_CLAIMS:
            raise ValueError("invalid radar graph size")
        for key, (op, children) in plan.items():
            refs = tuple(children)
            if any(k not in self.plan for k in refs):
                raise ValueError("expected a topologically ordered graph")
            if op == "predicate":
                if refs:
                    raise ValueError("a predicate cannot have children")
                self.leaves.add(key)
                value = Truth.of(observations[key]) if restored is None else Truth(restored[key])
            else:
                value = combine(op, [self.values[k] for k in refs]) if restored is None else Truth(restored[key])
            self.rank[key] = len(self.plan)
            self.plan[key] = op, refs
            self.values[key] = value
            for child in refs:
                self.users[child].append(key)
        if self.leaves != observations.keys():
            raise ValueError("observations do not match the leaves")
        for name, key in roots.items():
            if key not in self.plan:
                raise ValueError("unknown root")
            self.outputs[key].append(claim_id(name))

    def update(self, changes):
        if not changes.keys() <= self.leaves:
            raise ValueError("only existing evidence leaves can change")
        batch = {k: Truth.of(v) for k, v in changes.items()}
        queued = {k for k, v in batch.items() if v != self.values[k]}
        todo = [(self.rank[k], k) for k in queued]
        heapq.heapify(todo)
        events = []
        while todo:
            _, key = heapq.heappop(todo)
            op, children = self.plan[key]
            old = self.values[key]
            new = batch[key] if op == "predicate" else combine(op, [self.values[c] for c in children])
            if old == new:
                continue
            self.values[key] = new
            for name in self.outputs.get(key, ()):
                events.append(dict(id=name, baseline=old.name, current=new.name, event=transition(old, new)))
            for parent in self.users.get(key, ()):
                if parent not in queued:
                    heapq.heappush(todo, (self.rank[parent], parent))
                    queued.add(parent)
        return {"events": events, "visited": len(queued)}


def compare(plan, roots, before, after, *, native=None, incremental=None):
    from contextlib import nullcontext
    from . import claim_v3
    if before.keys() != after.keys():
        raise ValueError("unmatched evidence")
    restored = incremental.restore(plan, roots) if incremental is not None else None
    resource = (native.resident(plan, roots, before, restored=restored) if native else
                nullcontext(Radar(plan, roots, before, restored=restored)))
    with resource as engine:
        work = engine.update(before)["visited"] if restored is not None else len(plan)
        first = engine.values.copy()
        delta = engine.update(after)
        if incremental is not None:
            incremental.save(engine.values, work, delta["visited"])
    rows, total = [], 0
    for name, root in roots.items():
        leaves = claim_v3._closure(root, plan)
        total += len(leaves)
        if total > 250000:
            raise ValueError("too many expanded dependencies")
        old, new = first[root], engine.values[root]
        rows.append(dict(id=name, root=root, baseline=old.name, current=new.name, event=transition(old, new),
                         support=new.support, refute=new.refute,
                         gaps=[k for k in leaves if engine.values[k] == Truth.undetermined],
                         conflicts=[k for k in _reachable(root, plan) if engine.values[k] == Truth.conflicted],
                         changed=[k for k in leaves if first[k] != engine.values[k]]))
    result = {**delta, "nodes": len(plan), "claims": rows,
              "summary": {s.name: sum(r["current"] == s.name for r in rows) for s in Truth}}
    return result


def _reachable(root, plan):
    seen, stack = set(), [root]
    while stack:
        key = stack.pop()
        if key not in seen:
            yield key
            seen.add(key)
            stack.extend(reversed(plan[key][1]))


def from_verified(prepared):
    """A discovery view over v3. Leave legacy status and proof completeness unchanged."""
    import json
    from . import claim_fields, claim_v3
    snaps, _, graph = prepared
    result, files = claim_v3.evaluate(*prepared)
    doc = json.loads(files["claims.json"])
    if doc["redacted"]:
        raise ValueError("radar requires public evidence")
    plan = claim_v3._plan(graph)
    roots = {c["id"]: c["root"] for c in graph["claims"]}
    def side(which):
        out = {}
        for k, item in doc["proof_tree"].items():
            if item["operator"] != "predicate":
                continue
            term = item["selector"]
            truth = item["logical"][which]
            # A two-sided v3 gap is conservative. A locked table can still
            # establish the other side independently from its verified cells.
            if item.get("reason") == "missing_workflow_cell":
                value = snaps[which].artifact["cells"][term["column"]]
                truth = None if value is None else claim_fields.truth(term, value)
            out[k] = truth
        return out
    report = compare(plan, roots, side("baseline"), side("current"))
    report["evaluation_id"] = result["evaluation_id"]
    return {**report, "radar_sha256": execution.digest(report)}
