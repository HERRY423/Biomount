"""Typed graph interchange with the local Rust and WebAssembly verifier."""

import ctypes as ct
import threading
import math
from pathlib import Path

from . import belnap
from .belnap import Truth

OPS = ("all", "any", "not", "merge", "predicate")
COMPARISONS = ("==", "!=", "<", "<=", ">", ">=")


def families(view):
    from . import methodology
    for entry in view.events:
        if entry.get("check_bh"):
            for side, (_, rows) in view.sources.parsed[entry["handle"]].items():
                result = dict(handle=entry["handle"], side=side,
                              rows=[[name, *methodology.probabilities(row)] for name, (_, row) in rows.items()])
                if view.quantitative:
                    check = methodology.bh_family(rows)
                    result.update(precision=check["precision"], excluded=check["excluded"])
                yield result


def proof(view):
    """All nodes and observations for replay. Include BH pairs only from public declared families."""
    from .observation_actions import source_context
    view.public()
    if len(view.plan) > 4096 or sum(len(refs) for _, refs in view.plan.values()) > 16_384:
        raise ValueError("split a large planning graph into smaller browser receipts")
    contexts = source_context(view) if not view.legacy_reader else {}
    nodes = []
    for key, (op, refs) in view.plan.items():
        node = {"id": key, "op": op, "children": refs}
        if op == "predicate":
            node.update(test=view.config["nodes"][key], readings=view.facts[key])
            if contexts and len(node["test"]["inputs"]) == 1:
                handle = node["test"]["inputs"][0]["handle"]
                node["scope"] = dict(context=contexts[handle], retracted=view.sources.events[handle]["retracted"] is True)
        nodes.append(node)
    return {**({"statistics": "1.1.0"} if view.quantitative else {}),
            "nodes": nodes, "roots": view.config["roots"], "lock_sha256": view.pin,
            "radar_sha256": view.radar["radar_sha256"], "bindings": view.doc["bindings"],
            "families": list(families(view))}


class Kernel:
    """Load only a host-supplied library. No code is loaded from a lock, policy or receipt."""

    def __init__(self, path):
        target = Path(path)
        if not target.is_file():
            raise ValueError("supply the trusted local graph library")
        lib = self.library = ct.CDLL(str(target.resolve()))
        u, f = ct.c_uint32, ct.c_double
        for name, result, params in [
            ("graph_reset", None, []), ("edge", u, [u]), ("node", u, [u, u]), ("probe", u, [u, u, u]),
            ("stage", u, [u, u]), ("apply", u, []),
            ("state", u, [u]), ("interval", u, [f, f, f]), ("compare", u, [u, u, f, f]),
            ("data_reset", None, []), ("push", u, [f, f]), ("stat", f, [u, f])
        ]:
            try:
                symbol = getattr(lib, "bm_" + name)
            except AttributeError as exc:
                raise ValueError("incompatible graph library") from exc
            symbol.restype, symbol.argtypes = result, params
            setattr(self, name, symbol)

    def _resident_api(self):
        if hasattr(self, "api"):
            return self.api
        u, f = ct.c_uint32, ct.c_double
        lib = self.library
        for name, result, args in [
                ("new", u, []), ("drop", u, [u]), ("link", u, [u,u]), ("append", u, [u,u,u]), ("restore", u, [u,u,u]),
                ("read", u, [u,u]), ("change", u, [u,u,u]), ("commit", u, [u]), ("changed", u, [u,u]),
                ("arm", u, [u,u,f]), ("factor", u, [u,u]), ("solve", u, [u,u]), ("bits", f, [u,u]),
                ("bound", u, [u, u, u, f, u, u]), ("find", u, [u, u, u, f]),
                ("subsume", u, [u, f, u, u, f])]:
            try:
                fn = getattr(lib, "bm_" + name)
            except AttributeError as exc:
                raise ValueError("rebuild the trusted library for resident graphs") from exc
            fn.restype, fn.argtypes = result, args
        self.api = lib
        return lib

    def resident(self, plan, roots, states, *, restored=None):
        return Resident(self._resident_api(), plan, roots, states, restored)

    def evaluate(self, plan, roots, states):
        with self.resident(plan, roots, states) as graph:
            return graph.values

    def information(self, diagram, index, live):
        # Only probabilities and edge indices cross the C boundary.
        api = self._resident_api()
        handle = api.bm_new()
        if handle == 0xffffffff:
            raise ValueError("native factor handle limit")
        try:
            ids = dict(enumerate(range(4)))
            for j in live:
                i, children = diagram.nodes[j]
                for child, p in zip(children[1:], diagram.weights[i]):
                    if api.bm_arm(handle, ids[child], p):
                        raise ValueError("native factor rejected outcome")
                ids[j] = api.bm_factor(handle, i)
                if ids[j] != len(ids)-1:
                    raise ValueError("native factor rejected variable")
            if api.bm_solve(handle, ids[index]):
                raise ValueError("native marginalization failed")
            out = {i: api.bm_bits(handle, i) for i in range(len(diagram.keys))}
            if not all(math.isfinite(x) and x >= 0 for x in out.values()):
                raise ValueError("invalid native gain")
            return out
        finally:
            api.bm_drop(handle)

    def _data(self, pairs):
        self.data_reset()
        for a, b in pairs:
            if self.push(a, b):
                raise ValueError("invalid native numeric observation")

    def _leaf(self, node, data, *, quantitative=False):
        op, target = node["op"], node["value"]
        values = [item["actual"] for item in data["observations"]]
        if None in values:
            return Truth.undetermined
        x = values[0]
        if op in ("meta", "posterior"):
            conflict = None
            if op == "meta":
                self._data(zip(values[::2], values[1::2]))
                computed = {key: self.stat(i, 0) for i, key in enumerate(("effect", "q", "i2_percent"))}
                ok = computed["effect"] > target[0] and computed["i2_percent"] <= target[1]
                if quantitative and computed["i2_percent"] > target[1]:
                    conflict = "heterogeneity_above_limit"
            else:
                self._data((bf, 0) for bf in values)
                computed = {"posterior": self.stat(3, target[0])}
                ok = computed["posterior"] >= target[1]
                if quantitative and self.stat(6, 0) == 1:
                    conflict = "opposing_bayes_factors"
            if any(not math.isclose(data[k], v, rel_tol=1e-12, abs_tol=1e-14) for k, v in computed.items()):
                raise ValueError("native quantitative result differs")
            if conflict != data.get("conflict_reason"):
                raise ValueError("native quantitative conflict differs")
            return Truth.conflicted if conflict else Truth.of(ok)
        if op in ("in", "labels"):
            groups = [target] if op == "in" else target
            for i, group in enumerate(groups, 1):
                for item in group:
                    if self.compare(3, 0, 0, int(x != item)) == 1:
                        return Truth(i)
            return Truth.falsified if op == "in" else Truth.undetermined
        if op == "between":
            result = self.interval(x, *target)
        else:
            kind = 3 if type(x) in (str, bool) else 0
            a, b = (0, int(x != target)) if kind else (x, target)
            result = self.compare(kind, COMPARISONS.index(op), a, b)
        if result > 1:
            raise ValueError("native comparison rejected")
        return Truth.of(bool(result))

    def check_readings(self, view, reused=()):
        """Validate typed leaves orthogonally to the primary resident graph."""
        for family in families(view):
            self._data((p, q) for _, p, q in family["rows"] if q is not None)
            p_digits, q_digits = family.get("precision", [0, 0])
            if self.stat(5 if view.quantitative else 4, 100 * p_digits + q_digits) != 1:
                raise ValueError("native BH family mismatch")
        for k, pair in view.facts.items():
            if k in reused:
                continue
            for side in ("baseline", "current"):
                observed = self._leaf(view.config["nodes"][k], pair[side], quantitative=view.quantitative)
                if observed.name != pair[side]["state"]:
                    raise ValueError("native evidence state differs")

    def check_facts(self, view):
        """Conformance check for an already loaded reference view."""
        self.check_readings(view)
        states = [{k: pair[side]["state"] for k, pair in view.facts.items()} for side in ("baseline", "current")]
        result = belnap.compare(view.plan, view.config["roots"], *states, native=self)
        self.visited = result["visited"]
        if result["claims"] != view.radar["claims"] or result["events"] != view.radar["events"]:
            raise ValueError("native replay differs from receipt")

    def check(self, plan, values):
        self.graph_reset()
        self.ids = {}
        for k, (op, children) in plan.items():
            if any(self.edge(self.ids[c]) for c in children):
                raise ValueError("native graph rejected edge")
            self.ids[k] = len(self.ids)
            if self.node(OPS.index(op), values[k].value if op == "predicate" else 0) != values[k].value:
                raise ValueError("native graph state differs")

    def flip(self, key, value, root):
        return Truth(self.probe(self.ids[key], value.value, self.ids[root]))


class IntervalIndex:
    """Keep a bounded set of authenticated fields in a worker-local handle."""

    def __init__(self, kernel, capacity=256):
        self.api, self.thread = kernel._resident_api(), threading.current_thread()
        self.handle, self.fields = None, {}
        self.capacity = capacity

    def close(self):
        if self.thread is not threading.current_thread():
            raise ValueError("interval index belongs to another thread")
        if self.handle is not None:
            self.api.bm_drop(self.handle)
            self.handle = None
        self.fields.clear()

    def register(self, bucket):
        if self.thread is not threading.current_thread():
            raise ValueError("interval index belongs to another thread")
        pin = bucket["_pin"]
        if pin not in self.fields:
            if len(self.fields) >= self.capacity:
                self.close()
            if self.handle is None:
                handle = self.api.bm_new()
                if handle == 0xffffffff:
                    raise ValueError("native interval handle limit")
                self.handle = handle
            slot = len(self.fields)
            names = []
            for name, item in sorted(bucket["records"].items()):
                if item["op"] in COMPARISONS[2:]:
                    state = Truth.of(item["state"])
                    if self.api.bm_bound(self.handle, slot, COMPARISONS.index(item["op"]),
                                         item["value"], state, len(names)):
                        self.close()
                        raise ValueError("invalid native interval endpoint")
                    names.append(name)
            self.fields[pin] = slot, names
        return self.fields[pin]

    def lookup(self, bucket, op, cutoff):
        slot, names = self.register(bucket)
        answer = self.api.bm_find(self.handle, slot, COMPARISONS.index(op), cutoff)
        if not answer:
            return None
        proof, state = divmod(answer, 4)
        if state not in (1, 2) or proof >= len(names):
            raise ValueError("invalid native interval proof")
        return bucket["records"][names[proof]], Truth(state)


class Resident:
    """A thread-confined native graph. Python only mirrors changed values for reports."""

    def __init__(self, api, plan, roots, states, restored):
        self.api, self.thread = api, threading.current_thread()
        self.handle = api.bm_new()
        if self.handle == 0xffffffff:
            raise ValueError("native graph handle limit")
        self.ids, self.values, self.leaves, self.outputs = {}, {}, set(), {}
        self.names = list(plan)
        try:
            for i, (k, (op, refs)) in enumerate(plan.items()):
                if any(r not in self.ids or api.bm_link(self.handle, self.ids[r]) for r in refs):
                    raise ValueError("invalid native edge")
                if op == "predicate":
                    self.leaves.add(k)
                value = Truth.of(states[k]) if op == "predicate" else 0
                if restored is not None:
                    self.values[k] = Truth(api.bm_restore(self.handle, OPS.index(op), restored[k]))
                else:
                    self.values[k] = Truth(api.bm_append(self.handle, OPS.index(op), value))
                self.ids[k] = i
            if not plan or not roots or self.leaves != states.keys():
                raise ValueError("invalid native graph or leaves")
            for key, root in roots.items():
                if root not in self.ids:
                    raise ValueError("invalid native root")
                self.outputs.setdefault(root, []).append(belnap.claim_id(key))
        except BaseException:
            self.close()
            raise

    def __enter__(self):
        if self.thread is not threading.current_thread() or self.handle is None:
            raise ValueError("graph is closed or owned by another thread")
        return self

    def __exit__(self, *args):
        self.close()

    def close(self):
        if self.handle is not None:
            self.__enter__()
            self.api.bm_drop(self.handle)
            self.handle = None

    def update(self, changes):
        self.__enter__()
        if not changes.keys() <= self.leaves:
            raise ValueError("only existing evidence leaves can change")
        delta = [(self.ids[k], Truth.of(v)) for k, v in changes.items() if Truth.of(v) != self.values[k]]
        for index, v in delta:
            if self.api.bm_change(self.handle, index, v):
                raise ValueError("native change rejected")
        visited = self.api.bm_commit(self.handle)
        if visited > len(self.names):
            raise ValueError("invalid native batch")
        events = []
        for i in range(visited):
            j = self.api.bm_changed(self.handle, i)
            if j == 0xffffffff:
                break
            k = self.names[j]
            old, new = self.values[k], Truth(self.api.bm_read(self.handle, j))
            self.values[k] = new
            for name in self.outputs.get(k, ()):
                events.append(dict(id=name, baseline=old.name, current=new.name, event=belnap.transition(old, new)))
        if len(events) > 1:
            order = {name: self.ids[k] for k, names in self.outputs.items() for name in names}
            events.sort(key=lambda event: order[event["id"]])
        return {"events": events, "visited": visited}
