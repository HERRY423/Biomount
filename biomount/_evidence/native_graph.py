"""Typed graph interchange with the local Rust and WebAssembly verifier."""

import ctypes as ct
import math
from pathlib import Path

from . import belnap
from .belnap import Truth

OPS = ("all", "any", "not", "merge", "predicate")
COMPARISONS = ("==", "!=", "<", "<=", ">", ">=")


def families(view):
    for entry in view.events:
        if entry.get("check_bh"):
            for side, (_, rows) in view.sources.parsed[entry["handle"]].items():
                yield {"handle": entry["handle"], "side": side,
                       "rows": [[name, float(row["pvalue"]), float(row["padj"])]
                                for name, (_, row) in rows.items()]}


def proof(view):
    """All nodes and observations for replay. Include BH pairs only from public declared families."""
    view.public()
    nodes = []
    for key, (op, refs) in view.plan.items():
        node = {"id": key, "op": op, "children": refs}
        if op == "predicate":
            node.update(test=view.config["nodes"][key], readings=view.facts[key])
        nodes.append(node)
    return {"nodes": nodes, "roots": view.config["roots"], "lock_sha256": view.pin,
            "radar_sha256": view.radar["radar_sha256"], "bindings": view.doc["bindings"],
            "families": list(families(view))}


class Kernel:
    """Load only a host-supplied library. No code is loaded from a lock, policy or receipt."""

    def __init__(self, path):
        target = Path(path)
        if not target.is_file():
            raise ValueError("supply the trusted local graph library")
        lib = ct.CDLL(str(target.resolve()))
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

    def _data(self, pairs):
        self.data_reset()
        for a, b in pairs:
            if self.push(a, b):
                raise ValueError("invalid native numeric observation")

    def _leaf(self, node, data):
        op, target = node["op"], node["value"]
        values = [item["actual"] for item in data["observations"]]
        if None in values:
            return Truth.undetermined
        x = values[0]
        if op in ("meta", "posterior"):
            if op == "meta":
                self._data(zip(values[::2], values[1::2]))
                computed = {key: self.stat(i, 0) for i, key in enumerate(("effect", "q", "i2_percent"))}
                ok = computed["effect"] > target[0] and computed["i2_percent"] <= target[1]
            else:
                self._data((bf, 0) for bf in values)
                computed = {"posterior": self.stat(3, target[0])}
                ok = computed["posterior"] >= target[1]
            if any(not math.isclose(data[k], v, rel_tol=1e-12, abs_tol=1e-14) for k, v in computed.items()):
                raise ValueError("native quantitative result differs")
            return Truth.of(ok)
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

    def check_facts(self, view):
        for family in families(view):
            self._data((p, q) for _, p, q in family["rows"])
            if self.stat(4, 0) != 1:
                raise ValueError("native BH family mismatch")
        for side in ("baseline", "current"):
            states = {}
            for k, pair in view.facts.items():
                states[k] = self._leaf(view.config["nodes"][k], pair[side])
                if states[k].name != pair[side]["state"]:
                    raise ValueError("native evidence state differs")
            values = belnap.Radar(view.plan, view.config["roots"], states).values
            if side == "baseline":
                self.check(view.plan, values)
            else:
                for k, value in states.items():
                    i = self.ids[k]
                    if self.state(i) != value.value and self.stage(i, value.value):
                        raise ValueError("native patch rejected")
                self.visited = self.apply()
                if self.visited > len(values) or any(
                        self.state(self.ids[k]) != value.value for k, value in values.items()):
                    raise ValueError("native incremental replay differs")
            if any(values[row["root"]].name != row[side] for row in view.rows.values()):
                raise ValueError("native root differs from receipt")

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
