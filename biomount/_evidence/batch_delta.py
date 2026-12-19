"""Compile row predicates once, compare a complete keyed family, return only bounded deltas."""

from collections import Counter, OrderedDict
from threading import Lock
from concurrent.futures import CancelledError
from hashlib import sha256

from . import belnap, execution, methodology, observed_facts, predicate_core

_POLARITIES = tuple(tuple(bytes([old, new]) for new in range(4)) for old in range(4))
_NAMES = tuple(s.name for s in belnap.Truth)
_JOINS = {name: tuple(tuple(int(belnap.combine(name, [belnap.Truth(i), belnap.Truth(j)]))
                            for j in range(4)) for i in range(4)) for name in ("all", "any", "merge")}
_EVENTS = tuple(tuple(belnap.transition(belnap.Truth(i), belnap.Truth(j)) for j in range(4)) for i in range(4))


def _compile(expr, headers, key, data):
    """Numeric and categorical leaves share validation with the scalar evaluator."""
    fields = {}
    size = 0

    def visit(item, depth):
        nonlocal size
        size += 1
        if not isinstance(item, list) or not item or depth > 12 or size > 64:
            raise ValueError("invalid or excessive batch rule")
        op = item[0]
        if op in _JOINS:
            if len(item) < 3:
                raise ValueError("join needs two or more operands")
            fns, join = [visit(child, depth + 1) for child in item[1:]], _JOINS[op]
            first, rest = fns[0], fns[1:]
            def joined(span):
                result = first(span)
                for fn in rest:
                    result = [join[a][b] for a, b in zip(result, fn(span))]
                return result
            return joined
        if op == "not" and len(item) == 2:
            fn = visit(item[1], depth + 1)
            return lambda span: [(0, 2, 1, 3)[state] for state in fn(span)]
        if len(item) != 3 or op not in (*predicate_core.OPS, "labels", "between"):
            raise ValueError("unsupported batch predicate")
        _, field, target = item
        if field == "log2fc" and field not in headers:
            field = "log2FoldChange"
        if field not in headers or field == key:
            raise ValueError("column missing from one or both editions")
        term = dict(inputs=[dict(handle=field, path=["bound", field])], op=op, value=target)
        _, _, _, numeric = observed_facts.Sources.validate(term)
        observed_facts.Sources.check_column(field, op, target, numeric)
        if fields.setdefault(field, numeric) != numeric:
            raise ValueError("mixed types for a batch column")
        if op == "labels":
            lookup = {x: index for index, group in enumerate(target, 1) for x in group}
            return lambda span: [lookup.get(v, 0) for v in data[field][span]]
        if op == "between":
            low, high = target
            return lambda span: [0 if v is None else 1 if low <= v <= high else 2 for v in data[field][span]]
        if op == "in":
            allowed = frozenset(target)
            return lambda span: [0 if v is None else 1 if v in allowed else 2 for v in data[field][span]]
        if isinstance(target, bool):
            raise ValueError("table cells require numbers or strings")
        fn = predicate_core.OPS[op]
        return lambda span: [0 if v is None else 1 if fn(v, target) else 2 for v in data[field][span]]

    predicate = visit(expr, 0)
    columns = [(field, numeric, "AF" if field == "INFO.AF" else field) for field, numeric in fields.items()]
    return predicate, columns, size


def table(view, handle):
    event = view.sources.events[handle]
    if event["kind"] not in ("table", "anndata-var") or event.get("evidence_type") == "in_silico_prior":
        raise ValueError("batch needs observed table evidence")
    return event, view.sources.parsed[handle]


def _cancelled(flag):
    if flag is not None and flag.is_set():
        raise CancelledError()


class Columns:
    """Small per-channel LRU of typed columns. Never memoize conclusions or share editions."""

    def __init__(self, view):
        self._view = view
        self._lock = Lock()
        self._cache = OrderedDict()
        self._cells = 0
        self._last = None

    def align(self, view, handle, left, right):
        """Retain only the last alignment, in deterministic row order, including absent rows."""
        if view is not self._view:
            raise ValueError("cannot reuse columns across editions")
        with self._lock:
            if self._last and self._last[0] == handle:
                return self._last[1:]
            names = sorted(left) if left is right or left.keys() == right.keys() else sorted(left.keys() | right.keys())
            def ordered(rows):
                if len(rows) == len(names) and list(rows) == names:
                    return tuple(rows.values())
                return tuple(map(rows.get, names))
            a = ordered(left)
            self._last = (handle, names, a, a if left is right else ordered(right))
            return self._last[1:]

    def get(self, handle, left, right, col, flag):
        key = (handle, col)
        with self._lock:
            if key in self._cache:
                self._cache.move_to_end(key)
                return self._cache[key]
            field, numeric, kind = col

            # A bounded dictionary avoids reparsing repeated literals. Stop growing
            # it on high-cardinality columns instead of evicting on every cell.
            known, values = {}, []
            for rows in ((left,) if left is right else (left, right)):
                for start in range(0, len(rows), 1024):
                    _cancelled(flag)
                    for row in rows[start:start+1024]:
                        if row is None:
                            values.append(None)
                            continue
                        raw = row[1][field]
                        if raw in known:
                            value = known[raw]
                        else:
                            value = predicate_core._cell(raw, numeric, kind)
                            if len(known) < 1024:
                                known[raw] = value
                        values.append(value)
            while self._cache and self._cells + len(values) > 1_000_000:
                self._cells -= len(self._cache.popitem(last=False)[1])
            if len(values) <= 1_000_000:
                self._cache[key] = values
                self._cells += len(values)
            return values


def run(view, *, table_id, rule, limit=3, bh=False, columns=None):
    from .fetch import request_cancelled
    if type(limit) is not int or not 0 <= limit <= 10 or type(bh) is not bool:
        raise ValueError("invalid batch limits")
    if not view.config["public"]:
        raise ValueError("batch requires an explicitly public table")
    event, parsed = table(view, table_id)
    (a, left), (b, right) = parsed["baseline"], parsed["current"]
    data = {}
    evaluate, fields, size = _compile(rule, set(a) & set(b), event["key"], data)
    if (len(left) + len(right)) * size > 8_000_000:
        raise ValueError("batch work limit")
    check = bh or event.get("check_bh", False)
    def describe(rows):
        # Reuse only a complete family authenticated when this immutable edition was opened.
        return view.sources.families.get(id(rows)) or methodology.summary(rows, check_bh=check)
    summary = {}
    if check or {"pvalue", "padj"} <= set(a) | set(b):
        summary["baseline"] = describe(left)
        summary["current"] = summary["baseline"] if left is right else describe(right)
    old, new, transitions, examples = [0]*4, [0]*4, Counter(), []
    cancelled = request_cancelled.get()
    bank = Columns(view) if columns is None else columns
    identifiers, first, last = bank.align(view, table_id, left, right)
    count = len(identifiers)
    if count * len(fields) * (1 if left is right else 2) > 2_000_000:
        raise ValueError("column budget exceeded")
    for column in fields:
        data[column[0]] = bank.get(table_id, first, last, column, cancelled)
    pin = sha256(execution.digest([view.pin, table_id, rule, summary]).encode())
    identity = event["identity"]
    # Evaluate bounded vectors so nested joins do not dispatch a Python call per cell.
    for start in range(0, count, 1024):
        _cancelled(cancelled)
        stop = min(start + 1024, count)
        before = evaluate(slice(start, stop))
        after = before if first is last else evaluate(slice(start + count, stop + count))
        for i, (prior, now) in enumerate(zip(before, after), start):
            if identity and first[i] and last[i] and any(first[i][1][k] != last[i][1][k] for k in identity):
                raise ValueError("row identity changed between editions")
            old[prior] += 1
            new[now] += 1
            ident = identifiers[i]
            encoded = ident.encode()
            pin.update(len(encoded).to_bytes(2, "big") + encoded + _POLARITIES[prior][now])
            if prior != now:
                event_name = _EVENTS[prior][now]
                transitions[event_name] += 1
                if len(examples) < limit:
                    examples.append(dict(id=ident, before=_NAMES[prior], after=_NAMES[now], event=event_name))
    changed = sum(transitions.values())
    return dict(rows=count, baseline=dict(zip(_NAMES, old)), current=dict(zip(_NAMES, new)),
                changed=changed, added=count-len(left), removed=count-len(right),
                events=dict(sorted(transitions.items())), examples=examples, omitted=changed-len(examples),
                families=summary, delta_sha256=pin.hexdigest(), lock_sha256=view.pin)
