"""Resolve only explicit selectors in verified local bytes. Record both polarities per test."""

import csv
import io
import math

from . import execution, predicate_core
from .predicate_core import is_number as _number
from .belnap import Truth


def _valid(value):
    return isinstance(value, str) and 0 < len(value) <= 256 and value.isprintable()


def table(obj, event, *, modern=True, family=None):
    key, where, identity = event["key"], event["where"], event["identity"]
    if (not _valid(key) or not isinstance(where, dict) or not isinstance(identity, list) or
            not all(_valid(s) for s in [*where, *where.values(), *identity]) or key in where or
            event["delimiter"] not in ("\t", ",") or type(event["check_bh"]) is not bool):
        raise ValueError("invalid table selector")
    reader = csv.reader(io.StringIO(obj.decode("utf-8-sig"), newline=""), delimiter=event["delimiter"], strict=True)
    header = next(reader, [])
    if (len(header) != len(set(header)) or not all(_valid(s) for s in header) or
            not {key, *where, *identity} <= set(header)):
        raise ValueError("missing, duplicate or invalid table header")
    rows, pairs = {}, []
    for values in reader:
        if len(values) != len(header) or reader.line_num > 1_000_001:
            raise ValueError("malformed table or too many lines")
        row = dict(zip(header, values))
        if any(row[name] != literal for name, literal in where.items()):
            continue
        ident = row[key]
        if not _valid(ident) or ident in rows or not all(_valid(row[name]) for name in identity):
            raise ValueError("invalid or ambiguous row identity")
        rows[ident] = (reader.line_num, row)
        if event["check_bh"] and not modern:
            p, q = (predicate_core._cell(row[c], True, c) for c in ("pvalue", "padj"))
            if p is None or q is None or p > q:
                raise ValueError("missing or invalid tested probabilities")
            pairs.append((p, q))
    if event["check_bh"] and modern:
        from . import methodology
        check = methodology.summary(rows, check_bh=True)
        if family is not None:
            family.update(check)
    elif event["check_bh"]:
        if not pairs:
            raise ValueError("empty tested family")
        from . import row_evidence
        row_evidence._check_adjustment({"declared": pairs})
    return header, rows


class Sources:
    def __init__(self, events, objects, *, modern=True):
        self.modern = modern
        self.events = {event["handle"]: event for event in events}
        self.parsed, self.families, cache = {}, {}, {}
        for handle, event in self.events.items():
            def parse(pin):
                parser = execution.digest([pin, *(event.get(k) for k in
                                            ("kind", "key", "identity", "delimiter", "where", "check_bh"))])
                if parser not in cache:
                    if event["kind"] == "tool":
                        from . import capture
                        cache[parser] = capture._json(objects[pin])
                    else:
                        checked = {}
                        cache[parser] = table(objects[pin], event, modern=modern, family=checked)
                        if checked:
                            self.families[id(cache[parser][1])] = checked
                return cache[parser]
            a, b = event["baseline"], event["current"]
            self.parsed[handle] = {"baseline": parse(a)}
            self.parsed[handle]["current"] = self.parsed[handle]["baseline"] if a == b else parse(b)

    def resolve(self, ref, side, numeric):
        if not isinstance(ref, dict) or set(ref) != {"handle", "path"}:
            raise ValueError("invalid observation reference")
        handle, path = ref["handle"], ref["path"]
        event = self.events[handle]
        if not isinstance(path, list) or not 1 <= len(path) <= 16:
            raise ValueError("invalid evidence locator")
        obj = self.parsed[handle][side]
        result = {"handle": handle, "source_sha256": event[side], "path": path, "kind": event["kind"]}
        if "evidence_type" in event:
            result["evidence_type"] = event["evidence_type"]
        if event["kind"] == "tool":
            for step in path:
                if isinstance(obj, dict) and _valid(step):
                    obj = obj.get(step)
                elif isinstance(obj, list) and type(step) is int and 0 <= step < len(obj):
                    obj = obj[step]
                else:
                    raise ValueError("invalid tool result path")
            if obj is not None and not (_number(obj) if numeric else
                                        _valid(obj) or type(obj) is bool):
                raise ValueError("expected a scalar tool result of the declared type")
            result.update(tool=event["tool"], actual=obj)
        else:
            header, rows = obj
            if len(path) != 2 or not all(_valid(s) for s in path):
                raise ValueError("select a row and column")
            row, column = path
            if column == "log2fc" and column not in header:
                column = "log2FoldChange"
            if column not in header or column == event["key"]:
                raise ValueError("missing or invalid column")
            result.update(column=column, key=event["key"], actual=None)
            if row in rows:
                line, record = rows[row]
                value = predicate_core._cell(record[column], numeric, "AF" if column == "INFO.AF" else column)
                result.update(line=line, row_sha256=execution.digest(record), actual=value,
                              identity={k: record[k] for k in event["identity"]})
        result["receipt"] = execution.digest(result)
        return result

    @staticmethod
    def validate(term):
        if set(term) != {"inputs", "op", "value"}:
            raise ValueError("invalid observation test")
        refs, op, target = term["inputs"], term["op"], term["value"]
        if not isinstance(refs, list) or not 1 <= len(refs) <= 128:
            raise ValueError("invalid operands")
        if op == "meta":
            if (len(refs) < 4 or len(refs) % 2 or len({execution.digest(r) for r in refs}) != len(refs) or
                    not isinstance(target, list) or len(target) != 2 or not all(_number(x) for x in target)
                    or not 0 <= target[1] <= 100):
                raise ValueError("expected distinct study effects with standard errors")
        elif op == "posterior":
            if (not isinstance(target, list) or len(target) != 2 or
                    not all(_number(x) and 0 < x < 1 for x in target)):
                raise ValueError("provide a prior and threshold strictly between zero and one")
        elif len(refs) != 1:
            raise ValueError("expected one field")
        elif op == "between":
            if not isinstance(target, list) or len(target) != 2 or not all(map(_number, target)) or target[0] > target[1]:
                raise ValueError("expected an ordered, closed interval")
        elif op == "in":
            if (not isinstance(target, list) or not 1 <= len(target) <= 128 or
                    not all(map(_valid, target)) or len(set(target)) != len(target)):
                raise ValueError("expected distinct nominal categories")
        elif op == "labels":
            if not isinstance(target, list) or len(target) != 3 or not all(isinstance(x, list) for x in target):
                raise ValueError("expected three disjoint label lists")
            labels = sum(target, [])
            if not labels or not all(_valid(s) for s in labels) or len(set(labels)) != len(labels):
                raise ValueError("empty, repeated or ambiguous label")
        elif (op in ("==", "!=") and isinstance(target, str) and 0 < len(target) <= 128 << 10
              and target.isprintable() and refs[0]["path"][-1] == "INFO"):
            pass
        elif op not in ("<", "<=", ">", ">=", "==", "!=") or not (
                _number(target) or op in ("==", "!=") and (_valid(target) or type(target) is bool)):
            raise ValueError("expected typed numeric comparison or exact match")
        numeric = op in ("meta", "posterior", "between") or _number(target)
        return refs, op, target, numeric

    @staticmethod
    def check_column(column, op, target, numeric):
        if column in ("pvalue", "padj", "q_value", "FDR", "AF", "INFO.AF"):
            if op == "between":
                if not 0 <= target[0] <= target[1] <= 1:
                    raise ValueError("expected numeric probability bounds")
            elif op not in ("meta", "posterior") and (not numeric or not 0 <= target <= 1):
                raise ValueError("expected a probability threshold")

    def evaluate(self, term):
        refs, op, target, numeric = self.validate(term)
        output = {}
        for side in ("baseline", "current"):
            values = [self.resolve(ref, side, numeric) for ref in refs]
            if any(v.get("evidence_type") == "in_silico_prior" for v in values):
                raise ValueError("a simulation prior may inform planning only")
            actual = [v["actual"] for v in values]
            # Re-reading one file under two handles cannot create extra study weight.
            if op in ("meta", "posterior") and len({(v["source_sha256"], tuple(v["path"][:-1]),
                    v.get("column", v["path"][-1])) for v in values}) != len(values):
                raise ValueError("repeated quantitative observation")
            stats = {}
            self.check_column(values[0].get("column"), op, target, numeric)
            if None in actual:
                state = Truth.undetermined
            elif op == "between":
                state = Truth.of(target[0] <= actual[0] <= target[1])
            elif op == "in":
                state = Truth.of(actual[0] in target)
            elif op == "labels":
                state = next((Truth(i) for i, names in enumerate(target, 1) if actual[0] in names),
                             Truth.undetermined)
            elif op == "posterior":
                if min(actual) <= 0:
                    raise ValueError("positive Bayes factors required")
                logit = math.fsum([math.log(target[0]), -math.log1p(-target[0]),
                                   *(math.log(b) for b in actual)])
                t = math.exp(-abs(logit))
                stats["posterior"] = 1/(1+t) if logit >= 0 else t/(1+t)
                state = Truth.of(stats["posterior"] >= target[1])
                if self.modern and min(actual) <= .1 and max(actual) >= 10:
                    state = Truth.conflicted
                    stats["conflict_reason"] = "opposing_bayes_factors"
            elif op == "meta":
                stats = _meta(actual)
                state = Truth.of(stats["effect"] > target[0] and stats["i2_percent"] <= target[1])
                if self.modern and stats["i2_percent"] > target[1]:
                    state = Truth.conflicted
                    stats["conflict_reason"] = "heterogeneity_above_limit"
            else:
                if not numeric and type(actual[0]) is not type(target):
                    raise ValueError("incompatible literal type")
                state = Truth.of(predicate_core.OPS[op](actual[0], target))
            output[side] = {"state": state.name, "observations": values, **stats}
        for a, b in zip(output["baseline"]["observations"], output["current"]["observations"]):
            if (a.get("column") != b.get("column") or
                    "identity" in a and "identity" in b and a["identity"] != b["identity"]):
                raise ValueError("evidence identity changed")
        return output


def _meta(values):
    effects, errors = values[::2], values[1::2]
    if any(s <= 0 for s in errors):
        raise ValueError("standard errors must be positive")
    try:
        weights = [1 / (s * s) for s in errors]
        mean = math.fsum(x * w for x, w in zip(effects, weights)) / math.fsum(weights)
        q = math.fsum(w * (x - mean)**2 for x, w in zip(effects, weights))
        if not math.isfinite(q) or not math.isfinite(mean):
            raise ValueError("nonfinite weighted result")
        return dict(effect=mean, q=q, i2_percent=max(0., 100 * (q - len(weights) + 1) / q) if q else 0.)
    except ArithmeticError as exc:
        raise ValueError("unstable inverse-variance weights") from exc
