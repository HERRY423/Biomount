"""Portable statements bind scientific scope and a normalized rule, independent of local names."""

from datetime import date
import re

from . import a2a_facts as wire, belnap, observed_facts, predicate_core

_HASH = re.compile("[0-9a-f]{64}")
_FIELD = re.compile(r"[A-Za-z][A-Za-z0-9_.-]{0,79}(?:~[1-9][0-9]?)?")
_PACK = re.compile(r"[a-z][a-z0-9_-]{0,47}/[a-z][a-z0-9_-]{0,47}")
_IDS = {
    "HGNC": r"[1-9][0-9]{0,9}",
    "Ensembl": r"ENS[A-Z]{0,6}[GTPR][0-9]{11}(?:\.[1-9][0-9]*)?",
    "UniProt": r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[1-9][0-9]*)?",
    "ga4gh": r"(?:VA|CX|CN|SL|SQ)\.[A-Za-z0-9_-]{32}",
}
_JOINS = ("all", "any", "merge", "not")
# packs/rnaseq/robust-de/1.0.0.json. A sender cannot give the registry name to a weaker test.
_ROBUST = [["<", "padj", .05], [">", "log2FoldChange", 1], [">", "edgeR_logFC", 0],
           ["<", "edgeR_FDR", .05], [">=", "donors", 4], [">", "loo_min_logFC", 0],
           ["<", "loo_max_FDR", .05]]


def curie(text):
    if not isinstance(text, str) or len(text) > 96:
        raise ValueError("expected a short entity CURIE")
    prefix, _, key = text.partition(":")
    if prefix.lower() == "vrs":
        prefix = "ga4gh"
    for name, pattern in _IDS.items():
        if prefix.lower() == name.lower():
            if name in ("Ensembl", "UniProt"):
                key = key.upper()
            if re.fullmatch(pattern, key):
                return name + ":" + key
    raise ValueError("expected HGNC, Ensembl, UniProt or GA4GH VRS CURIE")


def _scope(scope):
    if (not isinstance(scope, dict) or not 1 <= len(scope) <= 12
            or len({k.casefold() for k in scope if isinstance(k, str)}) != len(scope)
            or not all(_FIELD.fullmatch(k) and isinstance(v, str) and 1 <= len(v) <= 160 and v.isprintable()
                       and v == v.strip() for k, v in scope.items())):
        raise ValueError("declare a nonempty scientific scope, including contrast or condition")
    return scope


def _join(op, children):
    # Flatten the associative operators to remove accidental graph shape and ordering.
    nested = []
    for child in children:
        nested.extend(child[1:] if op != "not" and child[0] == op else [child])
    return [op, *sorted(nested, key=wire.canonical)]


def _id(text):
    return isinstance(text, str) and bool(_HASH.fullmatch(text))


def _day(value):
    if value is not None and (not isinstance(value, str) or date.fromisoformat(value).isoformat() != value):
        raise ValueError("invalid observation date")
    return value


def _match_entity(row, entity):
    # A bare symbol needs the issuer's mapping. Explicit identifiers are independently checkable.
    if re.fullmatch(_IDS["Ensembl"], row.upper()):
        row = "Ensembl:" + row
    if row.partition(":")[0].lower() in {"hgnc", "ensembl", "uniprot", "ga4gh", "vrs"} and ":" in row:
        if curie(row) != entity:
            raise ValueError("declared entity disagrees with the observed row")


def _selectors(scope, selectors):
    declared = {k.casefold(): v for k, v in scope.items()}
    if (not isinstance(selectors, dict) or len(selectors) > len(scope)
            or any(not isinstance(v, str) or declared.get(k.casefold()) != v for k, v in selectors.items())):
        raise ValueError("include the observed assembly and selection criteria in the scope")


def _literal(op, value):
    if op == "in":
        return sorted(value)
    if op == "labels":
        return [sorted(group) for group in value]
    return value


def table_spec(event):
    """Public key and row selection needed for optional independent byte replay."""
    spec = {"key": event["key"]}
    if event["delimiter"] != "\t":
        spec["delimiter"] = event["delimiter"]
    if event["where"]:
        spec["where"] = event["where"]
    return spec


def _assign(view, name, entity, scope):
    slots, values, source, records = {}, {}, {}, {}
    for leaf in view.leaves(name):
        for obs in view.facts[leaf]["current"]["observations"]:
            handle, path = obs["handle"], obs["path"]
            event = view.sources.events[handle]
            if event.get("evidence_type") == "in_silico_prior" or event["kind"] == "anndata-obs":
                raise ValueError("private data or simulation cannot be signed as an observation")
            ctx = getattr(view, "table_context", {}).get(handle, {})
            selectors = dict(event.get("where", {}))
            for key, value in obs.get("identity", {}).items():
                if key.casefold() in ("assembly", "taxon", "contrast", "condition", "tissue"):
                    selectors[key] = value
            _selectors(scope, selectors)
            if ctx.get("assembly"):
                _selectors(scope, {"assembly": ctx["assembly"]})
                selectors["assembly"] = ctx["assembly"]
            if event["kind"] != "tool":
                _match_entity(path[0], entity)
            base = obs.get("column", path[-1])
            if not isinstance(base, str) or not _FIELD.fullmatch(base) or "~" in base:
                raise ValueError("use named observation fields for portable rules")
            key = (handle, tuple(path))
            if key in records and wire.canonical(records[key]["actual"]) != wire.canonical(obs["actual"]):
                raise ValueError("ambiguous observation type")
            records[key] = {**obs, "base": base, "selectors": selectors}
    counts = {}
    for key, obs in sorted(records.items(), key=lambda kv: wire.canonical([kv[1]["base"], kv[1]["path"], kv[0][0]])):
        base, event = obs["base"], view.sources.events[obs["handle"]]
        counts[base] = counts.get(base, 0) + 1
        token = base if counts[base] == 1 else f"{base}~{counts[base]}"
        group = source.setdefault(obs["handle"], dict(sha256=obs["source_sha256"], observed_on=event["observed_on"],
                                  retracted=event["retracted"], bh=bool(event.get("check_bh")), fields={}))
        if obs["selectors"]:
            group["selectors"] = obs["selectors"]
        group["fields"][token] = obs["path"]
        if event["kind"] == "tool":
            group["tool"] = event["tool"]
        else:
            group["table"] = table_spec(event)
        slots[key], values[token] = token, obs["actual"]
    return slots, values, list(source.values())


def derive(view, name, entity, scope, pack):
    view.public()
    if name not in view.rows or view.legacy_reader:
        raise ValueError("expected a current public claim")
    entity, scope = curie(entity), _scope(scope)
    slots, values, sources = _assign(view, name, entity, scope)
    remaining = 128

    def walk(key, depth=0):
        nonlocal remaining
        remaining -= 1
        if depth > 16 or remaining < 0:
            raise ValueError("split large claims before signing")
        op, children = view.plan[key]
        if children:
            return _join(op, [walk(k, depth + 1) for k in children])
        node = view.config["nodes"][key]
        inputs = [slots[(ref["handle"], tuple(ref["path"]))] for ref in node["inputs"]]
        if node["op"] in ("posterior", "meta"):
            if not view.quantitative:
                raise ValueError("re-evaluate historical statistics before issuing")
            if node["op"] == "meta":
                inputs = [x for pair in sorted(zip(inputs[::2], inputs[1::2])) for x in pair]
            else:
                inputs.sort()
        return [node["op"], inputs if len(inputs) > 1 else inputs[0], _literal(node["op"], node["value"])]

    if any(s["bh"] for s in sources) and not view.quantitative:
        raise ValueError("re-evaluate historical multiple testing before issuing")
    rule = walk(view.rows[name]["root"])
    summary = dict(entity=entity, scope=scope, pack=pack, rule=rule, values=values)
    verdict = _evaluate(summary, sources)
    if verdict["status"] != view.rows[name]["current"]:
        raise ValueError("observation replay disagrees with sealed conclusion")
    return dict(v=1, lock=view.pin, summary={**summary, **verdict}, sources=sources)


class _Inputs(observed_facts.Sources):
    """Reuse the pinned evaluator on typed values. No file reads or sender-supplied code."""

    def __init__(self, summary, sources):
        values = summary["values"]
        self.modern, self.values, self.refs = True, values, {}
        self.used = set()
        if not isinstance(sources, list) or not 1 <= len(sources) <= 32 or not isinstance(values, dict):
            raise ValueError("invalid portable sources")
        for src in sources:
            if (not isinstance(src, dict) or set(src) - {"tool", "table", "selectors"} != {"sha256", "observed_on", "retracted", "bh", "fields"}
                    or not _id(src["sha256"]) or type(src["bh"]) is not bool or not isinstance(src["fields"], dict)
                    or not src["fields"] or src["retracted"] is not None and type(src["retracted"]) is not bool):
                raise ValueError("malformed source attestation")
            _day(src["observed_on"])
            _selectors(summary["scope"], src.get("selectors", {}))
            if ("tool" in src) == ("table" in src):
                raise ValueError("declare one source type")
            if "tool" in src:
                predicate_core.claim_id(src["tool"])
                if src["bh"]:
                    raise ValueError("tool results cannot attest a BH family")
            else:
                spec = src["table"]
                if (not isinstance(spec, dict) or set(spec) - {"delimiter", "where"} != {"key"}
                        or not observed_facts._valid(spec["key"]) or spec.get("delimiter", ",") != ","
                        or spec["key"] in spec.get("where", {})):
                    raise ValueError("invalid portable table selector")
                _selectors(summary["scope"], spec.get("where", {}))
            for name, path in src["fields"].items():
                column = name.partition("~")[0]
                if (name in self.refs or not _FIELD.fullmatch(name) or not isinstance(path, list)
                        or not 1 <= len(path) <= 16 or not all(observed_facts._valid(x) or
                            type(x) is int and 0 <= x <= 1_000_000 for x in path)
                        or "tool" not in src and (len(path) != 2 or not isinstance(path[0], str))
                        or column != path[-1] and (column, path[-1]) != ("log2FoldChange", "log2fc")):
                    raise ValueError("invalid observation locator")
                ref = {"source_sha256": src["sha256"], "path": path, "bh": src["bh"]}
                if "tool" not in src:
                    _match_entity(path[0], summary["entity"])
                    if column == src["table"]["key"]:
                        raise ValueError("a table key cannot serve as a measurement")
                    ref["column"] = column
                self.refs[name] = ref
        if not 1 <= len(values) <= 64 or values.keys() != self.refs.keys():
            raise ValueError("unmatched portable observations")

    def resolve(self, ref, side, numeric):
        name = ref["handle"]
        result, value = self.refs[name], self.values[name]
        if value is not None:
            if numeric:
                if not predicate_core.is_number(value):
                    raise ValueError("expected a finite number")
                if result.get("column") in ("pvalue", "padj", "q_value", "AF", "INFO.AF", "FDR") and not 0 <= value <= 1:
                    raise ValueError("invalid probability")
            elif not observed_facts._valid(value) and type(value) is not bool:
                raise ValueError("expected a nominal value")
        self.used.add(name)
        return dict(result, actual=value)


def _evaluate(summary, sources):
    rule = summary["rule"]
    if (curie(summary["entity"]) != summary["entity"] or not _PACK.fullmatch(summary["pack"])):
        raise ValueError("invalid or noncanonical proposition")
    _scope(summary["scope"])
    inputs = _Inputs(summary, sources)
    if summary["pack"] == "rnaseq/robust-de":
        if wire.canonical(rule) != wire.canonical(_join("all", _ROBUST)):
            raise ValueError("rule disagrees with rnaseq/robust-de 1.0.0")
        if len(sources) != 1 or "tool" in sources[0] or len({p[0] for p in sources[0]["fields"].values()}) != 1:
            raise ValueError("robust-de requires one matched gene row")
    gaps, conflicts = set(), set()
    remaining = 128

    def walk(expr, depth=0):
        nonlocal remaining
        remaining -= 1
        if not isinstance(expr, list) or not expr or remaining < 0 or depth > 16:
            raise ValueError("invalid or oversized portable predicate")
        op = expr[0]
        if op in _JOINS:
            if len(expr) < (2 if op == "not" else 3) or expr != _join(op, expr[1:]):
                raise ValueError("noncanonical portable rule")
            state = belnap.combine(op, [walk(sub, depth + 1) for sub in expr[1:]])
            if state == belnap.Truth.conflicted:
                conflicts.add("conflicting_evidence")
            return state
        op, names, target = expr
        if isinstance(names, list):
            if len(names) < 2 or op == "posterior" and names != sorted(names) or (
                    op == "meta" and names != [x for pair in sorted(zip(names[::2], names[1::2])) for x in pair]):
                raise ValueError("noncanonical quantitative inputs")
        else:
            names = [names]
        if target != _literal(op, target):
            raise ValueError("noncanonical comparison")
        refs = [dict(handle=name, path=inputs.refs[name]["path"]) for name in names]
        term = dict(inputs=refs, op=op, value=target)
        result = inputs.evaluate(term)["current"]
        state = belnap.Truth.of(result["state"])
        if state == belnap.Truth.undetermined:
            gaps.update([n for n in names if inputs.values[n] is None] or names)
        if state == belnap.Truth.conflicted:
            conflicts.add(result.get("conflict_reason", "conflicting_labels"))
        return state

    state = walk(rule)
    if inputs.used != inputs.refs.keys():
        raise ValueError("unused evidence in capsule")
    tests = [ref["bh"] for ref in inputs.refs.values() if ref.get("column") == "padj"]
    return dict(status=state.name, gaps=sorted(gaps), conflicts=sorted(conflicts), bh_valid=bool(tests) and all(tests))


def replay(payload):
    """Recompute logical claims, including gaps. BH remains a source attestation."""
    try:
        if set(payload) - {"pointer"} != {"v", "issuer", "card", "lock", "summary", "sources"} or (
                type(payload["v"]) is not int or payload["v"] != 1 or not _id(payload["lock"]) or not _id(payload["card"])):
            raise ValueError("unknown capsule profile")
        summary = payload["summary"]
        if set(summary) != {"entity", "scope", "pack", "rule", "values", "status", "gaps", "conflicts", "bh_valid"}:
            raise ValueError("invalid signed summary")
        verdict = _evaluate(summary, payload["sources"])
        if any(wire.canonical(summary[k]) != wire.canonical(v) for k, v in verdict.items()):
            raise ValueError("stated verdict differs from supplied observations")
        if "pointer" in payload:
            from . import fact_ranges
            fact_ranges.validate(payload)
        return wire.pin({k: summary[k] for k in ("entity", "scope", "pack", "rule")})
    except (TypeError, KeyError, IndexError, AttributeError, RecursionError, ArithmeticError) as exc:
        raise ValueError("invalid portable rule or source") from exc


def audit_tables(payload, blobs):
    """Recheck every signed value and declared BH family from independently obtained whole tables."""
    from . import evidence_session as session, snapshots
    sources = payload["sources"]
    if (not isinstance(blobs, dict) or set(blobs) != {src["sha256"] for src in sources}
            or any("table" not in src for src in sources)):
        raise ValueError("provide all and only the signed public tables")
    total = 0
    for pin, data in blobs.items():
        if (not isinstance(data, bytes) or not 0 < len(data) <= session.MAX_OBJECT
                or snapshots.digest(data) != pin):
            raise ValueError("unexpected or changed source bytes")
    results = []
    for src in sources:
        pin, table = src["sha256"], src["table"]
        total += len(blobs[pin])
        if total > session.MAX_TOTAL:
            raise ValueError("source replay budget exceeded")
        event = dict(handle="@e1", kind="table", key=table["key"], where=table.get("where", {}),
                     delimiter=table.get("delimiter", "\t"), identity=[], check_bh=src["bh"], current=pin, baseline=pin)
        if session._restricted("table", blobs[pin], event):
            raise ValueError("cannot audit marked private bytes")
        reader = observed_facts.Sources([event], blobs)
        rows = reader.parsed["@e1"]["current"][1]
        for name, path in src["fields"].items():
            signed = payload["summary"]["values"][name]
            actual = reader.resolve(dict(handle="@e1", path=path), "current", predicate_core.is_number(signed))
            if actual["column"] != name.partition("~")[0] or wire.canonical(actual["actual"]) != wire.canonical(signed):
                raise ValueError("signed measurement differs from source bytes")
            if path[0] in rows:
                record = rows[path[0]][1]
                if any(k in record and record[k] != v for k, v in src.get("selectors", {}).items()):
                    raise ValueError("signed selection differs from source bytes")
        results.append(dict(sha256=pin, fields=len(src["fields"]), rows=len(rows),
                            family=reader.families.get(id(rows))))
    replay(payload)
    return dict(tables=results, source_bytes_verified=True, replayed_rule=True,
                bh_assurance="recomputed_from_declared_family" if payload["summary"]["bh_valid"] else "none")
