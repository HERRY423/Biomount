"""Declarative, offline Markdown. Trust attaches to individual slots, never to prose."""

from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal
from html import escape
import json
from copy import deepcopy
from pathlib import Path
import re

from . import belnap, claims, execution
from .projects import json_bytes
from .snapshots import digest

FORMAT = "biomount.living-report/1"
_NAME = r"[A-Za-z][A-Za-z0-9_-]{0,79}"
_SLOT = re.compile(r"(?<!\\)@(val|table|status):(" + _NAME + r")(?![A-Za-z0-9_-])")
_PREFIX = re.compile(r"(?<!\\)@(?:val|table|status):")
_ADVICE = (
    ("causality", re.compile(r"\b(?:causes?|caused|proves?|cures?|guarantees?)\b|导致|证实|必然", re.I)),
    ("treatment", re.compile(r"\b(?:therapy|prescribe|dosage|should (?:immediately )?(?:start|take|receive))\b"
                              r"|应立即|建议用药|剂量", re.I)),
    ("unbound_measurement", re.compile(
        r"(?i)(?:\b(?P<field>[a-z][a-z0-9_.-]{0,63})\s*(?P<op>[=<>≤≥:])\s*"
        r"(?P<number>[-+]?(?:\d{1,32}(?:\.\d{0,32})?|\.\d{1,32})(?:e[-+]?\d{1,3})?)(?![\de])(?P<percent>\s*%)?"
        r"|(?<!\d)\d{1,32}(?:\.\d{1,32})?\s*(?:%|mg\b|μg\b|倍))")),
)
_STANCE = re.compile(r"\b(?:(not|never|no longer)\s+)?(supported|falsified|undetermined|conflicted)\b", re.I)
_MEASURES = {"pvalue", "padj", "fdr", "af", "log2foldchange", "q"}
_MAX = 1 << 20


def _name(s):
    if not isinstance(s, str) or not re.fullmatch(_NAME, s):
        raise ValueError("use a short ASCII identifier for a report handle")
    return s


def _cell(value):
    if value is None:
        return "NA"
    if not isinstance(value, str):
        return json.dumps(value, allow_nan=False)
    if not value.isprintable() or len(value) > 2048:
        raise ValueError("use a short printable value in Markdown")
    # Encode markup, link, autolink, table and interpolation delimiters in observations.
    return re.sub(r"([\\|*_\x60~\[\]{}()#!+@>$])", lambda m: "&#%d;" % ord(m[0]), escape(value))


def _paragraphs(template):
    if isinstance(template, str):
        # Preserve whitespace and Markdown lists. Only blank lines split paragraphs.
        chunks = re.split(r"(\r?\n(?:[ \t]*\r?\n)+)", template)
        paragraphs = [{"id": "p%d" % (i // 2 + 1), "text": s, "after": "".join(chunks[i+1:i+2])}
                      for i, s in enumerate(chunks) if i % 2 == 0]
    else:
        if not isinstance(template, dict) or set(template) != {"paragraphs"} or not isinstance(template["paragraphs"], list):
            raise ValueError("expected Markdown or a paragraphs AST")
        paragraphs = []
        for part in template["paragraphs"]:
            if not isinstance(part, dict) or set(part) - {"depends"} != {"id", "text"}:
                raise ValueError("each paragraph needs id, text and optional depends")
            paragraphs.append({**part, "after": "\n\n"})
        if paragraphs:
            paragraphs[-1]["after"] = ""
    if not 1 <= len(paragraphs) <= 4096:
        raise ValueError("invalid paragraph count")
    ids, line = set(), 1
    for entry in paragraphs:
        name, text, depends = _name(entry["id"]), entry["text"], entry.get("depends", [])
        if name in ids or not isinstance(text, str) or not isinstance(depends, list):
            raise ValueError("invalid or duplicate paragraph")
        if len(_PREFIX.findall(text)) != len(_SLOT.findall(text)):
            raise ValueError(f"malformed report handle in {name}")
        ids.add(name)
        entry["line"] = line
        line += (text + entry["after"]).count("\n")
    return paragraphs


def _observations(view, claim):
    for leaf in view.leaves(claim):
        for obs in view.facts[leaf]["current"]["observations"]:
            yield leaf, obs


def _select(view, spec):
    if isinstance(spec, str):
        spec = {"claim": spec}
    if (not isinstance(spec, dict) or set(spec) - {"claim", "column", "row", "handle", "path"}
            or spec.get("claim") not in view.rows):
        raise ValueError("bind a value to a claim and an optional selector")
    options = {}
    for leaf, obs in _observations(view, spec["claim"]):
        if all((obs["path"][0] if k == "row" else obs.get(k)) == v for k, v in spec.items() if k != "claim"):
            options[execution.digest([obs["handle"], obs["path"]])] = leaf, obs
    if len(options) != 1:
        raise ValueError(f"select exactly one observation for {spec['claim']}")
    return spec["claim"], *next(iter(options.values()))


def _table(rows):
    if not isinstance(rows, list) or not 1 <= len(rows) <= 1000 or not isinstance(rows[0], dict):
        raise ValueError("a report table needs rows")
    headers = list(rows[0])
    if not 1 <= len(headers) <= 32 or not all(isinstance(h, str) and h.strip() for h in headers):
        raise ValueError("invalid report table header")
    lines = [[_cell(h) for h in headers], ["---"] * len(headers)]
    for row in rows:
        if not isinstance(row, dict) or row.keys() != rows[0].keys():
            raise ValueError("inconsistent report table")
        items = []
        for h in headers:
            item = row[h]
            match = _SLOT.fullmatch(item) if isinstance(item, str) else None
            if match and match[1] != "table":
                items.append(item)
            elif isinstance(item, str) and not _PREFIX.search(item):
                items.append(_cell(item))
            else:
                raise ValueError("use text labels, @val or @status in tables")
        lines.append(items)
    return "\n".join("| " + " | ".join(row) + " |" for row in lines)


def _metric(field):
    name = field.lower()
    return {"log2fc": "log2foldchange", "p": "pvalue", "p.value": "pvalue", "p-value": "pvalue"}.get(name, name)


def _measurement(match, bindings):
    """Compare a named readout only against an unambiguous local slot, allowing its printed precision."""
    name = _metric(match["field"] or "")
    candidates = {slot: value for slot, (column, value) in bindings.items() if _metric(column) == name}
    if name and name not in _MEASURES and not candidates:
        return None
    result = dict(reason="unbound_measurement")
    if candidates:
        result["candidates"] = sorted(candidates)[:3]
    if len(candidates) == 1 and match["op"] == "=":
        value, = candidates.values()
        literal = match["number"]
        if type(value) in (int, float):
            number = Decimal(literal)
            radius = (Decimal(5).scaleb(number.as_tuple().exponent - 1)
                      if "." in literal or "e" in literal.lower() else Decimal(0))
            observed = Decimal(str(value)) * (100 if match["percent"] else 1)
            if abs(observed - number) > radius:
                result.update(reason="measurement_mismatch", bound_value=value)
        elif value is None:
            result.update(reason="measurement_missing", bound_value=None)
    return result


def _advise(part, candidates, states, number, bindings):
    text = _SLOT.sub(lambda m: " " * len(m[0]), part["text"])
    checks = list(_ADVICE)
    if states:
        checks.append(("status_mismatch", _STANCE))
    notes = []
    for kind, pattern in checks:
        for match in pattern.finditer(text):
            details = dict(reason=kind)
            if kind == "status_mismatch":
                word = match[2].lower()
                if (not match[1] and word in states) or (match[1] and states != {word}):
                    continue
                details["bound_states"] = sorted(states)
            if kind == "unbound_measurement":
                details = _measurement(match, bindings)
                if details is None:
                    continue
            preferred = "@val:" if kind == "unbound_measurement" else "@status:"
            slots = [s for s in candidates if s.startswith(preferred)] or candidates
            details.setdefault("candidates", slots[:3])
            notes.append(dict(paragraph=number, id=part["id"], line=part["line"] + text.count("\n", 0, match.start()),
                              column=match.start() - text.rfind("\n", 0, match.start()), phrase=match[0], **details))
            if len(notes) == 20:
                return notes
    return notes


def _substitute(text, slots, budget):
    def insert(m):
        value = slots[m[0]]
        budget[0] -= len(value.encode())
        if budget[0] < 0:
            raise ValueError("expanded report exceeds limit")
        return value
    return _SLOT.sub(insert, text)


class Template:
    """Parse once. Reverse indexes map slots to rendered blocks and claims to prose."""

    def __init__(self, template, bindings=None):
        bindings = {} if bindings is None else bindings
        if (not isinstance(bindings, dict) or set(bindings) - {"values", "tables", "statuses"}
                or not all(isinstance(x, dict) for x in bindings.values())
                or len(json_bytes([template, bindings])) > _MAX):
            raise ValueError("invalid or oversized report bindings")
        bindings = deepcopy(bindings)
        # Column order changes Markdown even when the key/value map is the same.
        self.pin = execution.digest([template, bindings, [
            (k, list(v[0])) for k, v in sorted(bindings.get("tables", {}).items())
            if isinstance(v, list) and v and isinstance(v[0], dict)]])
        self.parts = _paragraphs(template)
        self.users, self.dependencies = defaultdict(set), defaultdict(set)
        self.values, self.statuses, self.tables = {}, {}, {}
        self.local = []
        for i, part in enumerate(self.parts):
            tokens = {m[0] for m in _SLOT.finditer(part["text"])}
            for token in sorted(tokens):
                if not token.startswith("@table:"):
                    continue
                name = token.split(":")[1]
                if name not in bindings.get("tables", {}):
                    raise ValueError("unbound " + token)
                if token not in self.tables:
                    self.tables[token] = _table(bindings["tables"][name])
                tokens.update(m[0] for m in _SLOT.finditer(self.tables[token]))
            for token in sorted(tokens):
                self.users[token].add(i)
                kind, name = token[1:].split(":")
                if kind == "val":
                    self.values[token] = bindings.get("values", {}).get(name, name)
                if kind == "status":
                    self.statuses[token] = bindings.get("statuses", {}).get(name, name)
            # Table labels are data. Only inline status slots or explicit dependencies
            # associate an author's interpretation with a claim.
            for match in _SLOT.finditer(part["text"]):
                if match[1] == "status":
                    self.dependencies[self.statuses[match[0]]].add(i)
            for name in part.get("depends", []):
                self.dependencies[_name(name)].add(i)
            self.local.append(sorted(tokens))
        if len(self.users) > 4096 or sum(map(len, self.local)) > 20000:
            raise ValueError("use at most 4096 distinct report slots")
        for category, handles in (("values", self.values), ("statuses", self.statuses), ("tables", self.tables)):
            if set(bindings.get(category, {})) - {h.split(":")[1] for h in handles}:
                raise ValueError("unused report binding in " + category)

    def render(self, view, previous=None):
        view.public()
        keys = set(self.statuses.values()) | self.dependencies.keys()
        slots, manifest, measurements, budget = {}, {}, {}, [4 * _MAX]
        for token, selector in self.values.items():
            name, leaf, obs = _select(view, selector)
            keys.add(name)
            slots[token] = _cell(obs["actual"])
            field = obs.get("column", obs["path"][-1])
            if isinstance(field, str):
                measurements[token] = (field, obs["actual"])
            manifest[token] = dict(claim=name, predicate=leaf, receipt=obs["receipt"], value=obs["actual"])
        if keys - view.rows.keys():
            raise ValueError("unknown report claims " + ", ".join(sorted(keys - view.rows.keys())[:5]))
        states = {name: view.rows[name]["current"] for name in sorted(keys)}
        identities = {}
        rules = {"$study": execution.digest([view.config["name"], view.config.get("checks"),
                                              view.doc["sources"]["session"]["reader_sha256"]])}
        for name in states:
            rules[name] = view.rows[name]["root"]
            if (rules[name], states[name]) != view._bound_claims.get(name):
                raise ValueError("a bound decision changed after verification")
            for _, obs in _observations(view, name):
                if obs["receipt"] != execution.digest({k: v for k, v in obs.items() if k != "receipt"}):
                    raise ValueError("a bound observation changed after verification")
                event = view.sources.events[obs["handle"]]
                if event["retracted"] is True:
                    raise ValueError("retracted source in report")
                ref = execution.digest([obs["handle"], obs["path"]])
                policy = [event.get(k) for k in ("kind", "tool", "arguments_sha256", "key", "where",
                                                 "identity", "check_bh", "evidence_type")]
                ctx = getattr(view, "table_context", {}).get(obs["handle"], {})
                policy.extend(ctx.get(k) for k in ("alias", "role", "assembly"))
                rules["$source:" + ref] = execution.digest([policy, obs.get("column")])
                if "identity" in obs:
                    identities[ref] = dict(obs["identity"])
        for token, name in self.statuses.items():
            slots[token] = states[name]
            manifest[token] = dict(claim=name, root=rules[name], value=states[name])
        for token, text in self.tables.items():
            slots[token] = _substitute(text, slots, budget)
            manifest[token] = dict(cells=sorted({m[0] for m in _SLOT.finditer(text)}),
                                   sha256=digest(slots[token].encode()))
        delta = defaultdict(list)
        if previous is None:
            dirty, blocks, advice = set(range(len(self.parts))), [None] * len(self.parts), {}
        else:
            if (rules != previous._rules or any(previous._identities.get(k, v) != v for k, v in identities.items())):
                raise ValueError("report rule, selector or evidence identity changed, rebind explicitly")
            identities = {**previous._identities, **identities}
            dirty, blocks, advice = set(), list(previous._blocks), dict(previous._advice)
            for token, value in slots.items():
                if previous._slots[token] != value:
                    dirty.update(self.users[token])
            for name, after in states.items():
                before = previous._states[name]
                if before != after:
                    for i in self.dependencies.get(name, ()):
                        delta[i].append(dict(claim=name, before=before, after=after,
                                             event=belnap.transition(belnap.Truth.of(before), belnap.Truth.of(after))))
        suggested = list(manifest)[:6] or [
            "@status:" + name for name in list(view.rows)[:6] if re.fullmatch(_NAME, name)]
        for i in sorted(dirty | delta.keys()):
            part = self.parts[i]
            if i in dirty:
                blocks[i] = _substitute(part["text"], slots, budget) + part["after"]
            local = self.local[i]
            candidates = local or suggested
            stances = {slots[t] for t in local if t in self.statuses} | {states[n] for n in part.get("depends", [])}
            advice[i] = _advise(part, candidates, stances, i + 1,
                                {t: measurements[t] for t in local if t in measurements})
        body = "".join(blocks)
        if len(body.encode()) > 4 * _MAX:
            raise ValueError("report too large")
        diff = [dict(paragraph=i + 1, id=self.parts[i]["id"], changes=delta[i]) for i in sorted(delta)]
        # A second refresh cannot implicitly clear a previously invalidated sentence.
        pending = (previous._pending if previous else frozenset()) | frozenset(delta)
        record = dict(format=FORMAT, template_sha256=self.pin, lock_sha256=view.pin,
                      previous_lock=previous._pin if previous else None, markdown_sha256=digest(body.encode()),
                      assurance="bound_slots_only" if self.values or self.statuses else "no_bound_slots",
                      narrative_verified=False, bindings=manifest, claims=states.copy(),
                      paragraphs=len(blocks), rendered=[i+1 for i in sorted(dirty)],
                      narrative_invalidation_diff=diff, pending_review=[i+1 for i in sorted(pending)],
                      advisory=[n for i in sorted(advice) for n in advice[i]][:256])
        if len(json_bytes(record)) > 4 * _MAX:
            raise ValueError("report manifest exceeds replay bounds")
        return Report(body, record, self, view.pin, rules, identities, states, slots, tuple(blocks), advice, pending)


@dataclass(frozen=True, repr=False)
class Report:
    markdown: str
    manifest: dict
    _template: Template
    _pin: str
    _rules: dict
    _identities: dict
    _states: dict
    _slots: dict
    _blocks: tuple
    _advice: dict
    _pending: frozenset

    def advance(self, review):
        """Update from another verified in-memory review without reading files or calling a model."""
        return self._template.render(review, self)

    @property
    def narrative_invalidation_diff(self):
        return self.manifest["narrative_invalidation_diff"]

    def files(self):
        return {"report.md": self.markdown.encode(), "report.json": json_bytes(self.manifest)}


def command(argv):
    import argparse
    from . import evidence_session, session_review, unified
    p = argparse.ArgumentParser(prog="bm report compile", allow_abbrev=False)
    for name in ("locked", "template", "bindings", "previous-lock", "out", "verify"):
        p.add_argument("--" + name, type=Path, required=name in ("locked", "template"))
    p.add_argument("--expect-lock", required=True)
    p.add_argument("--previous-pin")
    p.add_argument("--ast", action="store_true")
    opts = p.parse_args(argv)
    if bool(opts.previous_lock) != bool(opts.previous_pin) or opts.out and opts.verify:
        p.error("pair --previous-lock with --previous-pin and choose one output mode")
    raw = unified._read(opts.template)
    template = Template(claims._decode(raw) if opts.ast else raw.decode(),
                        claims._decode(unified._read(opts.bindings)) if opts.bindings else None)
    previous = None
    if opts.previous_lock:
        previous = template.render(session_review.load(opts.previous_lock, opts.previous_pin))
    report = template.render(session_review.load(opts.locked, opts.expect_lock), previous)
    if opts.verify:
        if set(x.name for x in opts.verify.iterdir()) != set(report.files()) or any(
                unified._read(opts.verify / key) != raw for key, raw in report.files().items()):
            raise ValueError("report does not match independent compilation")
    if opts.out:
        opts.out.mkdir(mode=0o700)
        for name, raw in report.files().items():
            evidence_session._write(opts.out / name, raw)
    print(json.dumps({k: v for k, v in report.manifest.items() if k not in ("bindings", "claims")},
                     ensure_ascii=False, sort_keys=True))
    return 0
