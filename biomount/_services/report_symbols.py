"""Opt-in exact leading gene markers. Preserve original addresses and independently replay the marked copy."""

import re

from . import report_extract as extract
from .snapshots import digest

_PREFIX = "gene:"
_NAME = re.compile(r"([A-Za-z0-9_][A-Za-z0-9_-]*(?:\.[A-Za-z0-9_-]+)*)(?=[ \t])")
_RESERVED = set(extract._MEASURES) | {
    "gene",
    "symbol",
    "id",
    "alleleid",
    "variationid",
    "gene_id",
    "clinicalsignificance",
    "clinvar",
    "stars",
    "not",
    "or",
    "and",
    "the",
    "in",
    "a",
    "no",
    "never",
    "if",
    "is",
    "was",
    "expression",
    "for",
    "of",
    "human",
    "mouse",
    "rat",
    "higher",
    "lower",
    "significant",
    "increased",
    "decreased",
    "upregulated",
    "downregulated",
}


def candidates(raw, assembly, custom=()):
    """Read no measurements. Consider only the first visible ASCII token of a prose span."""
    for span in extract.spans(raw, scoped=True, custom=custom):
        text = span["text"]
        match = _NAME.match(text)
        if "table" in span or not match or len(text) > 4096 - len(_PREFIX):
            continue
        name = match[1]
        if (
            len(name) > 256
            or name.lower() in _RESERVED
            or any(name.lower() == field for field, _, _ in custom)
            or extract._UNSAFE.search(name)
            or not re.search("[a-zA-Z]", name)
        ):
            continue
        explicit = extract._ID.fullmatch(name)
        if (explicit and not explicit[5]) or extract._SITE.fullmatch(name):
            continue
        shadow = (_PREFIX + text).encode()
        items = extract.extract(shadow, set(), assembly, scoped=True, custom=custom)
        if not any(x["test"] for x in items) or any(x["issue"] or x["selectors"] != [("gene", name)] for x in items):
            continue
        yield {
            "line": span["line"],
            "column": span["column"],
            "span_sha256": span["sha256"],
            "linked_span_sha256": digest(shadow),
            "name": name,
            "scope": items[0]["scope"],
        }


def requests(possible):
    return [{"selectors": [("gene", m["name"])], "scope": m["scope"], "id": None} for m in possible]


def resolve(possible, sources):
    from . import report_sources

    selected = []
    for record in possible:
        key = ("gene", record["name"])
        hits = []
        for editions in sources.values():
            edition = editions["current"]
            hits.extend((edition, row) for row in edition.matches(key, record["scope"]))
        if len(hits) == 1:
            edition, row = hits[0]
            identity, issue = report_sources._identity(row[1], scoped=True)
            if not issue and not edition.inapplicable(identity, record["scope"]):
                selected.append(record)
    return selected


def locations(markers):
    return {(m["line"], m["column"]): m for m in markers or []}


def mark(span, marker):
    if not marker:
        return span
    text = _PREFIX + span["text"]
    if (
        "table" in span
        or marker["span_sha256"] != span["sha256"]
        or digest(text.encode()) != marker["linked_span_sha256"]
        or not text.startswith(_PREFIX + marker["name"])
    ):
        raise ValueError("gene marker does not address this statement")
    return dict(span, text=text)


def restore(frame, text):
    """Every exported offset refers to the unedited report, including gaps and proposal edits."""
    for part in [*frame["parts"], *frame["gaps"]]:
        a, b = (max(0, part[k] - len(_PREFIX)) for k in ("start", "end"))
        part.update(start=a, end=b, text=text[a:b])


def materialize(raw, markers):
    lines = raw.decode("utf-8-sig").splitlines(keepends=True)
    for m in reversed(markers):
        n, start = m["line"] - 1, m["column"] - 1
        lines[n] = lines[n][:start] + _PREFIX + lines[n][start:]
    return (b"\xef\xbb\xbf" if raw.startswith(b"\xef\xbb\xbf") else b"") + "".join(lines).encode()


def annotate(raw, markers, statements, index):
    linked = materialize(raw, markers)
    pin = digest(linked)
    for claim in statements:
        first = index[claim["check_ids"][0]]
        if "linked_span_sha256" in first:
            claim.update(linked_span_sha256=first["linked_span_sha256"], linked_report_sha256=pin)
    return linked, pin


def validate(markers, possible):
    if not isinstance(markers, list) or not all(
        isinstance(m, dict) and type(m.get("line")) is int and type(m.get("column")) is int for m in markers
    ):
        raise ValueError("invalid gene marker map")
    by_address = locations(markers)
    if [m for m in possible if (m["line"], m["column"]) in by_address] != markers:
        raise ValueError("gene markers do not match the original text")
