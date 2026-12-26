"""Offline, replayable table selection for report review. Only a supplied decision can resolve ambiguity."""

from collections import Counter
from pathlib import Path

from . import (
    evidence_session,
    policy,
    predicate_core,
    review_bundle,
    review_suggest,
    review_tables,
)
from .snapshots import digest
from .storage import json_bytes, safe_path

PREVIEW = "table-preview/1"
MAPPING = "table-mapping/1"


def template(view, pin):
    """Return an editable decision. Never read this file implicitly, even from the preview directory."""
    return {
        "format": MAPPING,
        "preview_sha256": pin,
        "sources": {slot: source["selection"] for slot, source in view["sources"].items()},
    }


def _inspect(plan, raw, files):
    names = review_suggest.targets(raw)
    sources = {}
    counts = Counter()
    size = 0
    for slot, pair in plan["sources"].items():
        content = baseline = None
        for side, desc in pair.items():
            data = files[review_bundle._pin(desc["sha256"])]
            if review_bundle._descriptor(desc["name"], data, mapped=True) != desc:
                raise ValueError("source differs from its preview pin")
            decoded, amount = review_tables.content_size(desc["format"], data)
            size += amount
            if size > evidence_session.MAX_TOTAL:
                raise ValueError("preview exceeds 256 MiB of decoded evidence")
            if side == "current":
                content = decoded
            else:
                baseline = review_tables.read(desc["format"], decoded)
        suggestion = review_suggest.suggest(
            review_tables.read(pair["current"]["format"], content), names, baseline=baseline
        )
        sources[slot] = dict(pair, **suggestion)
        counts[suggestion["status"]] += 1
    view = {
        "format": PREVIEW,
        "version": plan["version"],
        "report": plan["report"],
        "sources": sources,
        "summary": dict(counts),
        "requested_keys": len(set().union(*(names.get(role, ()) for role in ("id", "gene", "gene_id")))),
    }
    encoded = json_bytes(view)
    if len(encoded) > evidence_session.MAX_OBJECT // 2:
        raise ValueError("preview too large. Split the inputs")
    lock = json_bytes({"plan": plan, "result_sha256": digest(encoded)})
    return view, lock, digest(lock)


def _render(root, plan, raw, files):
    from . import import_page

    view, lock, pin = _inspect(plan, raw, files)
    mapping = template(view, pin)
    outputs = {
        "preview.lock": lock,
        "preview.json": json_bytes(view),
        "preview.html": import_page.render(view, mapping),
        "mapping.json": json_bytes(mapping),
    }
    if any(len(data) > evidence_session.MAX_OBJECT for data in outputs.values()):
        raise ValueError("preview too large. Split the inputs")
    return outputs, view, pin


def _start(report, evidence, baseline):
    if not evidence:
        raise ValueError("provide at least one data table for mapping")
    return review_bundle.inputs(report, evidence, baseline, None, mapped=True)


def preview(report, evidence, *, out, baseline=()):
    """Suggest tables and physical columns without approving any mapping or research rule."""
    with policy.mount("offline"):
        args = _start(report, evidence, baseline)
        return review_bundle.write(out, *args, render=_render, receipt="preview.lock")


def _replay(folder, expect):
    from . import import_page

    root = Path(folder).absolute()
    if root.is_symlink() or root.resolve() != root or not root.is_dir():
        raise ValueError("expected a local, unlinked preview directory")

    def read(name):
        return evidence_session._bytes(safe_path(root, name))

    locked = read("preview.lock")
    if digest(locked) != review_bundle._pin(expect):
        raise ValueError("preview pin mismatch")
    try:
        plan = predicate_core._decode(locked)["plan"]
        slots = plan["sources"]
        if (
            plan["format"] != review_bundle.MAPPED
            or not 1 <= len(slots) <= review_bundle.MAX_SOURCES
            or set(slots) != {f"s{i}" for i in range(1, len(slots) + 1)}
            or plan["generation"] != 1
            or plan["decisions"]
            or plan["followups"]
            or plan["carried"]
        ):
            raise ValueError("invalid preview plan")
        raw = read("report.md")
        if review_bundle._descriptor(plan["report"]["name"], raw, report=True) != plan["report"]:
            raise ValueError("different report in preview")
        files = {}
        for pair in slots.values():
            if set(pair) not in ({"current"}, {"current", "baseline"}):
                raise ValueError("invalid preview sources")
            for desc in pair.values():
                key = review_bundle._pin(desc["sha256"])
                if key not in files:
                    files[key] = read(review_bundle._object(desc))
                    if sum(map(len, files.values())) > evidence_session.MAX_TOTAL:
                        raise ValueError("evidence exceeds preview budget")
        outputs, view, pin = _render(root, plan, raw, files)
        # mapping.json is a scratch copy of the suggested choices. Authentic suggestions
        # live in the replayed preview. Reading edits always requires explicit --mapping.
        if pin != expect:
            raise ValueError("preview products differ from replay")
        for name, expected in outputs.items():
            if name == "mapping.json":
                continue
            actual = read(name)
            if actual != expected and not (
                name == "preview.html" and import_page._earlier_editor_matches(actual, expected)
            ):
                raise ValueError("preview products differ from replay")
        return plan, raw, files, view
    except (KeyError, TypeError, IndexError, AttributeError, OverflowError, RecursionError) as exc:
        raise ValueError("invalid preview receipt or inputs") from exc


def verify_preview(folder, *, expect):
    """Verify the report, original sources, suggestions and offline page under an independent pin."""
    with policy.mount("offline"):
        return _replay(folder, expect)[-1]


def _commit(plan, raw, files, view, pin, mapping, link_symbols, out):
    if type(link_symbols) is not bool:
        raise ValueError("expected a boolean gene marker setting")
    if mapping is None:
        mapping = template(view, pin)
    if (
        not isinstance(mapping, dict)
        or set(mapping) - {"additional"} != {"format", "preview_sha256", "sources"}
        or mapping["format"] != MAPPING
        or mapping["preview_sha256"] != pin
        or not isinstance(mapping["sources"], dict)
        or set(mapping["sources"]) != set(view["sources"])
    ):
        raise ValueError("expected one mapping per source for this exact preview")
    additional = mapping.get("additional", [])
    if not isinstance(additional, list) or len(additional) + len(view["sources"]) > review_bundle.MAX_SOURCES:
        raise ValueError("choose up to 16 tables or comparison blocks in total")
    choices = [(slot, slot, choice) for slot, choice in mapping["sources"].items()]
    shared = {}
    for extra in additional:
        if (
            not isinstance(extra, dict)
            or set(extra) != {"source", "mapping"}
            or not isinstance(extra["source"], str)
            or extra["source"] not in view["sources"]
        ):
            raise ValueError("additional selections must name an original source")
        slot = f"s{len(choices) + 1}"
        parent = extra["source"]
        choices.append((slot, parent, extra["mapping"]))
        shared[slot] = parent
    imports = {}
    baseline_tables = {}
    seen = set()
    for slot, original, choice in choices:
        source = view["sources"][original]
        if not isinstance(choice, dict) or (
            choice.get("confirmed") is not True
            and (
                slot != original
                or source["status"] != "ready"
                or json_bytes(choice) != json_bytes(source["selection"])
            )
        ):
            why = ", ".join(source["reasons"]) or "edited_mapping"
            raise ValueError(f"{slot} requires confirmation ({why}). Use --preview and supply --mapping")
        table = next((t for t in source["tables"] if t["table"] == choice.get("table")), None)
        if not table or table["issue"]:
            raise ValueError("choose a readable table from this preview")
        earlier = table.get("earlier", {})
        if "baseline_table" in choice:
            choice = choice.copy()
            prior = choice.pop("baseline_table")
            earlier = next((t for t in table.get("baseline_choices", []) if t["table"] == prior), None)
            if not choice["confirmed"] or not earlier:
                raise ValueError("choose an earlier table with the same article, caption, notes and headings")
            baseline_tables[slot] = prior
        if (
            (table["direction_warning"] or earlier.get("direction_warning"))
            and isinstance(choice.get("fields"), dict)
            and "log2FoldChange" in choice["fields"]
            and "direction" not in choice
        ):
            raise ValueError("confirm the sign convention for direction or choose numeric_only")
        selection = (original, json_bytes(dict(choice, confirmed=True)))
        if selection in seen:
            raise ValueError("each additional mapping must be distinct")
        seen.add(selection)
        imports[slot] = {"mapping": choice, "schema_sha256": table["schema_sha256"]}
    if baseline_tables:
        plan["baseline_tables"] = baseline_tables
    if shared:
        plan["shared_inputs"] = shared
        for slot, parent in shared.items():
            plan["sources"][slot] = plan["sources"][parent].copy()
    plan.update(imports=imports, preview_sha256=pin)
    if link_symbols:
        plan["markers"] = None
    return review_bundle.write(out, plan, raw, files)


def import_review(folder, *, expect, out, mapping=None, link_symbols=False):
    """Use the exact bytes replayed from a preview, with optional explicit mapping decisions."""
    with policy.mount("offline"):
        plan, raw, files, view = _replay(folder, expect)
        return _commit(plan, raw, files, view, expect, mapping, link_symbols, out)


def automatic(report, evidence, *, out, baseline=(), link_symbols=False):
    """Fast path for unambiguous sources. Same suggestions and pins as a separate preview."""
    with policy.mount("offline"):
        plan, raw, files = _start(report, evidence, baseline)
        view, _, pin = _inspect(plan, raw, files)
        return _commit(plan, raw, files, view, pin, None, link_symbols, out)
