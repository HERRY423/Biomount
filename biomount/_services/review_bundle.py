"""Private, immutable editions for existing reports. Never follow a filename from a receipt."""

import copy
import os
import re
import tempfile
from pathlib import Path

from . import (
    __version__,
    evidence_session,
    predicate_core,
    report_coverage,
    report_proposals,
    report_revision,
    report_rules,
    report_sources,
    report_symbols,
    review_queue,
)
from .snapshots import digest
from .storage import _private_output, json_bytes, safe_path

LEGACY = "report-review/1"
SEMANTIC = "report-review/2"
FORMAT = "report-review/3"
MAPPED = "report-review/4"
CURRENT = (FORMAT, MAPPED)
MAX_SOURCES = 16
_PIN = re.compile(r"[0-9a-f]{64}").fullmatch


def _pin(value):
    if not isinstance(value, str) or not _PIN(value):
        raise ValueError("expected a SHA-256 review pin")
    return value


def _descriptor(name, data, *, report=False, mapped=False):
    if not isinstance(name, str) or len(name) > 255 or not name.isprintable() or "/" in name or "\\" in name:
        raise ValueError("invalid input basename")
    suffix = Path(name.lower().removesuffix(".gz") if not report else name.lower()).suffix
    if mapped and not report:
        if suffix not in (".csv", ".tsv", ".xml", ".xlsx") or name.lower().endswith(".xlsx.gz"):
            raise ValueError("expected .tsv, .csv or JATS .xml (optionally gzipped), or an .xlsx workbook")
    elif suffix not in ((".md", ".qmd", ".txt") if report else (".tsv", ".csv", ".vcf")):
        raise ValueError("expected a .md/.qmd/.txt report and .tsv/.csv/site-only .vcf data (optionally gzipped)")
    return {"name": name, "format": suffix[1:], "sha256": digest(data), "compressed": data.startswith(b"\x1f\x8b")}


def _object(desc):
    # Extensions let the existing local Radar reader recognize site files. Never use supplied basenames.
    key = _pin(desc["sha256"])
    if desc["format"] == "vcf":
        key += ".vcf.gz" if desc["compressed"] else ".vcf"
    return "inputs/" + key


def _add(files, paths, *, mapped=False):
    editions = []
    for path in paths:
        data = evidence_session._bytes(path)
        desc = _descriptor(Path(path).name, data, mapped=mapped)
        files[desc["sha256"]] = data
        if sum(map(len, files.values())) > evidence_session.MAX_TOTAL:
            raise ValueError("review exceeds 256 MiB of input data")
        editions.append(desc)
    return editions


def inputs(report, current, baseline, assembly, *, mapped=False):
    if (baseline and len(baseline) != len(current)) or len(current) > MAX_SOURCES:
        raise ValueError("provide one --baseline per current file in the same order (at most 16 pairs)")
    files = {}
    raw = predicate_core._read(Path(report))
    descriptor = _descriptor(Path(report).name, raw, report=True)
    sources = {f"s{i}": {"current": desc} for i, desc in enumerate(_add(files, current, mapped=mapped), 1)}
    for pair, desc in zip(sources.values(), _add(files, baseline, mapped=mapped)):
        pair["baseline"] = desc
    return (
        {
            "format": MAPPED if mapped else FORMAT,
            "version": __version__,
            "report": descriptor,
            "assembly": assembly,
            "generation": 1,
            "parent_sha256": None,
            "sources": sources,
            "carried": [],
            "decisions": {},
            "followups": {},
        },
        raw,
        files,
    )


def _sources(plan, raw, files, *, reviewing=False):
    slots = plan["sources"]
    if (
        plan["format"] not in (*CURRENT, SEMANTIC, LEGACY)
        or plan["assembly"] not in (None, *report_sources.ASSEMBLIES)
        or type(plan["generation"]) is not int
        or plan["generation"] < 1
        or (plan["generation"] == 1) != (plan["parent_sha256"] is None)
        or not isinstance(slots, dict)
        or len(slots) > MAX_SOURCES
        or set(slots) != {f"s{i}" for i in range(1, len(slots) + 1)}
        or not isinstance(plan["carried"], list)
        or set(plan["carried"]) - slots.keys()
        or _descriptor(plan["report"]["name"], raw, report=True) != plan["report"]
    ):
        raise ValueError("invalid review inputs")
    if plan["parent_sha256"] is not None:
        _pin(plan["parent_sha256"])
    for d in plan["decisions"].values():
        _pin(d["decision_pin"])
        if d["choice"] == "accept":
            report_rules.validate(d["rule"], slots)
            if not reviewing and not isinstance(d["identity"], dict):
                raise ValueError("missing identity for an accepted rule")
    legacy = plan["format"] == LEGACY
    scoped = plan["format"] in CURRENT
    imports = plan.get("imports", {})
    custom = ()
    mapped = plan["format"] == MAPPED
    earlier = plan.get("baseline_tables", {})
    if "baseline_tables" in plan and (
        not mapped
        or not isinstance(earlier, dict)
        or not earlier
        or any(k not in slots or "baseline" not in slots[k] or not isinstance(v, str) for k, v in earlier.items())
    ):
        raise ValueError("invalid earlier table selections")
    shared = plan.get("shared_inputs", {})
    if "shared_inputs" in plan:
        if not mapped or not isinstance(shared, dict) or not shared:
            raise ValueError("invalid shared table inputs")
        first = len(slots) - len(shared) + 1
        if set(shared) != {f"s{i}" for i in range(first, len(slots) + 1)} or any(
            not isinstance(parent, str)
            or parent not in slots
            or parent in shared
            or slots[k] != slots[parent]
            or (k in plan["carried"]) != (parent in plan["carried"])
            for k, parent in shared.items()
        ):
            raise ValueError("tables of the same input must refresh together")
    if mapped:
        from . import review_mapping

        if not slots or not isinstance(imports, dict) or set(imports) != set(slots):
            raise ValueError("expected one pinned mapping per source")
        _pin(plan["preview_sha256"])
        custom = review_mapping.custom(imports)
    elif "imports" in plan or "preview_sha256" in plan:
        raise ValueError("mapped inputs require a mapped review")
    linking = "markers" in plan
    if linking and not scoped:
        raise ValueError("gene markers require a current-format report")
    possible = list(report_symbols.candidates(raw, plan["assembly"], custom)) if linking else []
    if plan.get("markers") is not None:
        report_symbols.validate(plan["markers"], possible)
    wanted = report_rules.wanted_keys(
        raw,
        plan["assembly"],
        plan["decisions"],
        legacy=legacy,
        scoped=scoped,
        possible=possible,
        custom=custom,
        markers=plan.get("markers"),
    )
    result, size = {}, 0
    for slot in sorted(slots, key=lambda k: int(k[1:])):
        pair = slots[slot]
        if set(pair) not in ({"current"}, {"baseline", "current"}):
            raise ValueError("invalid source pairing")
        result[slot] = {}
        for side in ("baseline", "current"):
            if side not in pair:
                continue
            desc = pair[side]
            data = files[_pin(desc["sha256"])]
            if _descriptor(desc["name"], data, mapped=mapped) != desc:
                raise ValueError("source differs from its review pin")
            edition = report_sources.Edition(
                desc,
                data,
                plan["assembly"],
                wanted,
                legacy=legacy,
                scoped=scoped,
                mapping=imports.get(slot),
                custom=custom,
                baseline_table=earlier.get(slot) if side == "baseline" else None,
            )
            if slot not in shared:
                size += edition.decoded_size
            if size > evidence_session.MAX_TOTAL:
                raise ValueError("review exceeds 256 MiB of decoded evidence")
            result[slot][side] = edition
    if linking and plan["markers"] is None:
        plan["markers"] = report_symbols.resolve(possible, result)
    return result


def _template(pin, rows):
    return {
        "review_sha256": pin,
        "decisions": [{"id": r["id"], "choice": "defer", "reason": "", "rule": r["rule"]} for r in rows],
    }


def _apply(plan, pin, rows, raw, files, changes):
    """Validate edits against the reviewed edition, before looking at replacement data."""
    if (
        not isinstance(changes, dict)
        or set(changes) != {"review_sha256", "decisions"}
        or changes["review_sha256"] != pin
        or not isinstance(changes["decisions"], list)
    ):
        raise ValueError("decisions must name this exact review pin")
    pending, seen = set(), set()
    by_id = {row["id"]: row for row in rows}
    for d in changes["decisions"]:
        if (
            isinstance(d, dict)
            and set(d) == {"id", "choice", "reason"}
            and isinstance(d["id"], str)
            and d["id"] in by_id
        ):
            d = dict(d, rule=by_id[d["id"]]["rule"])
        if (
            not isinstance(d, dict)
            or set(d) != {"id", "choice", "rule", "reason"}
            or not isinstance(d["id"], str)
            or d["id"] not in by_id
            or d["id"] in seen
            or d["choice"] not in ("defer", "accept", "reject", "acknowledge")
            or not isinstance(d["reason"], str)
            or len(d["reason"]) > 500
            or not d["reason"].isprintable()
        ):
            raise ValueError("invalid, duplicate or unknown review decision")
        name, choice = d["id"], d["choice"]
        seen.add(name)
        row = by_id[name]
        edited = json_bytes(row["rule"]) != json_bytes(d["rule"])
        if choice in ("defer", "acknowledge"):
            if edited:
                raise ValueError("a follow-up cannot edit the rule")
            if choice == "acknowledge" or d["reason"]:
                review_queue.record(plan, row, choice, pin, d["reason"])
            continue
        plan["followups"].pop(name, None)
        if (edited or choice == "reject") and not d["reason"].strip():
            raise ValueError("give a reason for an edited or rejected check")
        if choice == "reject" and edited:
            raise ValueError("reject the original rule without editing it")
        if choice == "accept":
            report_rules.validate(d["rule"], plan["sources"])
            pending.add(name)
        plan["decisions"][name] = {
            "choice": choice,
            "rule": d["rule"],
            "identity": None if edited else row["identity"],
            "span_sha256": row["span"]["sha256"],
            "decision_pin": pin,
            "reason": d["reason"],
        }
    if pending:
        # A manual replacement may introduce an identifier absent from the prose.
        sources = _sources(plan, raw, files, reviewing=True)
        checks = report_rules.analyze(
            raw,
            plan["assembly"],
            sources,
            plan["decisions"],
            legacy=plan["format"] == LEGACY,
            scoped=plan["format"] in CURRENT,
            markers=plan.get("markers"),
        )
        for check in checks:
            if check["id"] in pending:
                if not check["confirmable"]:
                    raise ValueError("cannot confirm a missing, ambiguous or mismatched evidence link")
                plan["decisions"][check["id"]]["identity"] = check["identity"]


def _advance(plan, files, current, replacements):
    mapped = plan["format"] == MAPPED
    slots = plan["sources"]
    if replacements and (current or not isinstance(replacements, dict) or replacements.keys() - slots.keys()):
        raise ValueError("use --replace with known sources and no positional files")
    if current and not slots:
        if len(current) > MAX_SOURCES:
            raise ValueError("too many evidence sources")
        plan["sources"] = {f"s{i}": {"current": desc} for i, desc in enumerate(_add(files, current, mapped=mapped), 1)}
        return files
    shared = plan.get("shared_inputs", {})
    if replacements and shared.keys() & replacements.keys():
        raise ValueError("replace a shared input using its original source slot")
    if current and len(current) != len(slots) - len(shared):
        raise ValueError("provide one new file for every source, in the original order")
    # The next baseline is the old current table, never a repeated historical correction.
    plan.pop("baseline_tables", None)
    updates = dict(replacements) if replacements else {f"s{i}": path for i, path in enumerate(current, 1)}
    keep = {pair["current"]["sha256"] for pair in slots.values()}
    files = {key: files[key] for key in keep}
    plan["carried"] = sorted(key for key in slots if shared.get(key, key) not in updates)
    for key, pair in slots.items():
        if key in shared:
            continue
        if key in updates:
            pair["baseline"] = pair["current"]
            (pair["current"],) = _add(files, [updates[key]], mapped=mapped)
        else:
            # Retain the last measurement, without duplicating it as a newly sampled comparator.
            pair.pop("baseline", None)
    for key, parent in shared.items():
        slots[key] = slots[parent].copy()
    return files


def _alignment(prior, result, old_raw, files, pin, descriptor, raw, *, target_format=FORMAT):
    # Match before refreshing any source. A new file must not influence approval inheritance.
    probe = dict(prior, format=target_format, report=descriptor, decisions={})
    if "markers" in prior:
        probe["markers"] = None
    sources = _sources(probe, raw, files)
    scoped = target_format in CURRENT
    after = report_rules.analyze(raw, probe["assembly"], sources, {}, scoped=scoped, markers=probe.get("markers"))
    alignment = report_revision.align(pin, old_raw, result["checks"], raw, after, scoped=scoped)
    if scoped:
        report_revision.link_statements(result, alignment)
    return alignment, probe.get("markers")


def update(
    root, current, *, expect=None, decisions=None, confirm_all=False, replacements=None, revise=None, apply=None
):
    if apply is not None and (
        expect is None or current or replacements or decisions is not None or confirm_all or revise is not None
    ):
        raise ValueError(
            "--apply requires --expect PIN and a separate update without edits, decisions or new evidence"
        )
    if revise is not None and expect is None:
        raise ValueError("--revise requires --expect PIN for the prior review")
    if confirm_all and (decisions is not None or expect is None):
        raise ValueError("--confirm-all requires --expect PIN and cannot be combined with --decisions")
    upgrade_only = not (
        current or replacements or decisions is not None or confirm_all or revise is not None or apply is not None
    )
    if upgrade_only and expect is None:
        raise ValueError(
            "provide a new edition or review decisions to update, or --expect PIN to migrate an old review"
        )
    prior, result, raw, files, pin = verify(root, expect)
    if upgrade_only and prior["format"] in CURRENT:
        raise ValueError("provide a new edition or review decisions to update")
    plan = copy.deepcopy(prior)
    rows = result["checks"]
    review_queue.carry(plan, rows, pin)
    if confirm_all:
        decisions = _template(
            pin, [r for r in rows if r["status"] == "proposed" and not r["followup"] and not r.get("requires_review")]
        )
        for d in decisions["decisions"]:
            d.update(choice="accept", reason="Confirmed with --confirm-all")
        if not decisions["decisions"]:
            raise ValueError("no eligible proposals to confirm")
    if decisions is not None:
        _apply(plan, pin, rows, raw, files, decisions)
    if apply is not None or revise is not None or prior["format"] not in CURRENT:
        target = predicate_core._read(Path(revise)) if revise is not None else raw
        if apply is not None:
            if prior["format"] not in CURRENT:
                raise ValueError("upgrade this review before applying proposals")
            target, records = report_proposals.apply(raw, result, apply)
        descriptor = _descriptor(
            Path(revise).name if revise is not None else prior["report"]["name"], target, report=True
        )
        target_format = MAPPED if prior["format"] == MAPPED else FORMAT
        revision, markers = _alignment(prior, result, raw, files, pin, descriptor, target, target_format=target_format)
        if markers is not None:
            plan["markers"] = markers
        if apply is not None:
            revision["applied"] = records
        report_revision.transfer(plan, revision)
        plan.update(format=target_format, report=descriptor)
        raw = target
    if current or replacements:
        files = _advance(plan, files, current, replacements)
    plan.update(parent_sha256=pin, generation=prior["generation"] + 1, version=__version__)
    return plan, raw, files


def _render(root, plan, raw, files, *, verify=False, session_pin=None):
    from . import review_page

    sources = _sources(plan, raw, files)
    frames = []
    rows = report_rules.analyze(
        raw,
        plan["assembly"],
        sources,
        plan["decisions"],
        legacy=plan["format"] == LEGACY,
        frames=frames,
        scoped=plan["format"] in CURRENT,
        markers=plan.get("markers"),
    )
    for row in rows:
        if row["current"] and row["rule"]["source"] in plan["carried"]:
            row["event"] = "not_refreshed"
    session_pin = report_rules.session(root, rows, verify=verify, pin=session_pin)
    paths = {
        k: safe_path(root, _object(s["current"]))
        for k, s in plan["sources"].items()
        if s["current"]["format"] == "vcf"
    }
    advisory, coverage = report_coverage.summarize(plan, raw, rows, sources, safe_path(root, "report.md"), paths)
    report_revision.attach(plan, rows)
    paragraphs = review_queue.attach(rows, plan["followups"])
    result = {k: v for k, v in plan.items() if k not in ("decisions", "followups")}
    summary = report_rules.counts(rows)
    summary.update(
        paragraphs=len(paragraphs),
        review_paragraphs=sum(bool(p["attention"]) for p in paragraphs),
        reopened=sum(r["reopened"] for r in rows),
    )
    result.update(
        session_sha256=session_pin,
        summary=summary,
        paragraphs=paragraphs,
        checks=rows,
        advisories=advisory,
        coverage=coverage,
    )
    if plan["format"] != LEGACY:
        from . import report_semantics

        result["statements"], summary["semantic"] = report_semantics.annotate(rows, frames)
        if plan["format"] in CURRENT:
            from . import report_delivery

            index = {r["id"]: r for r in rows}
            statements = result["statements"]
            if "markers" in plan:
                linked, result["linked_report_sha256"] = report_symbols.annotate(
                    raw, plan["markers"], statements, index
                )
                summary["symbol_links"] = {
                    "marked": len(plan["markers"]),
                    "pending": sum("linked_span_sha256" in r and r.get("requires_review", False) for r in rows),
                }
            summary["verification"] = report_delivery.annotate(
                plan["report"]["sha256"], statements, index, summary["semantic"]
            )
            if plan["format"] == MAPPED:
                summary["actions"] = report_delivery.route(statements, index, sources, plan["carried"])
            summary["proposals"] = report_proposals.annotate(raw, plan, sources, statements, index)
            if "revision" in plan:
                summary["recheck"] = report_revision.recheck(plan, statements, index)
        report_semantics.queue(result["statements"], rows, paragraphs)
        summary["semantic"]["review_paragraphs"] = sum(bool(p["statement_attention"]) for p in paragraphs)
        if "revision" in plan:
            summary["revision"] = {
                "pending": sum(row["requires_review"] for row in rows),
                "removed_monitored": sum(item["status"] == "accepted" for item in plan["revision"]["removed"]),
            }
    encoded = json_bytes(result)
    lock = json_bytes({"plan": plan, "session_sha256": session_pin, "result_sha256": digest(encoded)})
    pin = digest(lock)
    template = _template(pin, rows)
    outputs = {
        "review.json": encoded,
        "review.lock": lock,
        "decisions.json": json_bytes(template),
        "review.html": review_page.render(result, pin, template),
    }
    if "markers" in plan:
        outputs["linked.md"] = linked
    if session_pin is not None:
        outputs["bindings.json"] = json_bytes(report_rules.bindings(rows))
    if any(len(value) > evidence_session.MAX_OBJECT for value in outputs.values()):
        raise ValueError("review product exceeds 64 MiB. Split the report")
    return outputs, result, pin


def write(destination, plan, raw, files, *, render=_render, receipt="review.lock"):
    dest = Path(destination).absolute()
    _private_output(dest / receipt)
    if dest.exists() or dest.is_symlink() or dest.resolve() != dest:
        raise ValueError("choose a fresh, unlinked review directory")
    dest.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bm-review-", dir=dest.parent) as tmp:
        root = Path(tmp).resolve()
        evidence_session._write(root / ".gitignore", b"*\n")
        evidence_session._write(root / "report.md", raw)
        (root / "inputs").mkdir(mode=0o700)
        for pair in plan["sources"].values():
            for desc in pair.values():
                path = safe_path(root, _object(desc))
                if not path.exists():
                    evidence_session._write(path, files[desc["sha256"]])
        outputs, result, pin = render(root, plan, raw, files)
        for name, data in outputs.items():
            evidence_session._write(root / name, data)
        # Reserve a new destination exclusively. The completion receipt always arrives last.
        dest.mkdir(mode=0o700)
        for path in sorted(root.iterdir(), key=lambda p: (p.name == receipt, p.name)):
            os.rename(path, dest / path.name)
    return result, pin


def verify(folder, expect, *, parent=None):
    root = Path(folder).absolute()
    if root.is_symlink() or root.resolve() != root or not root.is_dir():
        raise ValueError("expected a local, unlinked review directory")

    def read(name):
        return evidence_session._bytes(safe_path(root, name))

    encoded = read("review.lock")
    if expect is not None and digest(encoded) != _pin(expect):
        raise ValueError("review pin mismatch")
    try:
        lock = predicate_core._decode(encoded)
        plan = lock["plan"]
        raw = read("report.md")
        files = {}
        if len(plan["sources"]) > MAX_SOURCES:
            raise ValueError("too many evidence files")
        for pair in plan["sources"].values():
            if len(pair) > 2:
                raise ValueError("invalid edition pair")
            for desc in pair.values():
                key = _pin(desc["sha256"])
                if key not in files:
                    files[key] = read(_object(desc))
                    if sum(map(len, files.values())) > evidence_session.MAX_TOTAL:
                        raise ValueError("evidence exceeds review budget")
        outputs, result, pin = _render(root, plan, raw, files, verify=True, session_pin=lock["session_sha256"])
        if any(read(name) != data for name, data in outputs.items()) or pin != digest(encoded):
            raise ValueError("review products differ from replay")
        if parent is not None:
            if not plan.get("revision"):
                raise ValueError("there is no revision to check against --parent")
            previous = verify(parent, _pin(plan["revision"]["parent_sha256"]))
            for key in ("imports", "preview_sha256", "shared_inputs"):
                if plan.get(key) != previous[0].get(key):
                    raise ValueError("mapping differs from the previous review")
            matched, markers = _alignment(*previous, plan["report"], raw, target_format=plan["format"])
            if markers != plan.get("markers"):
                raise ValueError("gene markers differ from the previous manuscript alignment")
            if "applied" in plan["revision"]:
                selected = [item["claim_id"] for item in plan["revision"]["applied"]]
                target, matched["applied"] = report_proposals.apply(previous[2], previous[1], selected)
                if target != raw:
                    raise ValueError("applied proposals do not reproduce this report")
            if json_bytes(matched) != json_bytes(plan["revision"]):
                raise ValueError("revision does not match the previous review")
        return plan, result, raw, files, pin
    except (KeyError, TypeError, AttributeError, IndexError, RecursionError, OverflowError) as exc:
        raise ValueError("invalid review receipt or inputs") from exc
