"""Rank mappings by header structure and exact entity overlap. Never rank by observations or verdicts."""

import re
from collections import Counter, defaultdict

from . import report_extract, report_symbols
from . import review_mapping as mapping


def targets(raw):
    names = defaultdict(set)
    for item in report_extract.extract(raw, set(), None, scoped=True):
        names["requested_scope"].update(item.get("scope", {}))
        if item.get("scope", {}).get("condition"):
            names["condition"].add(item["scope"]["condition"])
        for role, value in item["selectors"]:
            if role in mapping.KEYS:
                names[role].add(value)
    # Include possible leading identifiers when ranking. Adding a marker is a separate opt-in.
    for item in report_symbols.candidates(raw, None):
        names["gene"].add(item["name"])
    return names


_DRAFT_KEYS = {
    "chr",
    "chromosome",
    "chromosomes",
    "chromosomeid",
    "chromosomename",
    "pseudochromosome",
    "pseudochromosomename",
    "scaffold",
    "scaffolds",
    "scaffoldid",
    "candidate",
    "featureid",
    "metaboliteid",
    "compoundid",
}


def _draft_key(heading):
    return re.sub(r"[ _.-]", "", heading.strip().casefold()) in _DRAFT_KEYS


def _declared(h, number, info):
    role, unit, group = info
    reason = ""
    if not role and _draft_key(h[-1]):
        return "id", unit, group, None, ""
    if role in mapping.MEASURES:
        kind, expected = mapping.MEASURES[role]
        if not (unit or expected):
            reason = "declare_unit"
        if unit and expected and unit != expected:
            reason = "unit_conflict"
        unit = unit or expected
    else:
        # Offer a draft declaration only. An unfamiliar heading cannot introduce a new comparison.
        label = h[-1].strip()
        if unit:
            label = mapping._UNIT_SUFFIX.sub("", label).strip()
        stem = label.lower().replace(" ", "_")
        if stem in ("number_of_genes", "gene_number", "no._of_genes", "no_of_genes"):
            stem = "gene_count"
        if role:
            return role, unit, group, None, reason
        if unit == "bp" and stem in ("length", "chromosome_length", "scaffold_length", "sequence_length"):
            stem = "length_bp"
        elif re.fullmatch(r"[a-z][a-z0-9_]{0,41}_count", stem):
            unit = unit or stem[:-6] + "s"
        else:
            return role, unit, group, None, reason
        role, kind, reason = stem, "count", "declare_measure"
    ops = ["=="] if kind == "count" else list(mapping.OPS)
    return role, unit, group, {"column": number, "type": kind, "unit": unit, "operators": ops}, reason


def _sample(row):
    return {
        "row": row.number,
        "cells": [c[:200] for c in row.cells],
        "section": row.section,
        "unreadable": sorted(n for n, val in row.substitutions if val is False),
    }


def inspect(table, names):
    view = {
        "table": table.name,
        "article": table.article,
        "caption": table.caption,
        "notes": table.notes,
        "schema_sha256": table.schema,
        "direction_warning": mapping.check_direction(table),
        "columns": [],
        "samples": [],
        "rows": 0,
        "issue": table.issue,
        "choices": [],
        "merged": list(table.merged),
    }
    if table.issue:
        return view
    if table.article and table.caption:
        view["layout_sha256"] = table.schema_for("")
    if table.header_rows:
        view["header_rows"] = list(table.header_rows)
    keys, scopes, blocks = {}, {}, defaultdict(list)
    reasons = []
    info = mapping.headings(table)
    aliases = defaultdict(Counter)
    unique = defaultdict(set)
    count_styles = {}
    gene_counts = {}
    blocked_counts = Counter()
    blocked_rows = defaultdict(list)
    invalid_keys = Counter()
    invalid_rows = defaultdict(list)
    if table.header_rows and table.header_rows[0] != 1:
        reasons.append("check_header")
    for n, h in enumerate(table.headers, 1):
        role, unit, group, field, reason = _declared(h, n, info[n - 1])
        view["columns"].append({"column": n, "header": h, "role": role, "unit": unit, "block": list(group)})
        if role in mapping.KEYS:
            keys[n] = (role, Counter())
        if role in mapping.SCOPE:
            if role in scopes:
                reasons.append("duplicate_scope")
            scopes[role] = n
        if field and field["type"] == "count":
            count_styles[n] = set()
        if not unit and (not role or role == "gene"):
            # A qualified plural may also be a list. Require integer cells and a separate matching key.
            label = " ".join(h[-1].casefold().split())
            if re.fullmatch(r"#\s*genes|(?:[a-z][a-z0-9]* ){1,3}genes", label):
                name = label.lstrip("#").strip().replace(" ", "_")[:-5] + "gene_count"
                if len(name) <= 48:
                    gene_counts[n] = name
                    count_styles[n] = set()
        if field:
            if re.sub(r"[ _().-]", "", h[-1].lower()) == "fdrpvalue":
                reason = "confirm_statistic"
            blocks[group].append((role, field, reason))
    labels = mapping.direction_columns(table)
    effects = [c["column"] for c in view["columns"] if c["role"] == "log2FoldChange"]
    conventions = Counter()
    if labels:
        view["direction_columns"] = labels
    for row in table.rows:
        view["rows"] += 1
        if len(view["samples"]) < 4:
            view["samples"].append(_sample(row))
        matches = []
        invalid = dict(row.substitutions)
        if len(labels) == len(effects) == 1:
            label, field = labels[0], effects[0]
            convention = (
                None
                if label in invalid
                else mapping.sign_convention(row.cells[label - 1], invalid.get(field, row.cells[field - 1]))
            )
            conventions[convention or "unresolved"] += 1
        for n, styles in count_styles.items():
            styles.add(mapping.integer_style(invalid.get(n, row.cells[n - 1])))
        for n, value in row.substitutions:
            if value is False:
                blocked_counts[n] += 1
                if len(blocked_rows[n]) < 100:
                    blocked_rows[n].append(row.number)
        for n in scopes.values():
            value = row.cells[n - 1].strip()
            if len(unique[n]) < 32 and 0 < len(value) <= 256:
                unique[n].add(value)
        for n, cell in enumerate(row.cells, 1):
            if n in invalid or mapping.invalid_key(cell):
                invalid_keys[n] += 1
                if len(invalid_rows[n]) < 100:
                    invalid_rows[n].append(row.number)
                continue
            if n not in keys:
                continue
            role, counts = keys[n]
            key = cell.strip()
            if key in names.get(role, ()) or role == "gene_id" and key in names.get("gene", ()):
                counts[key] += 1
                matches.append(n)
            elif role == "id" and key in names.get("gene", ()):
                aliases[n][key] += 1
                matches.append(n)
        # Keep the opening rows and a small, source-ordered sample of other identifier hits.
        # Include conflicting and repeated records. Neither the value nor any verdict ranks them.
        if matches and view["rows"] > 4 and len(view.get("matches", ())) < 4:
            view.setdefault("matches", []).append(dict(_sample(row), key_columns=matches))
    for n, name in gene_counts.items():
        styles = count_styles[n] - {"missing"}
        if (
            styles
            and "invalid" not in styles
            and any(i != n and hits for i, (_, hits) in keys.items())
            and not aliases.get(n)
            and not (n in keys and keys[n][1])
        ):
            group = info[n - 1][2]
            field = {"column": n, "type": "count", "unit": "genes", "operators": ["=="]}
            blocks[group].append((name, field, "declare_measure"))
            view["columns"][n - 1].update(role=name, unit="genes")
            keys.pop(n, None)
    if conventions:
        view["direction_counts"] = dict(conventions)
    # The default is safe only if every printed label agrees. Recheck each
    # addressed row on subsequent editions, even for an automatic mapping.
    if labels and (not conventions or set(conventions) != {"positive_is_up"}):
        view["direction_warning"] = True
    for n, count in blocked_counts.items():
        view["columns"][n - 1].update(unreadable=count, unreadable_rows=blocked_rows[n])
    for n, count in invalid_keys.items():
        view["columns"][n - 1].update(invalid_keys=count, invalid_key_rows=invalid_rows[n])
    for n, counts in aliases.items():
        if not keys[n][1] and counts:
            keys[n] = ("gene", counts)
            reasons.append("generic_key")
    for n, values in unique.items():
        view["columns"][n - 1]["examples"] = sorted(values)
    for n, (_, counts) in keys.items():
        view["columns"][n - 1].update(matched_keys=len(counts), repeated_keys=sum(c > 1 for c in counts.values()))
    if any(
        re.match(r"^[+−-]?[0-9]+,[0-9]+(?:[Ee−+-]|$)", row["cells"][n - 1].strip())
        for row in view["samples"]
        for n, column in enumerate(view["columns"], 1)
        if column["role"] in mapping.MEASURES
    ):
        reasons.append("decimal_comma")
    if not keys:
        reasons.append("choose_key")
    k = max(keys, key=lambda i: len(keys[i][1]), default=1)
    role, hits = keys.get(k, ("id", Counter()))
    if not hits:
        reasons.append("no_matching_keys")
    if role == "gene_id" and any(
        mapping._identifier(r["cells"][k - 1], {"normalize": "ensembl_spacing"}) != r["cells"][k - 1].strip()
        for r in view["samples"]
    ):
        reasons.append("check_spacing")
    if sum(bool(counts) for _, counts in keys.values()) > 1:
        reasons.append("competing_keys")
    if table.merged:
        reasons.append("check_row_groups")
    if table.headers[k - 1][-1].strip().lower() == "name":
        reasons.append("generic_key")
    if any(c > 1 for c in hits.values()) and not scopes:
        reasons.append("repeated_keys")
    groups = [g for g in blocks if g] or [()]
    if len(groups) > 128:
        raise ValueError("split tables with over 128 comparison blocks")
    required = defaultdict(list)
    if "condition" not in scopes:
        for value, block in mapping.condition_labels(info).items():
            if value in names.get("condition", ()):
                required[block].append(value)
    for group in groups:
        block_keys = [i for i in keys if group and info[i - 1][2] and info[i - 1][2][0] == group[0]]
        if len(block_keys) == 1:
            k = block_keys[0]
            role, hits = keys[k]
        issues = list(reasons)
        if _draft_key(table.headers[k - 1][-1]):
            issues.append("confirm_identifier")
        if invalid_keys[k] or blocked_counts[k]:
            issues.append("unreadable_keys")
        if group:
            issues.append("confirm_comparison")
        fields = {}
        for label, field, reason in blocks[group] + (blocks.get((), []) if group and len(groups) == 1 else []):
            if label in fields:
                issues.append("competing_columns")
            else:
                fields[label] = field
            if reason:
                issues.append(reason)
        for label, field in fields.items():
            styles = count_styles.get(field["column"], set()) - {"plain", "missing"}
            if styles.intersection({",", "space"}):
                issues.append("check_grouping")
                if len(styles) == 1:
                    fields[label] = dict(field, grouping=next(iter(styles)))
        if "log2FoldChange" in fields and view["direction_warning"]:
            issues.append("confirm_direction")
        if not fields:
            issues.append("choose_measure")
        spec = {
            "table": table.name,
            "confirmed": False,
            "key": {"role": role, "column": k},
            "scope": scopes,
            "fields": fields,
        }
        options = mapping.context_options(table, group)
        requested = names.get("requested_scope", set())
        if (
            (group or requested & {"contrast", "group", "reference"})
            and "contrast" in options
            and not {"group", "reference", "condition", "contrast"}.intersection(scopes)
        ):
            spec["context"] = {"contrast": options["contrast"]}
            if not group:
                issues.append("confirm_comparison")
        if "method" in requested and "method" in options and "method" not in scopes:
            spec.setdefault("context", {})["method"] = options["method"]
            issues.append("confirm_method")
        if "timepoint" in options and "timepoint" not in scopes:
            spec.setdefault("context", {})["timepoint"] = options["timepoint"]
        if not issues:
            try:
                mapping.validate(spec, table)
            except ValueError:
                issues.append("check_declaration")
        view["choices"].append(
            {
                "mapping": spec,
                "block": list(group),
                "context_options": options,
                **({"condition_labels": sorted(required[group])} if required[group] else {}),
                "matched_keys": len(hits),
                "reasons": sorted(set(issues)),
            }
        )
    if table.header_rows:
        from .review_workbook import letter

        for col in view["columns"]:
            col["letter"] = letter(col["column"])
    return view


def _earlier_signs(view):
    return {k: view[k] for k in ("direction_warning", "direction_counts") if k in view}


def _compare(view, before):
    """Only apply one mapping to both editions if its complete structural context still matches."""
    if view["issue"]:
        return
    if not before:
        view.update(issue="missing_baseline_table", choices=[])
        return
    view["earlier"] = {
        "rows": before["rows"],
        "schema_sha256": before["schema_sha256"],
        "issue": before["issue"],
        "caption": before["caption"],
        "notes": before["notes"],
        **_earlier_signs(before),
    }
    if before["issue"] or view["schema_sha256"] != before["schema_sha256"]:
        view["earlier"]["headers"] = [c["header"] for c in before["columns"]]
        view.update(issue="unreadable_baseline" if before["issue"] else "baseline_schema_changed", choices=[])
        return
    for col, earlier in zip(view["columns"], before["columns"]):
        if earlier.get("invalid_keys"):
            col.update(earlier_invalid_keys=earlier["invalid_keys"], earlier_invalid_rows=earlier["invalid_key_rows"])
    for choice in view["choices"]:
        col = view["columns"][choice["mapping"]["key"]["column"] - 1]
        if (
            before["direction_warning"]
            and "log2FoldChange" in choice["mapping"]["fields"]
            and "confirm_direction" not in choice["reasons"]
        ):
            choice["reasons"].append("confirm_direction")
        if col.get("earlier_invalid_keys") and "unreadable_keys" not in choice["reasons"]:
            choice["reasons"].append("unreadable_keys")


def suggest(tables, names, *, baseline=None):
    views = [inspect(t, names) for t in tables]
    if baseline is not None:
        earlier = {t.name: inspect(t, names) for t in baseline}
        for view in views:
            _compare(view, earlier.get(view["table"]))
            if not view["issue"] and "layout_sha256" in view:
                # A published correction can print the old and new table side by side.
                # Matching captions and cells never imply which one is earlier.
                matches = [
                    t
                    for t in earlier.values()
                    if t["table"] != view["table"] and t.get("layout_sha256") == view["layout_sha256"]
                ]
                if len(matches) > 15:
                    raise ValueError("split articles with over 16 identical table layouts")
                if matches:
                    view["baseline_choices"] = [
                        {
                            "table": t["table"],
                            "rows": t["rows"],
                            "samples": t["samples"],
                            **_earlier_signs(t),
                            "invalid_keys": {
                                str(c["column"]): [c["invalid_keys"], c["invalid_key_rows"]]
                                for c in t["columns"]
                                if c.get("invalid_keys")
                            },
                        }
                        for t in matches
                    ]
                    for choice in view["choices"]:
                        choice["reasons"].append("confirm_baseline")
    choices = [option for t in views for option in t["choices"]]
    if not choices:
        return {
            "tables": views,
            "selection": None,
            "status": "unparsed",
            "reasons": ["no_readable_tables"],
            "next_action": "supply_rectangular_table",
        }
    viable = [c for c in choices if c["matched_keys"] and c["mapping"]["fields"]]
    best = max(viable or choices, key=lambda c: (c["matched_keys"], len(c["mapping"]["fields"])))
    reasons = best["reasons"].copy()
    if len({c["mapping"]["table"] for c in viable}) > 1:
        reasons.append("competing_tables")
    if len(viable) > 1 and any(c["block"] for c in viable) and "confirm_comparison" not in reasons:
        reasons.append("confirm_comparison")
    return {
        "tables": views,
        "selection": best["mapping"],
        "status": "needs_confirmation" if reasons else "ready",
        "reasons": reasons,
        "next_action": "review_mapping" if reasons else "import",
    }
