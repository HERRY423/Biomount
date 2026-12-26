"""Account for uncovered inputs and keep public catalog leads separate from direct predicates."""

from collections import Counter, defaultdict

from . import advisory_audit, radar


def _inventory(rows, sources):
    inventory = {}
    for key, versions in sources.items():
        linked = [r for r in rows if r["rule"] and r["rule"]["source"] == key and r["current"]]
        inventory[key] = {}
        for side, edition in versions.items():
            observations = [r[side] for r in linked if r[side]]
            inventory[key][side] = {
                "records": edition.records,
                "in_scope": edition.in_scope,
                "linked_checks": len(linked),
                "measured": sum(o["value"] is not None for o in observations),
                "lines": len({o["line"] for o in observations if "line" in o}),
                "issues": dict(Counter(o["issue"] for o in observations if o["issue"])),
            }
            if edition.mapping and edition.mapping.skipped_count:
                inventory[key][side]["unreadable_keys"] = {
                    "count": edition.mapping.skipped_count,
                    "rows": edition.mapping.skipped_rows,
                    "column": edition.mapping.key["column"],
                }
    return inventory


def _references(lines, hits, by_line):
    """Retain explicit citations even with no notice in the shipped change catalog."""
    references = []
    for n, line in enumerate(lines, 1):
        keys = set(advisory_audit._citations(line))
        keys.update("".join(k.split()) for k in advisory_audit.MENTION.findall(line) if k.startswith("PMID:"))
        for key in sorted(keys):
            related = [i for i in by_line.get(n, ()) if hits[i - 1]["matched"] == key]
            references.append({"line": n, "identifier": key, "leads": related})
            if len(references) > 10000:
                raise ValueError("review up to 10000 citation mentions at a time")
    return references


def summarize(plan, raw, rows, sources, report, sites):
    slots = ["report", *sorted(sites, key=lambda s: int(s[1:]))]
    scan = radar.scan([report, *(sites[s] for s in slots[1:])], assembly=plan["assembly"], limit=1000)
    for stats, name in zip(scan["inputs"], slots):
        pin = plan["report"]["sha256"] if name == "report" else sources[name]["current"].decoded_sha256
        if stats["decoded_sha256"] != pin:
            raise ValueError("input changed during advisory scan")
        stats["source_slot"] = name
    by_line, by_site = defaultdict(list), defaultdict(list)
    for i, hit in enumerate(scan["findings"], 1):
        name = slots[hit["file"] - 1]
        hit["source_slot"] = name
        if name == "report":
            by_line[hit["line"]].append(i)
        else:
            by_site[name, hit["line"], hit["matched"]].append(i)
    for row in rows:
        # A citation can share a line with multiple checks. Never assert that it supports a specific predicate.
        line = row["span"]["line"]
        row["line_leads"] = by_line.get(line, [])[:20]
        row["site_leads"] = []
        rule, obs = row["rule"], row["current"]
        if obs and rule["key"] == "variant" and "line" in obs:
            row["site_leads"] = by_site.get((rule["source"], obs["line"], rule["row"]), [])[:20]
    lines = raw.decode("utf-8-sig").splitlines()
    addressed = {r["span"]["line"] for r in rows}
    references = _references(lines, scan["findings"], by_line)
    coverage = {
        "lines": len(lines),
        "prose_lines": len(addressed),
        "references": references,
        "distinct_references": len({c["identifier"] for c in references}),
        "citations_with_leads": sum(bool(c["leads"]) for c in references),
        "excluded_nonblank_lines": sum(bool(t.strip()) and i not in addressed for i, t in enumerate(lines, 1)),
        "unlinked_reasons": dict(Counter(r["issue"] for r in rows if r["status"] == "unlinked")),
        "sources": _inventory(rows, sources),
    }
    if plan["format"] != "report-review/1":
        coverage["excluded_ranges"] = excluded(lines, addressed)
    return scan, coverage


def excluded(lines, addressed):
    """One-based inclusive ranges of nonblank lines outside the prose reader."""
    ranges = []
    for n, text in enumerate(lines, 1):
        if text.strip() and n not in addressed:
            if ranges and ranges[-1][1] + 1 == n:
                ranges[-1][1] = n
            else:
                ranges.append([n, n])
    return ranges
