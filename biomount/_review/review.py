"""Deterministic, read-only indexes over the two frozen sides of an evidence workspace."""

import csv
import io
import json
import re
import shlex
from collections import Counter, defaultdict
from functools import lru_cache

from .config import msg
from .discovery import at
from .observations import field_pointer
from .projects import json_bytes
from .recheck import release_label
from .snapshots import digest

TSV = "text/tab-separated-values"
MD = "text/markdown"
HOME = "review/README.md"
INDEX = "review/by-entity/index.tsv"
FIXED = {HOME: MD, INDEX: TSV, "review/queue.tsv": TSV, "review/coverage.tsv": TSV, "review/affected-claims.tsv": TSV}
PRIORITY = ("CONTRADICTED", "WITHDRAWN_OR_MERGED", "IDENTITY_CHANGED", "CHANGED")
LABELS = {"rna.qc": "Sample and cell QC", "rna.expression": "Donor expression counts", "rna.cell_types": "Cell type annotation",
          "rna.mapping": "Gene identifier mapping", "rna.design": "Donors and contrasts", "rna.differential": "Differential expression",
          "rna.gene_sets": "Pathway membership", "rna.background": "Enrichment background", "rna.enrichment": "Pathway enrichment", "rna.gsea": "Preranked GSEA",
          "rna.selection": "Gene selection", "rna.reference": "RNA reference annotation", "rna.pipeline_version": "Quantification pipeline version",
          "rna.derivation": "Pathway sources and derivation", "rna.sensitivity": "Method and donor sensitivity",
          "rna.interactions": "Condition by cell type interaction", "rna.interaction_gsea": "Interaction enrichment",
          "clinvar.classification": "Clinical classification", "clinvar.review_status": "Review stars",
          "clinvar.membership": "Record membership", "clinvar.gene_counts": "Gene counts",
          "gnomad.af": "Allele frequency", "gnomad.af.context": "Frequency evidence", "literature.retraction": "Retraction flag",
          "spatial.tissue_spots": "Tissue spot count", "spatial.tissue_mask": "Tissue mask digest", "spatial.frame": "Coordinate frame",
          "spatial.expression": "Expression panel and QC", "spatial.regional_expression": "Regional expression",
          "spatial.neighborhood": "Spatial neighborhood graph", "spatial.registration": "Registration", "spatial.mask_version": "Mask version",
          "spatial.image_version": "Image version", "spatial.region_version": "Region annotation version"}
COVERAGE = ("lost", "incomparable", "gained", "missing_both")
SIDES = {"baseline": "from", "current": "to"}
HEAD = ["item", "status", "entity", "variation_id", "evidence", "before", "after", "task", "entity_id", "detail",
        "axis", "direction", "stratum", "rule", "claims", "contains_sample_data"]
REFS = ("record", "pointer", "sha256", "selection", "snapshot", "scope", "source_sha256", "variation_id")
CLAIM_FIELDS = ["claim", "action", "effect", "item", "evidence", "status", "dependency", "axis", "supports",
                "reason", "text", "detail", "contains_sample_data"]


def _text(value):
    if value is None:
        return ""
    if not isinstance(value, str):
        return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return value.replace("\r", r"\r").replace("\n", r"\n").replace("\t", r"\t")


def _tsv(fields, rows):
    # Keep one physical line per observation, including free-text project claims.
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    for row in rows:
        writer.writerow(_text(row.get(k)) for k in fields)
    return out.getvalue().encode()


def _md(value, limit=90):
    raw = _text(value)
    if len(raw) > limit:
        raw = raw[:limit-1] + "…"
    # Treat provider and project text as data, including in table cells.
    return "`" + raw.replace("`", "ˋ").replace("|", "｜") + "`" if raw else "—"


def _stable_key(entity):
    kind = entity["type"]
    if kind == "transcriptome" and entity.get("study_accession"):
        return entity["study_namespace"] + "/" + entity["study_accession"]
    if kind == "spatial" and entity.get("section_accession"):
        return entity["section_namespace"] + "/" + entity["section_accession"]
    return next((entity[k] for k in ("hgnc_id", "ensembl_gene_id", "vrs_id", "spdi", "accession", "network", "pmid")
                 if entity.get(k)), entity["label"])


def entity_groups(report):
    """One page per compared record. Do not coalesce unrelated records with an ambiguous stable key."""
    groups = defaultdict(list)
    for i, item in enumerate(report["items"]):
        side = "baseline" if item["baseline_ref"] else "current"
        groups[side, item[side + "_ref"]["record"], item["entity"]["label"]].append(i)
    pages = {}
    used = set()
    for identity, indices in sorted(groups.items()):
        entity = report["items"][indices[0]]["entity"]
        if report["contains_sample_data"]:
            # No accession, coordinate, project label or user-supplied identifier in a filename.
            name = f"entity-{len(pages)+1:05d}"
        else:
            stable = _stable_key(entity)
            stem = re.sub(r"[^a-zA-Z0-9_.-]+", "-", str(stable)).strip(".-")[:72]
            name = f"{entity['type']}-{stem or 'unknown'}"
            if len(str(stable)) > 72 or name.lower() in used:
                name += "-" + digest(json_bytes(identity))[:16]
        if name.lower() in used:
            raise ValueError("ambiguous review page identity")
        used.add(name.lower())
        pages[name] = indices
    return pages


def page_path(key):
    return f"review/by-entity/{key}.md"


def _coverage(item):
    return item.get("coverage") or ("lost" if item.get("coverage_lost") else "incomparable")


def _queued(item):
    return item["material"] and item["status"] in PRIORITY


def _task(item, key):
    if item.get("variation_id"):
        return "clinvar-" + str(item["variation_id"])
    if item.get("paper"):
        return "paper-" + str(item["paper"])
    if item.get("transcript"):
        return key + "/" + item["transcript"]
    ref = item["baseline_ref"] or item["current_ref"]
    return key + ref.get("pointer", "")


def _dependencies(items, baseline, private):
    """Index the baseline claim vocabulary, including the virtual clinvar.json selector."""
    table = defaultdict(list)
    for i, item in enumerate(items):
        ref = item["baseline_ref"]
        if ref:
            table[ref["record"]].append(i)
    for path in baseline.manifest["evidence"]:
        record = ("sha256:" + baseline.files[path]["sha256"]) if private else path
        if private and baseline.evidence_path(record) != path:
            continue  # Ambiguous private references must go to manual resolution.
        alias = path.rpartition("/")[0] + "/clinvar.json"
        for i in table.get(record, ()):
            yield path, i
            if items[i]["evidence"].startswith("clinvar.") or items[i]["rule"] == "entity.coverage":
                yield alias, i


def _blocks(item, axis):
    # A missing parent observation can suppress all its child fields in drift.json.
    if item["rule"] == "entity.coverage":
        return True
    if item["evidence"] in ("clinvar.records", "clinvar.membership", "clinvar.variation_id"):
        return axis in ("pathogenicity", "stars", "date", "submitters", "count")
    if item["evidence"] == "vep.annotation":
        return axis in ("consequence", "prediction", "annotation")
    return False


def _claim_rows(report, baseline, claims, keys):
    if not claims:
        return
    private = report["contains_sample_data"]
    items = report["items"]
    by_path = defaultdict(list)
    for path, i in _dependencies(items, baseline, private):
        by_path[path].append(i)
    effects = {(r["id"], r["item"]): r["effect"] for r in report.get("claims", [])}
    for n, claim in enumerate(claims, 1):
        ident = f"claim-{n}" if private else claim["id"]
        base = {"claim": ident, "axis": claim["axis"], "supports": claim["supports"],
                "text": None if private else claim.get("text"), "contains_sample_data": private}
        seen = set()
        for number, path in enumerate(dict.fromkeys(claim["evidence"]), 1):
            dependency = f"dependency-{number}" if private else path
            matched = False
            for i in by_path[path]:
                item = items[i]
                if not (item["axis"] == claim["axis"] or _blocks(item, claim["axis"])):
                    continue
                matched = True
                status = item["status"]
                if i in seen or status in ("UNCHANGED", "VERSION_ONLY"):
                    continue
                seen.add(i)
                effect = effects.get((ident, i))
                if status == "NOT_COMPARABLE":
                    reason = msg("Check coverage or identity before comparing this evidence")
                elif status == "CONTRADICTED":
                    reason = msg("Check the source record for conflicting evidence or retraction")
                elif effect:
                    reason = msg("Reassess in the direction specified at baseline")
                else:
                    reason = msg("A dependency changed. Review the direction of the effect")
                yield {**base, "action": "reassess" if effect else "review", "effect": effect, "item": i,
                       "status": status, "evidence": item["evidence"], "reason": reason,
                       "dependency": dependency, "detail": page_path(keys[i])}
            if not matched:
                yield {**base, "action": "review", "status": "UNRESOLVED", "dependency": dependency,
                       "reason": msg("No matching baseline record and evidence axis")}


def _version(value):
    return value if isinstance(value, str) else release_label(value) if value is not None else ""


def _locator(snapshot, item, side, record):
    """Record, row and field references have different meanings for a reader."""
    ref = item[side + "_ref"]
    if not ref:
        return {"scope": "missing", "snapshot": snapshot.id}
    sha = ref["sha256"]
    path = snapshot.evidence_path(ref["record"])
    loc = {"record": ref["record"], "sha256": sha, "snapshot": snapshot.id,
           "selection": _version(item["versions"][SIDES[side]]), "variation_id": item.get("variation_id")}
    if side == "current" and item.get("current_variation_id"):
        loc["variation_id"] = item["current_variation_id"]
    if path is None:
        if ref["record"] == "sha256:" + sha:
            return {**loc, "scope": "ambiguous"}
        raise ValueError("review reference is not a frozen evidence record")
    if snapshot.files[path]["sha256"] != sha:
        raise ValueError("review record digest differs from the comparison")
    if ref.get("source_sha256"):
        # Legacy count extracts point to a source file, not a column of the record.
        source = ref["source_sha256"]
        if "sources/" + source + ".bin" not in snapshot.manifest["evidence"][path]:
            raise ValueError("review source is not archived with this record")
        return {**loc, "scope": "source", "pointer": ref.get("pointer"), "source_sha256": source}
    pointer = field_pointer(item, side, record(side, path))
    if pointer:
        return {**loc, "scope": "field", "pointer": pointer}
    if ref.get("pointer"):
        at(record(side, path), ref["pointer"])
        return {**loc, "scope": "row", "pointer": ref["pointer"]}
    return {**loc, "scope": "record"}


def _row(i, item, key, private, claims, snapshots, record):
    def value(v):
        return "withheld" if private and v is not None else v
    row = {"item": i, "entity": key if private else item["entity"]["label"], "entity_id": key,
           "task": _task(item, key), "detail": page_path(key), "before": value(item["from"]), "after": value(item["to"]),
           "claims": sorted(set(claims)) if claims else None, "contains_sample_data": private,
           **{k: item.get(k) for k in ("variation_id", "status", "rule", "evidence", "axis", "stratum", "direction")}}
    for side in SIDES:
        loc = _locator(snapshots[side], item, side, record)
        row.update({side + "_" + k: v for k, v in loc.items()})
    if item["status"] == "NOT_COMPARABLE":
        row.update(coverage=_coverage(item), reason=item.get("reason"))
    row["count_scope"] = item.get("scope")
    return row


def _sensitivity(private):
    if private:
        return msg("> `contains_sample_data=true` Sample-derived information. This index hides identifiers and "
                   "values. Keep snapshots and receipts in controlled storage.")
    return msg("`contains_sample_data=false` Check each snapshot’s source terms before sharing.")


def _gene_changes(row, record):
    if (row["contains_sample_data"] or row["evidence"] != "spatial.expression"
            or row["status"] != "CHANGED"):
        return
    old, new = (record(side, row[side + "_record"]).get("gene_stats", {}) for side in SIDES)
    for gene in sorted(old.keys() & new.keys()):
        a, b = old[gene], new[gene]
        for key, name in (("moran_i", "Moran’s I"), ("gene_umi", "UMI"), ("detection_fraction", msg("Detection rate")),
                          ("pooled_cp10k", msg("Per 10,000 UMI")), ("n", msg("Included spots")), ("status", msg("Statistic status"))):
            if a[key] != b[key]:
                yield a["symbol"], gene, name, a[key], b[key]


def _preview(field, value):
    if isinstance(value, dict):
        if field == "rna.gene_sets":
            return msg("{} entries · {}", value['count'], value['members_sha256'][:10])
        if field == "rna.background":
            return msg("{} candidates · {}", value['candidates'], value['members_sha256'][:10])
        if field in ("rna.differential", "rna.enrichment", "rna.gsea"):
            return msg("{} tests · {}", value['tested'], value['results_sha256'][:10])
        if field == "rna.expression":
            return msg("{} groups · {}", value['usable'], value['counts_sha256'][:10])
        if field == "rna.qc":
            return msg("{} donors · kept {}/{}", value['donors'], value['retained_units'], value['input_units'])
        if field == "spatial.expression":
            return msg("{} measured spots · {}", value['tissue_qc']['measured'], value['panel_and_qc_sha256'][:10])
        if field == "spatial.regional_expression":
            return msg("{} annotated spots · {}", value['annotated_positive_depth'], value['table_sha256'][:10])
    return value


def _change_label(row, record):
    change = next(_gene_changes(row, record), None)
    if change:
        symbol, _, metric, before, after = change
        return f"{_md(symbol)} {metric} {_md(before)} → {_md(after)}"
    field = row["evidence"]
    before, after = (_preview(field, row[side]) for side in ("before", "after"))
    return f"{msg(LABELS[field]) if field in LABELS else field} {_md(before, 24)} → {_md(after, 24)}"


def _pathway_changes(snapshots, item):
    ranked = item["evidence"] == "rna.gsea"
    def observed(side):
        if not item.get(side + "_ref"):
            return {}
        path = item[side + "_ref"]["record"].rpartition("/")[0] + ("/gsea.tsv" if ranked else "/enrichment.tsv")
        if path not in snapshots[side].files:
            return {}
        table = io.StringIO(snapshots[side].read(path)[1].decode())
        return {(r["cell_type"], r["pathway"], r["direction"]): r
                for r in csv.DictReader(table, delimiter="\t", quoting=csv.QUOTE_NONE)}

    def value(row):
        if not row:
            return msg("Absent")
        if not row["q_value"]:
            return row["status"]
        if ranked:
            return f'NES={float(row["nes"]):.4g} · q={float(row["q_value"]):.5g}'
        return f'{row["hits"]}/{row["in_background"]} · q={float(row["q_value"]):.5g}'

    before, after = (observed(side) for side in SIDES)
    changed = [k for k in sorted(before.keys() | after.keys()) if before.get(k) != after.get(k)]
    if not changed:
        return ["", msg("Pathway inputs changed while the displayed statistics stayed the same. Check members, "
                        "background and selection criteria.")]
    method = "GSEA" if ranked else msg("Pathway test")
    note = msg("Compare leading-edge genes and ranks across releases.") if ranked else msg("The score divides hits by members in the background.")
    lines = ["", msg("## {} changes", method), "", msg("{} changed rows. Showing up to 20. {}", len(changed), note), "",
             msg("| Group | Pathway | Direction | Baseline | Current |"), "| --- | --- | --- | --- | --- |"]
    for k in changed[:20]:
        lines.append("| " + " | ".join(_md(v) for v in (*k, value(before.get(k)), value(after.get(k)))) + " |")
    return lines


def _page(key, indices, items, rows, private, record, snapshots, *, legacy_links=False):
    entity = items[indices[0]]["entity"]
    label = key if private else entity["label"]
    lines = [f"# {_md(label)} · {_md(entity['type'])}", "", msg(
                "[Review home](../README.md) · [Changes](../queue.tsv) · [Coverage](../coverage.tsv) · [Full "
                "comparison](../../diff/drift.json)"), "",
             _sensitivity(private), ""]
    if not private:
        lines += [msg("Entity ID {}", _md(_stable_key(entity))), ""]
    links = {}
    for i in indices:
        for side in SIDES:
            ref = items[i][side + "_ref"]
            if ref:
                links[side, ref["record"]] = ref["sha256"]
    lines += [msg("| Snapshot | Evidence record | SHA-256 |"), "| --- | --- | --- |"]
    for (side, path), sha in links.items():
        name = msg("Baseline") if side == "baseline" else msg("Current")
        link = _md(path) if private else f"[{path}](../../snapshots/{side}/{path})"
        if not private and entity["type"] == "transcriptome" and record(side, path).get("tables_sha256"):
            base = f"../../snapshots/{side}/" + path.rpartition("/")[0]
            if legacy_links:
                link += msg(" · [Study]({}/summary.md) · [Differential expression]({}/differential.tsv) · "
                            "[Background]({}/background.tsv) · [Enrichment]({}/enrichment.tsv)", base, base, base, base)
            else:
                link += msg(" · [Sample QC]({0}/samples.tsv) · [Donor coverage]({0}/libraries.tsv) · "
                            "[Differential expression]({0}/differential.tsv) · [Background]({0}/background.tsv) · "
                            "[Enrichment]({0}/enrichment.tsv)", base)
            if record(side, path).get("gsea"):
                link += msg(" · [GSEA]({}/gsea.tsv) · [Gene ranks]({}/ranks.tsv)", base, base)
            if not legacy_links:
                link += msg(" · [Original study summary (Chinese)]({}/summary.md)", base)
        if not private and entity["type"] == "spatial" and record(side, path).get("tables_sha256"):
            base = f"../../snapshots/{side}/" + path.rpartition("/")[0]
            if legacy_links:
                link += msg(" · [Section]({}/summary.md) · [Interactive map]({}/map.html) · [Gene "
                            "statistics]({}/genes.tsv) · [Regional expression]({}/expression.tsv)", base, base, base, base)
            else:
                link += msg(" · [Spot QC]({0}/spots.tsv) · [Region coverage]({0}/regions.tsv) · "
                            "[Gene statistics]({0}/genes.tsv) · [Regional expression]({0}/expression.tsv) · "
                            "[Original section summary (Chinese)]({0}/summary.md) · "
                            "[Interactive map (Chinese)]({0}/map.html)", base)
        lines.append(f"| {name} | {link} | `{sha}` |")
    lines += ["", msg("## Release comparison"), "", msg("`item` is the zero-based index in `diff/drift.json`. One task may include several fields."), ""]
    changes = [i for i in indices if items[i]["status"] in PRIORITY]
    gaps = [i for i in indices if items[i]["status"] == "NOT_COMPARABLE"]
    if changes or gaps:
        lines += [msg("| item | Task | Field | Baseline | Current | Assessment |"), "| --- | --- | --- | --- | --- | --- |"]
        for i in sorted(changes, key=lambda n: (not _queued(items[n]), PRIORITY.index(items[n]["status"]))) + gaps:
            item = items[i]
            task = _task(item, key)
            field = item["evidence"] + (" · " + item["stratum"] if item.get("stratum") else "")
            if item.get("scope") == "selection":
                field += msg(" · selection only")
            if i in rows:
                row = rows[i]
                before, after = (_preview(row["evidence"], row[k]) for k in ("before", "after"))
                status = row.get("coverage", row["status"])
            else:
                before, after = ("withheld", "withheld") if private else (item["from"], item["to"])
                status = msg("Background change")
            lines.append(f"| {i} | {_md(task)} | {_md(field)} | {_md(before)} | {_md(after)} | {status} |")
    counts = Counter(items[i]["status"] for i in indices)
    lines += ["", msg("{} version-only changes and {} unchanged fields.", counts['VERSION_ONLY'], counts['UNCHANGED'])]
    if not private:
        for i in changes:
            if items[i]["evidence"] in ("rna.enrichment", "rna.gsea"):
                lines.extend(_pathway_changes(snapshots, items[i]))
    stats = [entry for i in changes if i in rows for entry in _gene_changes(rows[i], record)]
    if stats:
        lines += ["", msg("## Spatial expression changes"), "", msg("| Gene | Feature ID | Statistic | Baseline | Current |"), "| --- | --- | --- | --- | --- |"]
        lines.extend("| " + " | ".join(_md(v) for v in entry) + " |" for entry in stats)
        lines += ["", msg("Moran’s I describes expression patterns within one section. Check the tissue mask, "
                          "measurement coverage and number of valid neighbors.")]
    for i in changes + gaps:
        if i not in rows:
            continue
        row, item = rows[i], items[i]
        lines += ["", f"### {i} · {_md(row['evidence'])}", "", msg("Rule {}", _md(row['rule']))]
        if row.get("reason"):
            lines.append(f" · {row['reason']}")
        if row["claims"]:
            lines.append(msg(" · Linked claims {}", _md(row['claims'])))
        lines.append("")
        for side, title in (("baseline", msg("Baseline")), ("current", msg("Current"))):
            scope = row[side + "_scope"]
            ref = item[side + "_ref"]
            if not ref:
                lines.append(msg("- {} has no matching record", title))
                continue
            version = row[side + "_selection"]
            ptr = row.get(side + "_pointer")
            entry = msg("- {} · {} · `{}`", title, _md(version), scope)
            if ptr:
                entry += " " + _md(ptr)
            if scope == "source":
                entry += " · " + _md("sources/" + ref["source_sha256"] + ".bin")
            if not private and ref.get("pointer", "").startswith("/clinvar_variants/rows/"):
                clinical = at(record(side, ref["record"]), ref["pointer"])
                entry += (f" · VariationID {_md(clinical['variation_id'])} · AlleleID {_md(clinical.get('allele_id'))}"
                          f" · {_md(clinical.get('clnsig_raw'))} · {_md(clinical.get('review_status'))}")
            lines.append(entry)
    return "\n".join(lines) + "\n"


def _scope(snapshot, spec, private):
    if private:
        return msg("Restricted project")
    counts = Counter(r["kind"] for r in json.loads(snapshot.read("evidence.json")[1])["records"] if r["kind"] != "releases")
    scope = msg(" · ").join(f"{k} × {v}" for k, v in sorted(counts.items()))
    return f"{_md(spec.get('name'))} · {_md(spec.get('assembly'))} · {scope}"


def _readme(report, snapshots, specs, queue, coverage, affected, groups, record):
    private = report["contains_sample_data"]
    counts = report["summary"]["by_status"]
    tasks = defaultdict(list)
    for row in queue:
        tasks[row["task"]].append(row)
    gaps = Counter(row["coverage"] for row in coverage)
    claims = len({row["claim"] for row in affected})
    total = len(specs["baseline"].get("claims", []))
    impact = msg("{}/{} baseline claims need attention", claims, total) if total else msg("No claims declared at baseline")
    lines = [msg("# Evidence review"), "", msg("**{} review tasks** · {} material changes · {} new gaps · {}", len(tasks), len(queue), gaps['lost'], impact), "", _sensitivity(private), "",
             msg("## Review priorities"), ""]
    if tasks:
        lines += [msg("| Task | Entity | Field change (baseline → current) | Reason for review |"), "| --- | --- | --- | --- |"]
        for group in list(tasks.values())[:10]:
            first = group[0]
            changes = msg(", ").join(_change_label(r, record) for r in group[:3])
            if len(group) > 3:
                changes += msg(" ({} total)", len(group))
            entities = dict.fromkeys(f"[{_md(r['entity'])}](by-entity/{r['entity_id']}.md)" for r in group)
            lines.append(f"| {_md(first['task'])} | {msg(' · ').join(entities)} | {changes} | {first['status']} |")
        if len(tasks) > 10:
            lines += ["", msg("Showing the first 10 tasks. See the remaining {} in the [full queue](queue.tsv).", len(tasks)-10)]
    else:
        lines += [msg("No material changes observed. Check missing evidence and unresolved claims.")]
    if gaps["lost"]:
        lines += ["", msg("### Newly lost coverage"), ""]
        for row in coverage[:min(5, gaps["lost"])]:
            lines.append(f"- [{_md(row['entity'])}](by-entity/{row['entity_id']}.md) · {_md(row['evidence'])}"
                         f" · `item {row['item']}`" + (msg(" · Blocks {}", _md(row['claims'])) if row["claims"] else ""))
    guidance = (msg("Review conflicts and retractions first, then withdrawals, merges, identity changes and "
                    "other material changes. A `task` may group several changes. A conflicting classification "
                    "requires the underlying records and context before drawing conclusions about pathogenicity."))
    if any(i["evidence"].startswith("spatial.") for i in report["items"]):
        spatial = (msg("Check the section, coordinate frame and reference versions before the mask, coverage "
                       "and region labels. Entity pages link both maps and tables. The regional summary gives "
                       "the annotated positive-depth spot count and a table digest prefix."))
        guidance = spatial if all(i["entity"]["type"] == "spatial" for i in report["items"]) else guidance + spatial
    if any(i["evidence"].startswith("rna.") for i in report["items"]):
        rna = (msg("Check donor pairing, cell coverage and annotations before differential results, testable "
                   "genes and pathway membership. Pathways with identical names can contain different genes. "
                   "Direction describes the selected genes only."))
        guidance = rna if all(i["entity"]["type"] == "transcriptome" for i in report["items"]) else guidance + rna
    lines += ["", guidance, "",
              msg("## Comparability and claims"), "",
              msg("- [Change queue](queue.tsv) lists material changes by field. There are also {} background "
                  "changes, {} version-only changes and {} unchanged fields.", sum(counts[k] for k in PRIORITY)-len(queue), counts['VERSION_ONLY'], counts['UNCHANGED']),
              msg("- [Coverage](coverage.tsv) lists {} incomparable items. Lost {}, missing in both {}, gained "
                  "{}, otherwise incomparable {}. Shared gaps still prevent automatic reuse.", len(coverage), gaps['lost'], gaps['missing_both'], gaps['gained'], gaps['incomparable']),
              msg("- [Affected claims](affected-claims.tsv) ") + (msg("lists dependencies, actions and reasons for {} claims.", claims) if total
                                                else msg(
                                                         "cannot establish impact because no baseline claims "
                                                         "were declared.")),
              msg("- [Entity index](by-entity/index.tsv) links {} pages. The [full "
                  "comparison](../diff/drift.json) includes {} items, including unchanged and version-only "
                  "evidence.", len(groups), len(report['items'])), "",
              msg("## Projects and versions"), "", msg("| Side | Project and scope | Snapshot ID |"), "| --- | --- | --- |"]
    for side, title in (("baseline", msg("Baseline")), ("current", msg("Current"))):
        snap = snapshots[side]
        lines.append(f"| [{title}](../snapshots/{side}/evidence.json) | {_scope(snap, specs[side], private)} | `{snap.id}` |")
    if not private:
        datasets = {s: (snap.manifest.get("release_lock") or {}).get("datasets", {}) for s, snap in snapshots.items()}
        names = sorted(set(datasets["baseline"]) | set(datasets["current"]))
        if names:
            lines += ["", msg("| Local dataset | Baseline release | Current release |"), "| --- | --- | --- |"]
            for name in names:
                lines.append("| " + _md(name) + " | " + " | ".join(_md(_version(datasets[s].get(name))) for s in SIDES) + " |")
    equality = {True: msg("identical"), False: msg("different"), None: msg("undetermined")}
    lines += ["", msg("Archive {}, observed evidence {}, execution conditions {}. See the queue and [drift "
                      "report](../diff/report.md) for field-level versions.", equality[report['archive_equal']], equality[report['evidence_equal']], equality[report['execution_equal']]), "",
              msg("Comparison rules `{}` · `{}`", report['rules']['version'], report['rules']['sha256']), "",
              msg("## Trace changes to source records"), "",
              msg("Run these commands from the workspace root. Each `item` is the zero-based index in the full "
                  "comparison’s `items` array and remains stable after sorting."), "",
              "~~~bash", "head -n 11 review/queue.tsv | cut -f1-8",
              r"""awk -F '\t' 'NR==1 || $2=="lost"' review/coverage.tsv | cut -f1-8""",
              'cat review/by-entity/index.tsv', "~~~", "",
              msg("Open `detail` for the entity. Resolve `baseline_record` and `current_record` under "
                  "`snapshots/baseline/` and `snapshots/current/`. Verify snapshot IDs and record SHA-256 "
                  "before following each JSON Pointer. A `field` points to a value. A `row` or `record` "
                  "provides context. A `source` locates the archived extraction. Review `missing` and "
                  "`ambiguous` manually. Locate restricted records by digest locally. Counts scoped to "
                  "`selection` cover only the input set. A zero cannot establish absence across the full "
                  "release."), ""]
    example = next((r for r in queue if r["baseline_scope"] == r["current_scope"] == "field"), None)
    if example:
        lines += [msg("This example uses the first queued entry with values on both sides."), "", "~~~bash", f"item={example['item']}",
                  r"""jq --argjson i "$item" '.items[$i]' diff/drift.json"""]
        if not private:
            for side in SIDES:
                path = example[side + "_record"]
                parts = example[side + "_pointer"].split("/")[1:]
                selector = [int(k) if k.isdecimal() else k.replace("~1", "/").replace("~0", "~") for k in parts]
                jq = shlex.quote("getpath(" + json.dumps(selector) + ")")
                lines += ["file=" + shlex.quote(f"snapshots/{side}/{path}"),
                          f"""printf '%s  %s\\n' '{example[side + "_sha256"]}' "$file" | sha256sum -c - &&""",
                          f'  jq {jq} "$file"']
        lines += ["~~~", "", msg("To cite the baseline value, register the citation explicitly. Store read sets "
                                 "in a private directory outside this workspace."), "",
                  "~~~bash", f"item={example['item']}",
                  'reads=$(mktemp -d)/reads.json',
                  'biomount evidence read --workspace . --side baseline --item "$item" --read-set "$reads"',
                  'biomount evidence cite --workspace . --side baseline --item "$item" --read-set "$reads" --claim example',
                  'biomount evidence verify-reads --workspace . --side baseline --read-set "$reads"', "~~~", ""]
    lines += [msg("Browsing files does not register citations. Keep a separate read set for each snapshot. "
                  "Evidence delivery cannot establish support for a conclusion. Before use, run `biomount "
                  "workspace verify . --expect ID --replay` with a trusted workspace ID.")]
    return "\n".join(lines) + "\n"


def views(report, snapshots, *, replay_files=None):
    """Render all human views without a live catalog, network request or machine-specific path."""
    private = report["contains_sample_data"]
    items = report["items"]
    specs = {side: json.loads(s.read("project.json")[1]) for side, s in snapshots.items()}
    groups = entity_groups(report)
    keys = {i: key for key, indices in groups.items() for i in indices}
    claims = specs["baseline"].get("claims", [])
    affected = list(_claim_rows(report, snapshots["baseline"], claims, keys))
    links = defaultdict(set)
    for entry in affected:
        if "item" in entry:
            links[entry["item"]].add(entry["claim"])

    @lru_cache(maxsize=8)
    def record(side, path):
        return json.loads(snapshots[side].read(path)[1])

    rows = {i: _row(i, item, keys[i], private, links[i], snapshots, record)
            for i, item in enumerate(items) if _queued(item) or item["status"] == "NOT_COMPARABLE"}
    queue = sorted((r for r in rows.values() if r["status"] in PRIORITY),
                   key=lambda r: (PRIORITY.index(r["status"]), r["entity"], r["task"], r["item"]))
    coverage = sorted((r for r in rows.values() if "coverage" in r),
                      key=lambda r: (COVERAGE.index(r["coverage"]), r["entity"], r["item"]))
    yield HOME, MD, _readme(report, snapshots, specs, queue, coverage, affected, groups, record).encode()
    refs = [s + "_" + k for s in SIDES for k in REFS] + ["count_scope"]
    yield "review/queue.tsv", TSV, _tsv(HEAD + refs, queue)
    yield "review/coverage.tsv", TSV, _tsv(["item", "coverage", "reason", *HEAD[1:], *refs], coverage)
    yield "review/affected-claims.tsv", TSV, _tsv(CLAIM_FIELDS, affected)
    index = []
    for key, indices in sorted(groups.items()):
        entity = items[indices[0]]["entity"]
        index.append({"entity_id": key, "entity": key if private else entity["label"], "type": entity["type"],
                      "stable_id": key if private else _stable_key(entity), "detail": page_path(key),
                      "queued": sum(_queued(items[i]) for i in indices),
                      "not_comparable": sum(items[i]["status"] == "NOT_COMPARABLE" for i in indices),
                      "contains_sample_data": private})
        path = page_path(key)
        args = key, indices, items, rows, private, record, snapshots
        body = _page(*args).encode()
        # Signed workspaces predate the explicit language labels on original sources.
        # Rebuild the old links only for replay. The caller still compares every byte.
        if (replay_files and path in replay_files and not private and entity["type"] in ("transcriptome", "spatial")
                and digest(body) != replay_files[path]["sha256"]):
            body = _page(*args, legacy_links=True).encode()
        yield path, MD, body
    yield INDEX, TSV, _tsv(["entity_id", "entity", "type", "stable_id", "detail", "queued",
                            "not_comparable", "contains_sample_data"], index)
