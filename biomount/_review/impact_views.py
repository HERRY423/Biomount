"""Read-only drill-downs generated from the sealed plan, observed files and exact release locks."""

from collections import defaultdict
import json
import re

from . import review
from .config import msg
from .projects import WINDOWS_DEVICES, json_bytes
from .snapshots import digest

INDEX = ["kind", "label", "step", "action", "detail"]
TRACKING = ["study", "mode", "status", "accepted", "selected", "active", "members", "issues", "changes",
            "statistics", "attempted_issues", "mapping_issues"]
ISSUES = ["scope", "item", "reason"]
MEMBERS = ["comparison", "pathway", "gene_id", "change", "before", "after"]
STATS = ["against", "method", "family", "comparison", "cell_type", "other_cell_type", "pathway", "change",
         "before_status", "after_status", "before_direction", "after_direction", "before_p", "after_p",
         "before_q", "after_q", "fields"]
FIXED = {"review/index.tsv", "review/tracking.tsv", "review/unresolved.tsv"}
PAGES = re.compile(r"review/by-(claim|output)/[a-zA-Z0-9_.-]{1,128}\.md|"
                   r"derivations/[a-z0-9-]{1,96}/(?:membership|statistics)\.diff\.tsv|"
                   r"sources/[a-z0-9-]{1,96}/(?:ensembl-map|reactome|go-annotations)/(?:manifest|attempted)\.json")


def _slug(label, used):
    slug = label.replace("/", "-").replace(":", "-")
    if (len(slug) > 110 or slug.partition(".")[0].upper() in WINDOWS_DEVICES or slug.casefold() in used
            or not re.fullmatch("[a-zA-Z0-9][a-zA-Z0-9_.-]*", slug)):
        slug = "item-" + digest(label.encode())
    if slug.casefold() in used:
        raise ValueError("colliding impact page identifiers")
    used.add(slug.casefold())
    return slug


def _members(snapshot, base):
    from .rna_tools import _rows
    rows = defaultdict(set)
    if base + "members.tsv" in snapshot.files:
        for r in _rows(snapshot.read(base + "members.tsv")[1].decode()):
            if r["status"] == "included":
                rows[r["pathway"], r["gene_ids"]].add((r["source"], r["accession"], r["evidence"], r["qualifier"]))
    return rows


def _diff(base, baseline, previous, current):
    after = _members(current, base)
    for scope, snap in (("baseline", baseline), ("previous", previous)):
        before = _members(snap, base)
        for key in sorted(before.keys() | after.keys()):
            if before[key] != after[key]:
                yield dict(comparison=scope, pathway=key[0], gene_id=key[1],
                           change="added" if not before[key] else "removed" if not after[key] else "evidence",
                           before=sorted(before[key]), after=sorted(after[key]))


def _tests(snap, path, keys):
    from .rna_tools import _rows
    rows = {}
    if path in snap.files:
        for r in _rows(snap.read(path)[1].decode()):
            key = tuple(r[k] for k in keys)
            if key in rows:
                raise ValueError("ambiguous key in pathway statistics")
            rows[key] = r
    return rows


def _statistics(base, baseline, previous, current):
    """Show observed table changes without treating a numerical difference as a scientific verdict."""
    from .row_evidence import TABLES
    for method in ("enrichment", "gsea", "interaction_gsea"):
        name, _, keys = TABLES["rna." + method]
        path = base + name
        after = None
        for scope, snap in (("baseline", baseline), ("previous", previous)):
            if snap.files.get(path, {}).get("sha256") == current.files.get(path, {}).get("sha256"):
                continue
            if after is None:
                after = _tests(current, path, keys)
            before = _tests(snap, path, keys)
            for key in sorted(before.keys() | after.keys()):
                a, b = before.get(key, {}), after.get(key, {})
                if a == b:
                    continue
                fields = sorted(k for k in a.keys() | b.keys() if a.get(k) != b.get(k))
                change = ("added" if not a else "removed" if not b else "coverage" if "status" in fields
                          else "adjusted_q_only" if fields == ["q_value"] else "raw_p" if "p_value" in fields
                          else "result")
                row = b or a
                yield dict(against=scope, method=method,
                           family="all_pairs" if method == "interaction_gsea" else "within_cell_type",
                           comparison=row.get("comparison"), cell_type=row["cell_type"],
                           other_cell_type=row.get("other_cell_type"), pathway=row["pathway"], change=change,
                           before_status=a.get("status"), after_status=b.get("status"),
                           before_direction=a.get("direction"), after_direction=b.get("direction"),
                           before_p=a.get("p_value"), after_p=b.get("p_value"), before_q=a.get("q_value"),
                           after_q=b.get("q_value"), fields=fields)


def _tracking(baseline, previous, current, files, issues, private):
    from .local.pathways import tracking
    for i, study in enumerate(sorted(json.loads(baseline.read("project.json")[1]).get("transcriptomes", ())), 1):
        base = "transcriptome/" + study + "/"
        label = f"study-{i}" if private else study
        r = json.loads(current.read(base + "record.json")[1])
        if "gene_sets" not in r:
            if "gene_sets" in json.loads(baseline.read(base + "record.json")[1]):
                issues.append({"scope": label, "reason": "pathway projection unavailable"})
                yield dict(study=label, status="unavailable")
            continue
        status = tracking(r, current.manifest["release_lock"]["datasets"])
        statistics = None
        if not private and status not in ("blocked", "pending"):
            statistics = f"derivations/{study}/statistics.diff.tsv"
            files[statistics] = review._tsv(STATS, _statistics(base, baseline, previous, current))
        if "derivation" not in r:
            issues.append({"scope": label, "reason": "manual GMT, upstream releases untracked"})
            yield dict(study=label, mode="manual", status="untracked", statistics=statistics)
            continue
        d = r["derivation"]
        recipe = d["recipe"]
        params = recipe["parameters"]
        selected = params["releases"]
        active = {k: current.manifest["release_lock"]["datasets"].get(k, {}).get("release") for k in selected}
        rejected = sum(recipe["annotation_counts"].get(k, 0) for k in ("unmapped", "ambiguous"))
        if status == "blocked":
            issues.append({"scope": label, "reason": "pathway update blocked" if private else d["reason"]})
        if status == "pending":
            issues.append({"scope": label, "reason": "tracked pathway source update pending"})
        if rejected:
            issues.append({"scope": label, "reason": "unmapped or ambiguous annotations explicitly excluded"})
        if private:
            yield dict(study=label, mode=params["mode"], status=status)
            continue
        for name, source in recipe["sources"].items():
            files[f"sources/{study}/{name}/manifest.json"] = json_bytes(source)
        for name, source in d.get("attempted_sources", {}).items():
            files[f"sources/{study}/{name}/attempted.json"] = json_bytes(source)
        changes = None
        if status not in ("blocked", "pending"):
            changes = f"derivations/{study}/membership.diff.tsv"
            files[changes] = review._tsv(MEMBERS, _diff(base, baseline, previous, current))
        problem = "workspace/snapshots/current/" + base + "mapping-issues.tsv" if "mapping_issues" in d else None
        yield dict(study=label, mode=params["mode"], status=status, selected=selected, active=active,
                   accepted=d.get("accepted", selected), members=recipe["members"], issues=rejected, changes=changes,
                   statistics=statistics, attempted_issues=d.get("mapping_issues"), mapping_issues=problem)


def _detail(row, plan, steps, private, tracked):
    md = review._md
    step = row["step"]
    lines = [f'## {md(step)} · {md(row["action"])}', "",
             msg("Transition {} · Originating steps {}", md(row["transition"]), md(row.get("roots", []))), ""]
    if "integrity" in row:
        lines += [msg("File integrity {} · Related claims {}", md(row["integrity"]), md(row["claims"])), "",
                  msg("Registered digest {} · Observed digest {}", md(row["baseline_sha256"]), md(row["observed_sha256"])), ""]
    elif row.get("outputs"):
        lines += [msg("Related outputs {}", md(row["outputs"], 600)), ""]
    if row.get("items"):
        lines += [msg("See items {} in the [evidence queue](../../workspace/review/queue.tsv).", md(row["items"])), ""]
    if not plan or step not in steps:
        return lines
    linked = set()
    for origin in dict.fromkeys([step, *row.get("roots", [])]):
        detail = steps[origin]
        if detail["reasons"]:
            lines += [msg("Reasons for step {} · {}", md(origin), md(detail["reasons"], 400)), ""]
        for dep in plan["steps"][origin]["evidence"]:
            path = dep.get("baseline_record", "")
            if not private and path and path.startswith("transcriptome/") and path not in linked:
                linked.add(path)
                study = path.split("/")[1]
                for entry in tracked:
                    if entry["study"] != study:
                        continue
                    labels = (("changes", msg("Membership changes")),
                              ("statistics", msg("Changes in raw and adjusted statistics")),
                              ("mapping_issues", msg("Mapping issues")))
                    refs = [f'[{label}](../../{entry[key]})' for key, label in labels if entry.get(key)]
                    if entry.get("selected"):
                        refs.append(msg("[Derivation rules](../../workspace/snapshots/current/transcriptome/{}/recipe.json)", study))
                    if refs:
                        lines += [" · ".join(refs), ""]
            if not dep.get("selector"):
                continue
            selector = dep["selector"]
            lines += [f'### {md(dep["field"])} · {md(selector.get("column") or "row")}', ""]
            if private:
                lines += [msg("View sample row keys and values only in the restricted snapshot."), ""]
                continue
            before = dep["baseline_record"].rpartition("/")[0] + "/" + dep["baseline_evidence"]["table"]
            after = dep["current_record"].rpartition("/")[0] + "/" + dep["current_evidence"]["table"]
            lines += [msg("Row key {}", md(selector["row"], 600)), "",
                      msg("[Baseline](../../workspace/snapshots/baseline/{}) {} → "
                          "[Candidate](../../workspace/snapshots/current/{}) {}",
                          before, md(dep["before"], 1000), after, md(dep["after"], 1000)), ""]
            if "predicate" in dep:
                lines += [msg("Registered condition {} · Passed {} → {}", md(dep["predicate"]),
                              md(dep["baseline_pass"]), md(dep["current_pass"])), ""]
            if dep["family_changed"]:
                a, b = dep["baseline_evidence"]["family_size"], dep["current_evidence"]["family_size"]
                size = msg("the test count stayed at {}", a) if a == b else msg("the test count changed from {} to {}", a, b)
                lines += [msg("The adjustment family or its raw p-values changed and {}.", size), ""]
            lines += [msg("Reason · {}", md(dep["reason"])), ""]
    return lines


def render(baseline, previous, current, plan, steps, bindings, claims, artifacts, report):
    private = report["contains_sample_data"]
    files, index, issues = {}, [], []
    tracked = list(_tracking(baseline, previous, current, files, issues, private))
    files["review/tracking.tsv"] = review._tsv(TRACKING, tracked)
    for i, item in enumerate(report["items"]):
        if item["status"] == "NOT_COMPARABLE":
            issues.append({"scope": item["evidence"], "item": i, "reason": item.get("reason", "not comparable")})
    for key, row in steps.items():
        if row["action"] == "review":
            issues.append({"scope": key, "reason": row["reasons"] or "parent requires review"})
    files["review/unresolved.tsv"] = review._tsv(ISSUES, issues)
    statements = {}
    if not private:
        statements = {c["id"]: c.get("text") for c in json.loads(baseline.read("project.json")[1]).get("claims", [])}
        for binding in bindings.values():
            statements.update(binding.get("claim_text", {}))
    pages = {}
    for kind, entries in (("claim", claims), ("output", artifacts)):
        used = set()
        pages[kind] = {label: f"by-{kind}/{_slug(label, used)}.md" for label in sorted({r[kind] for r in entries})}
    for kind, entries in (("claim", claims), ("output", artifacts)):
        grouped = defaultdict(list)
        for row in entries:
            grouped[row[kind]].append(row)
        for label, rows in sorted(grouped.items()):
            page = "review/" + pages[kind][label]
            heading = msg("Study claim") if kind == "claim" else msg("Computed output")
            lines = [f'# {heading} · {review._md(label, 400)}', "",
                     msg("[Release tracking](../tracking.tsv) · [Unresolved items](../unresolved.tsv) · [Event overview](../../README.md)"), ""]
            if kind == "claim" and statements.get(label):
                lines += [review._md(statements[label], 2000), ""]
            other = "output" if kind == "claim" else "claim"
            links = sorted({key for r in rows for key in r.get(other + "s", []) if key in pages[other]})
            if links:
                lines += [(msg("Related outputs") if kind == "claim" else msg("Related claims")) + " · " +
                          " · ".join(f"[{review._md(key, 400)}](../{pages[other][key]})" for key in links), ""]
            for row in rows:
                lines += _detail(row, plan, steps, private, tracked)
                index.append(dict(kind=kind, label=label, action=row["action"], step=row["step"], detail=page))
            files[page] = "\n".join(lines).encode()
    files["review/index.tsv"] = review._tsv(INDEX, index)
    return files, {"unresolved": len(issues), "tracking": {r["study"]: r["status"] for r in tracked}}
