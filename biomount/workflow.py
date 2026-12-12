"""Select reanalysis steps from verified evidence and propagate their dependencies."""

import argparse
import json
import re
from collections import defaultdict
from graphlib import CycleError, TopologicalSorter
from pathlib import Path

from . import execution, row_evidence
from .discovery import at
from .observations import ROW_COLUMNS, ROW_PREFIXES, SPATIAL_FIELDS, row_selection
from .projects import WINDOWS_DEVICES, json_bytes
from .readset import ReadSet, claim_id
from .recheck import _safe_output
from .snapshots import digest, safe_path
from .storage import atomic_json
from .workspace import Workspace

DEPENDENCIES = "biomount.dependencies.v1"
PLAN = "biomount.workflow-plan.v1"
ACTIONS = ("reuse", "rerun", "review")


def _step_id(name):
    if not isinstance(name, str) or not re.fullmatch(r"[a-z][a-z0-9-]{0,63}", name) or name.upper() in WINDOWS_DEVICES:
        raise ValueError("step IDs must be lowercase portable slugs")
    return name


def declared_claims(spec):
    """Return both explicit conclusions and claim-based inputs, after schema validation."""
    return _declarations(spec)[1]


def _table(spec):
    return _declarations(spec)[0]


def _declarations(spec):
    if not isinstance(spec, dict) or set(spec) != {"format", "steps"} or spec["format"] != DEPENDENCIES or not isinstance(spec["steps"], list):
        raise ValueError(f"expected {DEPENDENCIES}")
    table, declared, illustrated = {}, set(), set()
    for step in spec["steps"]:
        if not isinstance(step, dict) or set(step) - {"id", "depends", "after", "claims", "outputs", "claim_text", "illustrates"}:
            raise ValueError("invalid workflow step")
        for key in ("claims", "outputs", "illustrates"):
            values = step.get(key, [])
            if (not isinstance(values, list) or not all(isinstance(v, str) and v for v in values)
                    or len(set(values)) != len(values)):
                raise ValueError("expected unique claims and output paths")
        for claim in step.get("claims", []):
            declared.add(claim_id(claim))
        if step.get("illustrates") and not step.get("outputs"):
            raise ValueError("illustrates requires a declared output")
        illustrated.update(claim_id(key) for key in step.get("illustrates", []))
        statements = step.get("claim_text", {})
        if (not isinstance(statements, dict) or statements.keys() - set(step.get("claims", []))
                or any(not isinstance(s, str) or not s.strip() or len(s) > 2000 for s in statements.values())):
            raise ValueError("claim_text requires short statements keyed by declared claims")
        name = _step_id(step.get("id"))
        deps, after = step.get("depends", []), step.get("after", [])
        if name in table or not isinstance(deps, list) or not isinstance(after, list) or not (deps or after):
            raise ValueError(f"invalid or duplicate dependencies for step {name}")
        if len({_step_id(x) for x in after}) != len(after):
            raise ValueError(f"invalid or duplicate dependencies for step {name}")
        table[name] = deps, after
        declared.update(claim_id(d["claim"]) for d in deps if isinstance(d, dict) and "claim" in d)
    if illustrated - declared:
        raise ValueError("illustrates refers to an undeclared workflow claim")
    if not table or any(parent not in table for _, after in table.values() for parent in after):
        raise ValueError("workflow is empty or refers to an unknown parent step")
    return table, declared


def pointer_pair(before, after, pointer):
    """An array offset can only track the same annotated row across versions."""
    keys = ("variation_id", "transcript_id", "vrs_id", "pmid", "accession", "id")
    at(before, pointer)  # validate the full RFC 6901 pointer, including its leading slash
    for token in pointer.split("/")[1:]:
        x, y = at(before, "/" + token), at(after, "/" + token)
        if isinstance(before, list) or isinstance(after, list):
            if not isinstance(before, list) or not isinstance(after, list):
                raise ValueError("changed array representation")
            if before != after:
                key = next((k for k in keys if isinstance(x, dict) and x.get(k) is not None), None)
                if not key or not isinstance(y, dict) or x[key] != y.get(key):
                    raise ValueError("array offset no longer identifies the same row")
        before, after = x, y
    return before, after


def _pathway(snapshot, path, record, field, cell, name):
    """Compare the named hypothesis, including adjusted q and the actual tested family inputs."""
    from .rna_tools import _rows, _typed
    base = path.rpartition("/")[0] + "/"
    kind = field[4:]
    group = record[kind]["groups"][cell]

    def table(key):
        filename = base + key + ".tsv"
        if filename not in snapshot.files:
            raise ValueError("missing RNA table")
        return _rows(snapshot.read(filename)[1].decode("utf-8"))
    members = next((r["member_ids"] for r in table("gene_sets") if r["pathway"] == name), None)
    rows = [_typed(r) for r in table(kind) if r["cell_type"] == cell and r["pathway"] == name]
    if (not members or len(rows) != (1 if kind == "gsea" else 2) or any(r["status"] != "tested" for r in rows)):
        raise ValueError("pathway unavailable or untested")
    if kind == "gsea":
        context = [record["gsea"]["settings"], group["ranks_sha256"]]
    else:
        context = [{k: v for k, v in record["selection"].items() if k != "selected_sha256"},
                   [(r["gene_id"], r["selected_direction"]) for r in table("background")
                    if r["cell_type"] == cell and r["eligible"] == "1"]]
    context.extend([record["mapping"], record["gene_sets"]["name"], record["differential"]["groups"][cell]["inputs_sha256"]])
    return {"members": members, "context_sha256": execution.digest(context),
            "rows": sorted(rows, key=lambda r: r["direction"] or "")}


RNA_GROUPS = ("rna.differential", "rna.enrichment", "rna.gsea", "rna.sensitivity")
PATHWAY_RESULTS = ("rna.gene_sets", "rna.gsea", "rna.enrichment", "rna.interaction_gsea")
GROUP_GAPS = ("RNA comparison coverage differs between groups", "different cell vocabulary or assignments")


def _local_scope(dep, pointer):
    if dep["field"] not in RNA_GROUPS:
        return False
    if isinstance(pointer, dict):
        return True
    return bool(pointer and re.fullmatch("/" + dep["field"][4:] + "/groups/[^/]+", pointer))


def _comparable(a, b, cell, field, left, right, path, now):
    """Never relax an assay, study, vocabulary, model or within-cell coverage guard."""
    if any(a.get(k) != b.get(k) for k in ("study_identity", "assay", "reference", "pipeline_version", "design")):
        return False
    if field in PATHWAY_RESULTS and any(r.get("derivation", {}).get("status") == "blocked" for r in (a, b)):
        return False
    for r in (a, b):
        for kind in {"differential", field[4:]}:
            group = r.get(kind, {}).get("groups", {}).get(cell, {})
            if not group.get("tested") or not group.get("inputs_sha256") or not group.get("results_sha256"):
                return False
    if a.get("cell_types") == b.get("cell_types"):
        return True
    from .rna_tools import _rows

    def selected(record, snapshot, filename):
        vocab = {k: v for k, v in record.get("cell_types", {}).items() if k != "assignments_sha256"}
        raw = snapshot.read(filename.rpartition("/")[0] + "/cells.tsv")[1]
        return vocab, sorted((r["barcode"], r["sample_id"]) for r in _rows(raw.decode()) if r["cell_type"] == cell)
    return selected(a, left, path) == selected(b, right, now)


class Selectors:
    """Resolve dependencies against one baseline, including delivered citations."""
    def __init__(self, baseline, reads, *, private=False):
        self.baseline = baseline
        self.reads = ReadSet(baseline, reads, private=private) if reads is not None else None
        self.readset = self.reads.verified() if self.reads else {}
        self.entities = defaultdict(list)
        for path, identity in self.baseline.manifest.get("entities", {}).items():
            for key, value in identity.items():
                if isinstance(value, str):
                    self.entities[key, value].append(path)

    def selectors(self, dep):
        if not isinstance(dep, dict) or set(dep) - {"record", "entity", "claim", "field", "stratum", "pointer",
                                                    "material_only", "value_only", "cell_type", "pathway",
                                                    "row", "column", "predicate"}:
            raise ValueError("invalid evidence dependency")
        keys = dep.keys() & {"record", "entity", "claim"}
        if len(keys) != 1 or not isinstance(dep.get("field"), str) or not dep["field"]:
            raise ValueError("dependency requires one record, entity or claim and a drift evidence field")
        if any(not isinstance(dep[k], str) for k in ("stratum", "pointer") if k in dep):
            raise ValueError("dependency stratum and JSON Pointer must be strings")
        keyed = dep.keys() & {"row", "column", "predicate"}
        if keyed and "claim" not in keys:
            dep = {**dep, "pointer": row_evidence.selection_for(dep)}
        if "row" in dep and "claim" in keys:
            raise ValueError("claim row keys come from delivered evidence")
        if "pathway" in dep and ("cell_type" not in dep or dep["field"] not in ("rna.gsea", "rna.enrichment")
                                 or not isinstance(dep["pathway"], str) or not dep["pathway"]):
            raise ValueError("pathway requires a cell type and an RNA pathway field")
        if "cell_type" in dep:
            if (not isinstance(dep["cell_type"], str) or not dep["cell_type"] or
                    dep["field"] not in ("rna.differential", "rna.enrichment", "rna.gsea", "rna.sensitivity") or
                    dep.keys() & {"pointer", "stratum", "claim", "material_only"}):
                raise ValueError("select a cell type on a single RNA result field and study")
            cell = dep["cell_type"].replace("~", "~0").replace("/", "~1")
            dep = {**dep, "pointer": "/" + dep["field"][4:] + "/groups/" + cell}
        if "material_only" in dep and not isinstance(dep["material_only"], bool):
            raise ValueError("material_only must be a boolean")
        if "value_only" in dep and (not isinstance(dep["value_only"], bool) or dep["field"] != "gnomad.af"
                                    or (dep["value_only"] and dep.get("material_only"))):
            raise ValueError("value_only is for raw gnomad.af without material_only")
        if "claim" in keys:
            if "pointer" in dep:
                raise ValueError("claim pointers come from the delivered evidence")
            claim = claim_id(dep["claim"])
            if not self.reads:
                raise ValueError("claim dependencies require a baseline --read-set")
            selections = []
            for k in self.readset["citations"].get(claim, ()):
                d = self.readset["reads"][k]["selection"]
                if "selector" in d:
                    item = d["path"], row_evidence.selection_for(dep, d["selector"])
                elif keyed:
                    raise ValueError("row dependency requires a delivered table citation")
                else:
                    item = d["path"], d["pointer"]
                if item not in selections:
                    selections.append(item)
            return selections
        if "entity" in keys:
            entity = dep["entity"]
            if (not isinstance(entity, dict) or len(entity) != 1 or not all(isinstance(v, str) and v for v in entity.values())
                    or not entity.keys() <= {"hgnc_id", "ensembl_gene_id", "vrs_id", "spdi", "accession", "pmid", "network", "section_id", "study_id"}):
                raise ValueError("entity dependency requires one stable identifier")
            paths = self.entities[next(iter(entity.items()))]
            return [(paths[0], dep.get("pointer"))] if len(paths) == 1 else []
        path = dep["record"]
        if not isinstance(path, str):
            raise ValueError("dependency record must be a path")
        return [(path, dep.get("pointer"))]


class Comparison(Selectors):
    def __init__(self, workspace, reads):
        self.report = workspace.verify(replay=True)
        baseline, self.current = (workspace.snapshots[k] for k in ("baseline", "current"))
        super().__init__(baseline, reads, private=self.report["contains_sample_data"])
        self.by_record = defaultdict(list)
        for i, row in enumerate(self.report["items"]):
            if row["baseline_ref"]:
                self.by_record[row["baseline_ref"]["record"]].append(i)

    def assess(self, dep, path, pointer):
        result = {"field": dep["field"], "action": "review", "items": []}
        path = self.baseline.evidence_path(path)
        if path is None:
            return {**result, "reason": "baseline evidence unavailable"}
        sha = self.baseline.files[path]["sha256"]
        private = self.report["contains_sample_data"]
        entry = "sha256:" + sha if private else path
        result["baseline_record"] = entry
        if private and self.baseline.evidence_path(entry) != path:
            return {**result, "reason": "ambiguous private record identity"}
        items = self.report["items"]
        chosen = pointer if isinstance(pointer, dict) else None
        scoped = _local_scope(dep, pointer)
        if chosen:
            pointer = None
        stratum = dep.get("stratum")
        if pointer is not None and dep["field"] == "gnomad.af":
            match = re.fullmatch(r"/population_frequency/(exome|genome|combined)/af", pointer)
            if not match:
                raise ValueError("frequency pointer must select a population AF")
            selected = "joint" if match[1] == "combined" else match[1]
            if stratum is not None and stratum != selected:
                raise ValueError("frequency pointer and stratum differ")
            stratum = selected
        indices = [i for i in self.by_record[entry] if items[i]["evidence"] == dep["field"]
                   and (stratum is None or items[i].get("stratum") == stratum)]
        select_row = pointer is not None and dep["field"] in ROW_COLUMNS
        if select_row:
            column = ROW_COLUMNS[dep["field"]]
            indices = [i for i in indices if items[i]["baseline_ref"].get("pointer") and
                       pointer in (items[i]["baseline_ref"]["pointer"], items[i]["baseline_ref"]["pointer"] + "/" + column)]
            if len(indices) != 1:
                return {**result, "reason": "no unique row and field for the cited pointer"}
        elif pointer is not None and (pointer.startswith(ROW_PREFIXES) or len(indices) > 1):
            return {**result, "reason": "pointer does not identify a unique comparison field"}
        result["items"] = indices
        if not indices:
            return {**result, "reason": "field or comparable record unavailable"}
        rows = [self.report["items"][i] for i in indices]
        guards = []
        if not select_row and dep["field"].startswith("clinvar.") and dep["field"] != "clinvar.membership":
            guards = [i for i in self.by_record[entry] if self.report["items"][i]["evidence"] == "clinvar.membership"
                      and self.report["items"][i]["status"] not in ("UNCHANGED", "VERSION_ONLY")]
            if guards:
                result["membership_items"] = guards
            if any(self.report["items"][i]["status"] == "NOT_COMPARABLE" for i in guards):
                return {**result, "reason": "ClinVar record membership is not comparable"}
        if any(row["current_ref"] is None or (row["status"] == "NOT_COMPARABLE"
               and not (scoped and row.get("reason") in GROUP_GAPS)) for row in rows):
            return {**result, "reason": "evidence requires manual review"}
        if dep["field"] == "gnomad.af" and not dep.get("value_only"):
            strata = {row.get("stratum") for row in rows}
            context = [i for i in self.by_record[entry] if items[i]["evidence"] == "gnomad.af.context"
                       and items[i].get("stratum") in strata]
            result["context_items"] = context
            if len(context) != len(strata) or any(items[i]["status"] == "NOT_COMPARABLE" for i in context):
                return {**result, "reason": "frequency quality or rule context unavailable"}
            guards = [i for i in context if items[i]["status"] not in ("UNCHANGED", "VERSION_ONLY")]
        refs = {row["current_ref"]["record"] for row in rows}
        if len(refs) != 1:
            return {**result, "reason": "ambiguous current evidence"}
        ref = refs.pop()
        now = self.current.evidence_path(ref)
        if now is None:
            return {**result, "reason": "current evidence unavailable"}
        result["current_record"] = ref
        if dep["field"] in PATHWAY_RESULTS:
            from .local import PATHWAY_DATASETS
            versions = [s.manifest.get("release_lock", {}).get("datasets", {}) for s in (self.baseline, self.current)]
            if any(versions[0].get(k) != versions[1].get(k) for k in PATHWAY_DATASETS):
                before, after = json.loads(self.baseline.read(path)[1]), json.loads(self.current.read(now)[1])
                if not after.get("derivation") and before["input_sha256"].get("gmt") == after["input_sha256"].get("gmt"):
                    return {**result, "reason": "manual GMT, changed upstream release is untracked"}
        changed = any(row["status"] not in ("UNCHANGED", "VERSION_ONLY") and
                      (not dep.get("material_only") or row["material"]) for row in rows)
        changed |= any(dep["field"] == "gnomad.af" or not dep.get("material_only") or items[i]["material"] for i in guards)
        if chosen or scoped:
            try:
                before, after = json.loads(self.baseline.read(path)[1]), json.loads(self.current.read(now)[1])
                if chosen:
                    old = row_evidence.resolve(self.baseline, path, before, chosen)
                    new = row_evidence.resolve(self.current, now, after, chosen)
                if scoped:
                    cell = (old["identity"]["cell_type"] if chosen else
                            pointer.split("/")[-1].replace("~1", "/").replace("~0", "~"))
                    if not _comparable(before, after, cell, dep["field"], self.baseline, self.current, path, now):
                        return {**result, "reason": "cell type lacks comparable tested results"}
                    result["scope"] = "cell_type"
                if chosen:
                    return row_evidence.assess(result, old, new, chosen, dep.get("predicate"), private)
            except (ValueError, KeyError, TypeError):
                return {**result, "reason": "selected row, context or test coverage unavailable"}
        if pointer is not None:
            if path.startswith("transcriptome/"):
                if not pointer.startswith("/") or dep["field"] != "rna." + pointer.split("/")[1]:
                    raise ValueError("RNA pointer and comparison field must describe the same observation")
            if path.startswith("spatial/") and pointer:
                top = pointer.split("/")[1] if pointer.startswith("/") else None
                expected = SPATIAL_FIELDS.get(top)
                if top == "gene_stats":
                    expected = "expression"
                if pointer == "/regions/vocabulary" or pointer.startswith("/regions/vocabulary/"):
                    expected = "region_vocabulary"
                if dep["field"] != "spatial." + (expected or ""):
                    raise ValueError("spatial pointer and comparison field must describe the same observation")
            try:
                before, after = json.loads(self.baseline.read(path)[1]), json.loads(self.current.read(now)[1])
                if select_row:
                    left, baseline_pointer, old = row_selection(rows[0], "baseline", before)
                    right, current_pointer, new = row_selection(rows[0], "current", after)
                    if left != right:
                        return {**result, "reason": "cited row identity changed"}
                    result["baseline_pointer"] = baseline_pointer
                    result["pointer"] = current_pointer
                else:
                    old, new = pointer_pair(before, after, pointer)
                    if (dep["field"] in ("rna.differential", "rna.enrichment", "rna.gsea", "rna.sensitivity")
                            and re.fullmatch(r"/[^/]+/groups/[^/]+", pointer)):
                        if any(not isinstance(g, dict) or not g.get("tested") or not g.get("inputs_sha256")
                               or not g.get("results_sha256") for g in (old, new)):
                            return {**result, "reason": "cell type lacks comparable tested results"}
                        if "pathway" in dep:
                            args = (dep["field"], dep["cell_type"], dep["pathway"])
                            old = _pathway(self.baseline, path, before, *args)
                            new = _pathway(self.current, now, after, *args)
                            if not private:
                                result.update(cell_type=dep["cell_type"], pathway=dep["pathway"])
                        changed = old != new
                        result["selection_sha256"] = execution.digest(new)
                    if pointer.startswith("/gene_stats/") and (old is None or new is None):
                        return {**result, "reason": "selected spatial statistic is undefined"}
                    if not private:
                        result["pointer"] = pointer
            except ValueError:
                return {**result, "reason": "selected JSON Pointer or row identity is unavailable"}
            if not dep.get("material_only"):
                changed |= old != new
        return {**result, "action": "rerun" if changed else "reuse"}


def execution_groups(steps):
    """Topologically ordered connected components of steps selected for rerun."""
    edges = {s: set() for s, step in steps.items() if step["action"] == "rerun"}
    for name in edges:
        for parent in steps[name]["after"]:
            if parent in edges:
                edges[parent].add(name)
                edges[name].add(parent)
    component = {}
    for name in edges:
        if name not in component:
            todo = [name]
            while todo:
                node = todo.pop()
                if node not in component:
                    component[node] = name
                    todo.extend(edges[node])
    groups = defaultdict(list)
    for name in edges:
        groups[component[name]].append(name)
    return list(groups.values())


def step_order(table):
    try:
        return list(TopologicalSorter({k: table[k][1] for k in sorted(table)}).static_order())
    except CycleError as exc:
        raise ValueError("workflow dependencies contain a cycle") from exc


def plan(workspace, spec, reads=None):
    table = _table(spec)
    order = step_order(table)
    comparison = Comparison(workspace, reads)
    steps, citations = {}, {}
    for name in order:
        deps, after = table[name]
        reasons = []
        for dep in deps:
            selections = comparison.selectors(dep)
            if "claim" in dep:
                citations[dep["claim"]] = comparison.readset["citations"].get(dep["claim"], [])
            if not selections:
                reasons.append({"action": "review", "reason": "no unique baseline entity or delivered citation", "items": []})
            reasons.extend(comparison.assess(dep, path, pointer) for path, pointer in selections)
        actions = [steps[s]["action"] for s in after] + [r["action"] for r in reasons]
        steps[name] = {"action": max(actions, key=ACTIONS.index), "evidence": reasons, "after": after}
    value = {"format": PLAN, "workspace_id": workspace.id, "drift_id": workspace.manifest["drift_id"],
             "contains_sample_data": comparison.report["contains_sample_data"],
             "rules": comparison.report["rules"], "dependencies_sha256": digest(json_bytes(spec)),
             "planner_sha256": execution.implementation().software_sha256,
             "citations_sha256": digest(json_bytes(citations)) if citations else None, "steps": steps,
             "execution_groups": execution_groups(steps)}
    return {**value, "plan_id": digest(json_bytes(value))}


def _observations(current, report, chosen):
    observations = []
    for dep in chosen["evidence"]:
        path = dep["current_record"]
        raw = current.read(path)[1]
        sha = digest(raw)
        record = json.loads(raw)
        for index in dep["items"]:
            item = report["items"][index]
            ref = item["current_ref"]
            if (ref["record"] != path or ref["sha256"] != sha or item["evidence"] != dep["field"]
                    or (item["status"] == "NOT_COMPARABLE" and not (
                        dep.get("scope") == "cell_type" and item.get("reason") in GROUP_GAPS and
                        dep["field"] in RNA_GROUPS))):
                raise ValueError("plan selection differs from current evidence")
            obs = {"item": index, "field": dep["field"], "status": item["status"], "ref": ref, "value": item["to"]}
            if "selector" in dep:
                obs["value"] = row_evidence.extract(current, path, record, dep, report["contains_sample_data"])
                obs["selector"] = dep["selector"]
                obs["evidence"] = dep["current_evidence"]
                if "predicate" in dep:
                    obs.update(predicate=dep["predicate"], passed=dep["current_pass"])
            if "pointer" in dep:
                pointer = dep["pointer"]
                if dep["field"] in ROW_COLUMNS:
                    _, expected, _ = row_selection(item, "current", record)
                    if pointer != expected:
                        raise ValueError("pointer differs from the referenced row")
                if not report["contains_sample_data"]:
                    obs["value"] = at(record, pointer)
                    if "pathway" in dep:
                        obs["value"] = _pathway(current, path, record, dep["field"], dep["cell_type"], dep["pathway"])
                    if "selection_sha256" in dep and execution.digest(obs["value"]) != dep["selection_sha256"]:
                        raise ValueError("selected RNA evidence differs from the plan")
                obs["pointer"] = pointer
            observations.append(obs)
    return observations


def expected_results(workspace, value, targets):
    ident = value.get("plan_id")
    if (value.get("format") != PLAN or value.get("workspace_id") != workspace.id
            or value.get("contains_sample_data") is not workspace.manifest["contains_sample_data"]
            or value.get("drift_id") != workspace.manifest["drift_id"]
            or value.get("planner_sha256") != execution.implementation().software_sha256
            or digest(json_bytes({k: v for k, v in value.items() if k != "plan_id"})) != ident):
        raise ValueError("plan does not match this workspace or implementation")
    steps, required = value["steps"], set()
    pending = list(targets)
    while pending:
        name = _step_id(pending.pop())
        if name in required:
            continue
        if name not in steps or steps[name]["action"] != "rerun":
            raise ValueError("only rerun steps may emit a new evidence result")
        required.add(name)
        for parent in steps[name]["after"]:
            action = steps[parent]["action"]
            if action == "rerun":
                pending.append(parent)
            elif action != "reuse":
                raise ValueError("rerun step depends on a blocked step")
    edges = {k: [p for p in steps[k]["after"] if p in required] for k in sorted(required)}
    order = TopologicalSorter(edges).static_order()
    report = json.loads(workspace.read("diff/drift.json")[1])
    current = workspace.snapshots["current"]
    results = {}
    for name in order:
        parents = {parent: digest(json_bytes(results[parent])) for parent in edges[name]}
        results[name] = {"format": "biomount.workflow-result.v1", "snapshot_id": current.id, "plan_id": ident,
                         "contains_sample_data": report["contains_sample_data"], "step": name,
                         "parent_results_sha256": parents, "observations": _observations(current, report, steps[name])}
    return results


def extract(workspace, value, step, parents_dir=None):
    # Check the entire rerun ancestry. A valid immediate result alone cannot certify its parent hashes.
    results = expected_results(workspace, value, [step])
    result = results.pop(step)
    for name, expected in results.items():
        if parents_dir is None:
            raise ValueError("rerun dependencies require --parents-dir with their completed results")
        path = safe_path(Path(parents_dir).resolve(), name + ".json")
        if json_bytes(json.loads(path.read_bytes())) != json_bytes(expected):
            raise ValueError("parent result does not belong to this plan and step")
    return result


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount workflow")
    sub = parser.add_subparsers(dest="verb", required=True)
    from . import workflow_runs
    workflow_runs.options(sub)
    make = sub.add_parser("plan")
    make.add_argument("--dependencies", type=Path, required=True)
    make.add_argument("--read-set", type=Path)
    run = sub.add_parser("extract")
    run.add_argument("--plan", type=Path, required=True)
    run.add_argument("--step", required=True)
    run.add_argument("--parents-dir", type=Path)
    for p in (make, run):
        p.add_argument("--workspace", type=Path, required=True)
        dest = p.add_mutually_exclusive_group()
        dest.add_argument("--out", type=Path)
        if p is make:
            dest.add_argument("--outdir", type=Path, help="write <plan_id>/plan.json under this directory")
    args = parser.parse_args(argv)
    if args.verb in ("capture", "verify-run"):
        return workflow_runs.command(args)
    workspace = Workspace(args.workspace)
    if args.verb == "plan":
        value = plan(workspace, json.loads(args.dependencies.read_bytes()), args.read_set)
        inputs = (args.dependencies, args.read_set)
        if args.outdir is not None:
            args.out = args.outdir / value["plan_id"] / "plan.json"
    else:
        value = extract(workspace, json.loads(args.plan.read_bytes()), args.step, args.parents_dir)
        inputs = (args.plan,)
    if args.out:
        target = args.out.resolve()
        _safe_output(target)
        if any(p and p.resolve() == target for p in inputs):
            raise ValueError("output would overwrite a workflow input")
        target.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        atomic_json(target, value)
    else:
        print(json.dumps(value, indent=2))
    return 0
