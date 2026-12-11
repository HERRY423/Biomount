"""Select reanalysis steps from verified evidence and propagate their dependencies."""

import argparse
import json
import re
from collections import Counter, defaultdict
from graphlib import CycleError, TopologicalSorter
from pathlib import Path

from . import execution
from .discovery import at
from .projects import WINDOWS_DEVICES, json_bytes
from .readset import ReadSet, claim_id
from .recheck import _safe_output
from .snapshots import digest
from .storage import atomic_json
from .workspace import Workspace

DEPENDENCIES = "biomount.dependencies.v1"
PLAN = "biomount.workflow-plan.v1"
ACTIONS = ("reuse", "rerun", "review")
SPATIAL_FIELDS = {"geometry_sha256": "geometry", "pixel_bounds_xy": "geometry", "tissue_mask_sha256": "tissue_mask",
                  "barcodes_sha256": "barcodes", "pipeline_version": "pipeline", "scale": "scale", "frame": "frame",
                  "reference": "reference", "regions": "regions", "total_spots": "total_spots", "tissue_spots": "tissue_spots"}


def _step_id(name):
    if not isinstance(name, str) or not re.fullmatch(r"[a-z][a-z0-9-]{0,63}", name) or name.upper() in WINDOWS_DEVICES:
        raise ValueError("step IDs must be lowercase portable slugs")
    return name


def _table(spec):
    if not isinstance(spec, dict) or set(spec) != {"format", "steps"} or spec["format"] != DEPENDENCIES or not isinstance(spec["steps"], list):
        raise ValueError(f"expected {DEPENDENCIES}")
    table = {}
    for step in spec["steps"]:
        if not isinstance(step, dict) or set(step) - {"id", "depends", "after"}:
            raise ValueError("invalid workflow step")
        name = _step_id(step.get("id"))
        deps, after = step.get("depends", []), step.get("after", [])
        if name in table or not isinstance(deps, list) or not isinstance(after, list) or not (deps or after):
            raise ValueError(f"invalid or duplicate dependencies for step {name}")
        if len({_step_id(x) for x in after}) != len(after):
            raise ValueError(f"invalid or duplicate dependencies for step {name}")
        table[name] = deps, after
    if not table or any(parent not in table for _, after in table.values() for parent in after):
        raise ValueError("workflow is empty or refers to an unknown parent step")
    return table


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


class Comparison:
    def __init__(self, workspace, reads):
        self.report = workspace.verify(replay=True)
        self.baseline, self.current = (workspace.snapshots[k] for k in ("baseline", "current"))
        self.reads = ReadSet(self.baseline, reads) if reads is not None else None
        self.readset = self.reads.verified() if self.reads else {}
        self.by_record = defaultdict(list)
        for i, row in enumerate(self.report["items"]):
            if row["baseline_ref"]:
                self.by_record[row["baseline_ref"]["record"]].append(i)
        self.baseline_counts = Counter(self.baseline.files[p]["sha256"] for p in self.baseline.manifest["evidence"])
        self.entities = defaultdict(list)
        for path, identity in self.baseline.manifest.get("entities", {}).items():
            for key, value in identity.items():
                if isinstance(value, str):
                    self.entities[key, value].append(path)
        self.current_paths = defaultdict(list)
        for path in self.current.manifest["evidence"]:
            self.current_paths[self.current.files[path]["sha256"]].append(path)

    def selectors(self, dep):
        if not isinstance(dep, dict) or set(dep) - {"record", "entity", "claim", "field", "stratum", "pointer", "material_only"}:
            raise ValueError("invalid evidence dependency")
        keys = dep.keys() & {"record", "entity", "claim"}
        if len(keys) != 1 or not isinstance(dep.get("field"), str) or not dep["field"]:
            raise ValueError("dependency requires one record, entity or claim and a drift evidence field")
        if any(not isinstance(dep[k], str) for k in ("stratum", "pointer") if k in dep):
            raise ValueError("dependency stratum and JSON Pointer must be strings")
        if "material_only" in dep and not isinstance(dep["material_only"], bool):
            raise ValueError("material_only must be a boolean")
        if "claim" in keys:
            if "pointer" in dep:
                raise ValueError("claim pointers come from the delivered evidence")
            claim = claim_id(dep["claim"])
            if not self.reads:
                raise ValueError("claim dependencies require a baseline --read-set")
            return list(dict.fromkeys((d["path"], d["pointer"]) for k in self.readset["citations"].get(claim, ())
                                      for d in (self.readset["reads"][k]["selection"],)))
        if "entity" in keys:
            entity = dep["entity"]
            if (not isinstance(entity, dict) or len(entity) != 1 or not all(isinstance(v, str) and v for v in entity.values())
                    or not entity.keys() <= {"hgnc_id", "ensembl_gene_id", "vrs_id", "spdi", "accession", "pmid", "network", "section_id"}):
                raise ValueError("entity dependency requires one stable identifier")
            paths = self.entities[next(iter(entity.items()))]
            return [(paths[0], dep.get("pointer"))] if len(paths) == 1 else []
        path = dep["record"]
        if not isinstance(path, str):
            raise ValueError("dependency record must be a path")
        return [(path, dep.get("pointer"))]

    def assess(self, dep, path, pointer):
        result = {"baseline_record": path, "field": dep["field"], "action": "review", "items": []}
        if pointer is not None:
            result["pointer"] = pointer
        if path not in self.baseline.manifest["evidence"]:
            return {**result, "reason": "baseline evidence unavailable"}
        sha = self.baseline.files[path]["sha256"]
        private = self.report["contains_sample_data"]
        entry = "sha256:" + sha if private else path
        if private and self.baseline_counts[sha] != 1:
            return {**result, "reason": "ambiguous private record identity"}
        indices = [i for i in self.by_record[entry] if self.report["items"][i]["evidence"] == dep["field"]
                   and ("stratum" not in dep or self.report["items"][i].get("stratum") == dep["stratum"])]
        result["items"] = indices
        if not indices:
            return {**result, "reason": "field or comparable record unavailable"}
        rows = [self.report["items"][i] for i in indices]
        guards = []
        if dep["field"].startswith("clinvar.") and dep["field"] not in ("clinvar.membership", "clinvar.gene_counts"):
            guards = [i for i in self.by_record[entry] if self.report["items"][i]["evidence"] == "clinvar.membership"
                      and self.report["items"][i]["status"] not in ("UNCHANGED", "VERSION_ONLY")]
            if guards:
                result["membership_items"] = guards
            if any(self.report["items"][i]["status"] == "NOT_COMPARABLE" for i in guards):
                return {**result, "reason": "ClinVar record membership is not comparable"}
        if any(row["current_ref"] is None or row["status"] == "NOT_COMPARABLE" for row in rows):
            return {**result, "reason": "evidence requires manual review"}
        refs = {row["current_ref"]["record"] for row in rows}
        if len(refs) != 1:
            return {**result, "reason": "ambiguous current evidence"}
        ref = refs.pop()
        paths = self.current_paths[ref[7:]] if private else [ref]
        if len(paths) != 1 or paths[0] not in self.current.manifest["evidence"]:
            return {**result, "reason": "current evidence unavailable"}
        now = result["current_record"] = paths[0]
        changed = any(row["status"] not in ("UNCHANGED", "VERSION_ONLY") and
                      (not dep.get("material_only") or row["material"]) for row in rows)
        changed |= any(not dep.get("material_only") or self.report["items"][i]["material"] for i in guards)
        if pointer is not None:
            if path.startswith("spatial/") and pointer:
                top = pointer.split("/")[1] if pointer.startswith("/") else None
                expected = SPATIAL_FIELDS.get(top)
                if pointer == "/regions/vocabulary" or pointer.startswith("/regions/vocabulary/"):
                    expected = "region_vocabulary"
                if dep["field"] != "spatial." + (expected or ""):
                    raise ValueError("spatial pointer and comparison field must describe the same observation")
            try:
                old, new = pointer_pair(json.loads(self.baseline.read(path)[1]), json.loads(self.current.read(now)[1]), pointer)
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


def plan(workspace, spec, reads=None):
    table = _table(spec)
    try:
        order = list(TopologicalSorter({k: table[k][1] for k in sorted(table)}).static_order())
    except CycleError as exc:
        raise ValueError("workflow dependencies contain a cycle") from exc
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
             "rules": comparison.report["rules"], "dependencies_sha256": digest(json_bytes(spec)),
             "planner_sha256": execution.implementation().software_sha256,
             "citations_sha256": digest(json_bytes(citations)) if citations else None, "steps": steps,
             "execution_groups": execution_groups(steps)}
    return {**value, "plan_id": digest(json_bytes(value))}


def _observations(current, report, chosen):
    observations = []
    for dep in chosen["evidence"]:
        path = dep["current_record"]
        record = json.loads(current.read(path)[1])
        for index in dep["items"]:
            item = report["items"][index]
            ref = item["current_ref"]
            if (ref["sha256"] != current.files[path]["sha256"] or item["evidence"] != dep["field"]
                    or item["status"] == "NOT_COMPARABLE"):
                raise ValueError("plan selection differs from current evidence")
            obs = {"item": index, "field": dep["field"], "status": item["status"], "ref": ref,
                   "value": at(record, dep["pointer"]) if "pointer" in dep else item["to"]}
            if "pointer" in dep:
                obs["pointer"] = dep["pointer"]
            observations.append(obs)
    return observations


def extract(workspace, value, step, parents_dir=None):
    ident = value.get("plan_id")
    if (value.get("format") != PLAN or value.get("workspace_id") != workspace.id
            or value.get("drift_id") != workspace.manifest["drift_id"]
            or value.get("planner_sha256") != execution.implementation().software_sha256
            or digest(json_bytes({k: v for k, v in value.items() if k != "plan_id"})) != ident):
        raise ValueError("plan does not match this workspace or implementation")
    chosen = value["steps"][_step_id(step)]
    if chosen["action"] != "rerun":
        raise ValueError("only rerun steps may emit a new evidence result")
    report = json.loads(workspace.read("diff/drift.json")[1])
    current = workspace.snapshots["current"]
    parents = {}
    for name in chosen["after"]:
        if value["steps"][name]["action"] == "rerun":
            if parents_dir is None:
                raise ValueError("rerun dependencies require --parents-dir with their completed results")
            parent = json.loads((parents_dir / (_step_id(name) + ".json")).read_bytes())
            if (parent.get("observations") != _observations(current, report, value["steps"][name])
                    or parent.get("format") != "biomount.workflow-result.v1" or parent.get("plan_id") != ident
                    or parent.get("step") != name or parent.get("snapshot_id") != current.id):
                raise ValueError("parent result does not belong to this plan and step")
            parents[name] = digest(json_bytes(parent))
    return {"format": "biomount.workflow-result.v1", "snapshot_id": current.id, "plan_id": ident,
            "step": step, "parent_results_sha256": parents, "observations": _observations(current, report, chosen)}


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount workflow")
    sub = parser.add_subparsers(dest="verb", required=True)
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
        target.parent.mkdir(parents=True, exist_ok=True)
        atomic_json(target, value)
    else:
        print(json.dumps(value, indent=2))
    return 0
