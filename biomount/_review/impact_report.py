"""Derive step, conclusion and file lineage from verified workflow and drift records."""

import csv
import io
import json
from collections import Counter

from . import execution, impact_views, review, workflow
from .snapshots import digest

STEP = ["step", "action", "transition", "direct", "after", "roots", "fields", "items", "reasons", "state_sha256"]
CLAIM = ["claim", "action", "transition", "step", "roots", "fields", "items", "effect", "outputs", "event_items"]
ARTIFACT = ["output", "action", "transition", "step", "roots", "fields", "items", "integrity", "baseline_sha256",
            "observed_sha256", "claims"]
TABLE = ["path", "transition", "baseline_sha256", "previous_sha256", "current_sha256"]


def _label(raw, private):
    return "sha256:" + digest(raw.encode()) if private else raw


def _change(row, old):
    if old and row["state_sha256"] == old["state_sha256"]:
        return "unchanged"
    if old and row["action"] == "reuse" and old["action"] != "reuse":
        return "restored"
    return "changed"


def _observed(report, step):
    """Exclude transient item numbers, provenance-only release changes and display paths."""
    for dep in step["evidence"]:
        values = []
        for i in dep["items"] + dep.get("membership_items", []) + dep.get("context_items", []):
            item = report["items"][i]
            status = item["status"]
            if status in ("UNCHANGED", "VERSION_ONLY"):
                status = "stable"
            value = item["to"]
            if report["contains_sample_data"] and value == "recorded" and status != "stable":
                value = (item["current_ref"] or {}).get("sha256")
            values.append([item["evidence"], status, value])
        yield [dep["action"], dep.get("reason"), dep.get("selection_sha256", values)]


def lineage(plan, report, bindings, observed, previous):
    """Review takes precedence over rerun, including for descendants of a damaged file."""
    steps, claims, artifacts = {}, [], []
    if not plan:
        return steps, claims, artifacts
    private = report["contains_sample_data"]
    for name, step in plan["steps"].items():
        parents = [steps[k] for k in step["after"]]
        binding = bindings[name]
        files = {k: observed[k] for k in binding["outputs"]}
        damaged = any(h != binding["outputs"][k] for k, h in files.items())
        direct = [d for d in step["evidence"] if d["action"] != "reuse"]
        actions = [p["action"] for p in parents] + [step["action"], "review" if damaged else "reuse"]
        action = max(actions, key=workflow.ACTIONS.index)
        roots = {k for p in parents for k in p["roots"]}
        if direct or damaged:
            roots.add(name)
        fields = {f for p in parents for f in p["fields"]}
        items = {i for p in parents for i in p["items"]}
        reasons = {d["reason"] for d in direct if d.get("reason")}
        if damaged:
            reasons.add("output missing or modified")
        for dep in direct:
            fields.add(dep.get("field", "unresolved"))
            items.update(dep["items"] + dep.get("membership_items", []) + dep.get("context_items", []))
        state = execution.digest([action, files, list(_observed(report, step)), [p["state_sha256"] for p in parents]])
        row = {"step": name, "action": action, "state_sha256": state, "roots": sorted(roots),
               "fields": sorted(fields), "items": sorted(items)}
        row["transition"] = _change(row, previous.get(name))
        steps[name] = {**row, "after": step["after"], "direct": bool(direct or damaged), "reasons": sorted(reasons)}
        for key in binding["claims"]:
            claims.append({**row, "claim": _label(key, private), "action": "reassess" if action == "rerun" else action})
        for output, expected in binding["outputs"].items():
            actual = files[output]
            artifacts.append({**row, "output": _label(output, private), "baseline_sha256": expected,
                              "observed_sha256": actual,
                              "integrity": "missing" if not actual else "modified" if actual != expected else "verified"})
    outputs_by_step, illustrations = {}, {}
    for key, step in steps.items():
        outputs_by_step[key] = {_label(p, private) for p in bindings[key]["outputs"]}
        # Display relationships are navigable in both directions without propagating a numeric
        # figure update into a claim whose predeclared decision still holds.
        for claim in bindings[key].get("illustrates", []):
            illustrations.setdefault(_label(claim, private), set()).update(outputs_by_step[key])
        for parent in step["after"]:
            outputs_by_step[key].update(outputs_by_step[parent])
    for row in claims:
        row["outputs"] = sorted(outputs_by_step[row["step"]] | illustrations.get(row["claim"], set()))
    for row in artifacts:
        row["claims"] = sorted({c["claim"] for c in claims if row["output"] in c["outputs"]})
    return steps, claims, artifacts


def _views(baseline, previous, current, private):
    for path in sorted(baseline.files.keys() | previous.files.keys() | current.files.keys()):
        if not path.startswith(("transcriptome/", "spatial/")) or path.endswith("/record.json"):
            continue
        base, old, new = (s.files.get(path, {}).get("sha256") for s in (baseline, previous, current))
        if base == old == new:
            continue
        yield dict(path=_label(path, private), baseline_sha256=base, previous_sha256=old, current_sha256=new,
                   transition="unchanged" if old == new else "restored" if base == new else "changed")


def derive(view, previous, prior_steps, plan, bindings, observed, event, delta, *, has_rules=False):
    report = json.loads(view.read("diff/drift.json")[1])
    baseline, current = (view.snapshots[k] for k in ("baseline", "current"))
    private = report["contains_sample_data"]
    steps, claims, artifacts = lineage(plan, report, bindings, observed, prior_steps)
    changed = list(_views(baseline, previous, current, private))
    project_claims = list(csv.DictReader(io.StringIO(view.read("review/affected-claims.tsv")[1].decode()), delimiter="\t"))
    spec = json.loads(previous.read("project.json")[1])
    keys = {i: key for key, indices in review.entity_groups(delta).items() for i in indices}
    changes = {}
    for r in review._claim_rows(delta, previous, spec.get("claims", []), keys):
        if "item" in r:
            changes.setdefault((r["claim"], r["evidence"]), []).append(r["item"])
    active = set()
    for r in project_claims:
        key = r["claim"], r["evidence"]
        active.add(key)
        claims.append(dict(claim=r["claim"], action=r["action"], step="project", fields=[r["evidence"]],
                           transition="changed" if key in changes else "unchanged", event_items=changes.get(key, []),
                           items=[int(r["item"])] if r["item"] else [], effect=r["effect"]))
    for claim, field in sorted(changes.keys() - active):
        claims.append(dict(claim=claim, action="reuse", transition="restored", step="project", fields=[field],
                           event_items=changes[claim, field], items=[]))
    affected = {r["claim"] for r in claims if r["action"] != "reuse"}
    outputs = sum(r["action"] != "reuse" for r in artifacts)
    counts = dict(Counter(r["action"] for r in steps.values()))
    overview = {"dataset": event["dataset"], "sequence": event["sequence"], "event_id": event["event_id"],
                "previous_snapshot": previous.id, "current_snapshot": current.id, "baseline_snapshot": baseline.id,
                "workspace_id": view.id, "contains_sample_data": private, "actions": counts,
                "affected_claims": len(affected), "affected_outputs": outputs,
                "table_changes": sum(r["transition"] != "unchanged" for r in changed),
                "event_material": sum(i["material"] for i in delta["items"])}
    change = event["dataset"]
    pages, counts = impact_views.render(baseline, previous, current, plan, steps, bindings, claims, artifacts, report)
    overview.update(counts)
    if not private:
        change += ' · ' + (event["from"] or {}).get("release", "∅") + " → " + event["to"]["release"]
    scope = "项目和工作流声明中，" if has_rules else ""
    lines = [f'# 第 {event["sequence"]} 次版本切换 · {review._md(change)}', "",
             f'与上次相比，{overview["event_material"]} 项证据实质变化，{overview["table_changes"]} 个研究视图发生变化。'
             f'与登记基线相比，{scope}{len(affected)} 条结论、{outputs} 个已登记产物仍需处理。', "",
             "[研究结论](claims.tsv) · [计算产物](artifacts.tsv) · [步骤依赖](steps.tsv) · [研究视图](tables.tsv)", "",
             "[按结论或产物查阅](review/index.tsv) · [通路发布追踪](review/tracking.tsv) · "
             f'[缺失、不可比和未追踪项](review/unresolved.tsv)（{counts["unresolved"]} 项）', "",
             "[基线至当前的证据工作区](workspace/review/README.md) · [上次至本次的变化](event-drift.json)", "",
             "使用 items 中的编号在工作区查证据，event_items 指向上次至本次的变化。roots 给出起始步骤。"
             "transition 标明本次新变化、持续状态或恢复。"
             "产物哈希异常和不可比证据需先复核。结论变化需要研究者判读。", ""]
    if plan:
        lines += ["[证据重算计划](plan.json) 已纳入登记产物的完整性检查。执行前请再次核对本地文件。", ""]
    if steps:
        lines += ["| 步骤 | 当前动作 | 本次变化 | 影响来源 | 证据 |", "|---|---|---|---|---|"]
        for r in steps.values():
            lines.append("| " + " | ".join(review._md(v) for v in
                         (r["step"], r["action"], r["transition"], r["roots"], r["fields"])) + " |")
        lines.append("")
    if private:
        lines += ["工作区内含样本数据，请保存在受限目录。汇总表使用匿名步骤和哈希标识。", ""]
    files = {"README.md": "\n".join(lines).encode(), "claims.tsv": review._tsv(CLAIM, claims),
             "artifacts.tsv": review._tsv(ARTIFACT, artifacts), "steps.tsv": review._tsv(STEP, steps.values()),
             "tables.tsv": review._tsv(TABLE, changed)}
    return overview, steps, {**files, **pages}
