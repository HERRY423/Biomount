"""Deterministic, read-only indexes over the two frozen sides of an evidence workspace."""

import csv
import io
import json
import re
import shlex
from collections import Counter, defaultdict
from functools import lru_cache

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
LABELS = {"rna.qc": "样本与细胞质控", "rna.expression": "供体表达计数", "rna.cell_types": "细胞类型标注",
          "rna.mapping": "基因标识映射", "rna.design": "供体与比较设计", "rna.differential": "差异表达",
          "rna.gene_sets": "通路成员", "rna.background": "富集背景", "rna.enrichment": "通路富集", "rna.gsea": "预排序 GSEA",
          "rna.selection": "基因筛选条件", "rna.reference": "RNA 参考注释", "rna.pipeline_version": "定量流程版本",
          "rna.derivation": "通路来源与派生规则", "rna.sensitivity": "方法与供体敏感性",
          "rna.interactions": "条件和细胞类型交互", "rna.interaction_gsea": "交互效应通路富集",
          "clinvar.classification": "临床分类", "clinvar.review_status": "审核星级",
          "clinvar.membership": "收录状态", "clinvar.gene_counts": "基因计数",
          "gnomad.af": "等位基因频率", "gnomad.af.context": "频率判定依据", "literature.retraction": "撤稿标记",
          "spatial.tissue_spots": "组织内点数", "spatial.tissue_mask": "组织掩膜摘要", "spatial.frame": "坐标系",
          "spatial.expression": "表达面板及质控", "spatial.regional_expression": "区域表达",
          "spatial.neighborhood": "空间邻接图", "spatial.registration": "坐标配准", "spatial.mask_version": "掩膜版本",
          "spatial.image_version": "图像版本", "spatial.region_version": "区域标注版本"}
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
                    reason = "证据不可比，需核对覆盖或身份"
                elif status == "CONTRADICTED":
                    reason = "证据出现冲突或撤稿，需回查原文"
                elif effect:
                    reason = "按基线声明的方向重新评估"
                else:
                    reason = "依赖发生变化，需人工判读方向"
                yield {**base, "action": "reassess" if effect else "review", "effect": effect, "item": i,
                       "status": status, "evidence": item["evidence"], "reason": reason,
                       "dependency": dependency, "detail": page_path(keys[i])}
            if not matched:
                yield {**base, "action": "review", "status": "UNRESOLVED", "dependency": dependency,
                       "reason": "基线未找到可对应的记录和证据轴"}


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
        return "> `contains_sample_data=true`　含样本衍生信息。索引隐藏标识和值，原快照和回执须在受控目录中使用。"
    return "`contains_sample_data=false`　分享前请核对两份快照内的来源条款。"


def _gene_changes(row, record):
    if (row["contains_sample_data"] or row["evidence"] != "spatial.expression"
            or row["status"] != "CHANGED"):
        return
    old, new = (record(side, row[side + "_record"]).get("gene_stats", {}) for side in SIDES)
    for gene in sorted(old.keys() & new.keys()):
        a, b = old[gene], new[gene]
        for key, name in (("moran_i", "Moran’s I"), ("gene_umi", "UMI"), ("detection_fraction", "检测率"),
                          ("pooled_cp10k", "每万 UMI"), ("n", "纳入点数"), ("status", "统计状态")):
            if a[key] != b[key]:
                yield a["symbol"], gene, name, a[key], b[key]


def _preview(field, value):
    if isinstance(value, dict):
        if field == "rna.gene_sets":
            return f"{value['count']} 项 · {value['members_sha256'][:10]}"
        if field == "rna.background":
            return f"{value['candidates']} 个候选 · {value['members_sha256'][:10]}"
        if field in ("rna.differential", "rna.enrichment", "rna.gsea"):
            return f"{value['tested']} 次检验 · {value['results_sha256'][:10]}"
        if field == "rna.expression":
            return f"{value['usable']} 个分组 · {value['counts_sha256'][:10]}"
        if field == "rna.qc":
            return f"{value['donors']} 名供体 · 保留 {value['retained_units']}/{value['input_units']}"
        if field == "spatial.expression":
            return f"测得 {value['tissue_qc']['measured']} 点 · {value['panel_and_qc_sha256'][:10]}"
        if field == "spatial.regional_expression":
            return f"标注 {value['annotated_positive_depth']} 点 · {value['table_sha256'][:10]}"
    return value


def _change_label(row, record):
    change = next(_gene_changes(row, record), None)
    if change:
        symbol, _, metric, before, after = change
        return f"{_md(symbol)} {metric} {_md(before)} → {_md(after)}"
    field = row["evidence"]
    before, after = (_preview(field, row[side]) for side in ("before", "after"))
    return f"{LABELS.get(field, field)} {_md(before, 24)} → {_md(after, 24)}"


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
            return "未收录"
        if not row["q_value"]:
            return row["status"]
        if ranked:
            return f'NES={float(row["nes"]):.4g} · q={float(row["q_value"]):.5g}'
        return f'{row["hits"]}/{row["in_background"]} · q={float(row["q_value"]):.5g}'

    before, after = (observed(side) for side in SIDES)
    changed = [k for k in sorted(before.keys() | after.keys()) if before.get(k) != after.get(k)]
    if not changed:
        return ["", "通路检验的输入发生变化，展示的统计结果相同。请核对成员、背景与筛选条件。"]
    method = "GSEA" if ranked else "通路检验"
    note = "请对照两版核心基因和排序。" if ranked else "分数为命中数除以背景内成员数。"
    lines = ["", f"## {method}变化", "", f"共 {len(changed)} 行变化，最多列出前 20 行。{note}", "",
             "| 分组 | 通路 | 方向 | 基线 | 当前 |", "| --- | --- | --- | --- | --- |"]
    for k in changed[:20]:
        lines.append("| " + " | ".join(_md(v) for v in (*k, value(before.get(k)), value(after.get(k)))) + " |")
    return lines


def _page(key, indices, items, rows, private, record, snapshots):
    entity = items[indices[0]]["entity"]
    label = key if private else entity["label"]
    lines = [f"# {_md(label)} · {_md(entity['type'])}", "", "[返回复核首页](../README.md) · "
             "[变化队列](../queue.tsv) · [覆盖清单](../coverage.tsv) · [完整差异](../../diff/drift.json)", "",
             _sensitivity(private), ""]
    if not private:
        lines += [f"实体标识 {_md(_stable_key(entity))}", ""]
    links = {}
    for i in indices:
        for side in SIDES:
            ref = items[i][side + "_ref"]
            if ref:
                links[side, ref["record"]] = ref["sha256"]
    lines += ["| 快照 | 证据记录 | SHA-256 |", "| --- | --- | --- |"]
    for (side, path), sha in links.items():
        name = "基线" if side == "baseline" else "当前"
        link = _md(path) if private else f"[{path}](../../snapshots/{side}/{path})"
        if not private and entity["type"] == "transcriptome" and record(side, path).get("tables_sha256"):
            base = f"../../snapshots/{side}/" + path.rpartition("/")[0]
            link += (f" · [研究概览]({base}/summary.md) · [差异表达]({base}/differential.tsv)"
                     f" · [检验背景]({base}/background.tsv) · [通路富集]({base}/enrichment.tsv)")
            if record(side, path).get("gsea"):
                link += f" · [GSEA]({base}/gsea.tsv) · [基因排名]({base}/ranks.tsv)"
        if not private and entity["type"] == "spatial" and record(side, path).get("tables_sha256"):
            base = f"../../snapshots/{side}/" + path.rpartition("/")[0]
            link += (f" · [切片概览]({base}/summary.md) · [交互图]({base}/map.html)"
                     f" · [基因统计]({base}/genes.tsv) · [区域表达]({base}/expression.tsv)")
        lines.append(f"| {name} | {link} | `{sha}` |")
    lines += ["", "## 两版对照", "", "`item` 对应 `diff/drift.json` 中从 0 开始的条目编号。"
              "同一任务可包含多个字段。", ""]
    changes = [i for i in indices if items[i]["status"] in PRIORITY]
    gaps = [i for i in indices if items[i]["status"] == "NOT_COMPARABLE"]
    if changes or gaps:
        lines += ["| item | 任务 | 字段 | 基线 | 当前 | 判断 |", "| --- | --- | --- | --- | --- | --- |"]
        for i in sorted(changes, key=lambda n: (not _queued(items[n]), PRIORITY.index(items[n]["status"]))) + gaps:
            item = items[i]
            task = _task(item, key)
            field = item["evidence"] + (" · " + item["stratum"] if item.get("stratum") else "")
            if item.get("scope") == "selection":
                field += " · 仅限选集"
            if i in rows:
                row = rows[i]
                before, after = (_preview(row["evidence"], row[k]) for k in ("before", "after"))
                status = row.get("coverage", row["status"])
            else:
                before, after = ("withheld", "withheld") if private else (item["from"], item["to"])
                status = "背景变化"
            lines.append(f"| {i} | {_md(task)} | {_md(field)} | {_md(before)} | {_md(after)} | {status} |")
    counts = Counter(items[i]["status"] for i in indices)
    lines += ["", f"仅版本变化 {counts['VERSION_ONLY']} 项，未变 {counts['UNCHANGED']} 项。"]
    if not private:
        for i in changes:
            if items[i]["evidence"] in ("rna.enrichment", "rna.gsea"):
                lines.extend(_pathway_changes(snapshots, items[i]))
    stats = [entry for i in changes if i in rows for entry in _gene_changes(rows[i], record)]
    if stats:
        lines += ["", "## 空间表达统计变化", "", "| 基因 | 特征 ID | 统计量 | 基线 | 当前 |", "| --- | --- | --- | --- | --- |"]
        lines.extend("| " + " | ".join(_md(v) for v in entry) + " |" for entry in stats)
        lines += ["", "Moran’s I 描述同一切片内的表达空间分布。请同时核对组织掩膜、测量覆盖和有效邻接点数。"]
    for i in changes + gaps:
        if i not in rows:
            continue
        row, item = rows[i], items[i]
        lines += ["", f"### {i} · {_md(row['evidence'])}", "", f"规则 {_md(row['rule'])}"]
        if row.get("reason"):
            lines.append(f" · {row['reason']}")
        if row["claims"]:
            lines.append(f" · 关联声明 {_md(row['claims'])}")
        lines.append("")
        for side, title in (("baseline", "基线"), ("current", "当前")):
            scope = row[side + "_scope"]
            ref = item[side + "_ref"]
            if not ref:
                lines.append(f"- {title}未匹配到记录")
                continue
            version = row[side + "_selection"]
            ptr = row.get(side + "_pointer")
            entry = f"- {title}　{_md(version)}　`{scope}`"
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
        return "受控项目"
    counts = Counter(r["kind"] for r in json.loads(snapshot.read("evidence.json")[1])["records"] if r["kind"] != "releases")
    scope = "、".join(f"{k} × {v}" for k, v in sorted(counts.items()))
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
    impact = f"{claims}/{total} 条基线声明需处理" if total else "基线未声明研究结论"
    lines = ["# 证据复核", "", f"**{len(tasks)} 个复核任务** · {len(queue)} 项实质变化 · "
             f"{gaps['lost']} 项新增缺失 · {impact}", "", _sensitivity(private), "",
             "## 先看哪些变化", ""]
    if tasks:
        lines += ["| 任务 | 实体 | 字段变化（基线 → 当前） | 复核原因 |", "| --- | --- | --- | --- |"]
        for group in list(tasks.values())[:10]:
            first = group[0]
            changes = "，".join(_change_label(r, record) for r in group[:3])
            if len(group) > 3:
                changes += f" 等 {len(group)} 项"
            entities = dict.fromkeys(f"[{_md(r['entity'])}](by-entity/{r['entity_id']}.md)" for r in group)
            lines.append(f"| {_md(first['task'])} | {'、'.join(entities)} | {changes} | {first['status']} |")
        if len(tasks) > 10:
            lines += ["", f"首页列出前 10 个任务，另有 {len(tasks)-10} 个见[完整队列](queue.tsv)。"]
    else:
        lines += ["本次没有观测到实质变化。继续检查缺失的证据和未解析的声明。"]
    if gaps["lost"]:
        lines += ["", "### 新丢失的覆盖", ""]
        for row in coverage[:min(5, gaps["lost"])]:
            lines.append(f"- [{_md(row['entity'])}](by-entity/{row['entity_id']}.md) · {_md(row['evidence'])}"
                         f" · `item {row['item']}`" + (f" · 阻塞 {_md(row['claims'])}" if row["claims"] else ""))
    guidance = ("优先复核冲突或撤稿，其次核对撤回或合并、身份变化及其他实质变化。"
                "同一 `task` 可以有多项变化。分类转为冲突时须核对原记录和适用背景，不能直接推断致病性升降。")
    if any(i["evidence"].startswith("spatial.") for i in report["items"]):
        spatial = ("先核对物理切片、坐标系与参考版本，再查组织掩膜、测量覆盖和区域词表。"
                   "可在实体页打开两版切片图和表达表。区域表达摘要列出已标注正深度点数和表格摘要前缀。")
        guidance = spatial if all(i["entity"]["type"] == "spatial" for i in report["items"]) else guidance + spatial
    if any(i["evidence"].startswith("rna.") for i in report["items"]):
        rna = ("先核对供体配对、细胞覆盖与参考注释，再检查差异结果、可检验基因和通路成员。"
               "同一通路名称可以对应不同的成员集合。上下调只表示入选基因方向。")
        guidance = rna if all(i["entity"]["type"] == "transcriptome" for i in report["items"]) else guidance + rna
    lines += ["", guidance, "",
              "## 可比性与结论", "",
              f"- [变化队列](queue.tsv) 按字段列出实质变化。另有 {sum(counts[k] for k in PRIORITY)-len(queue)} 项背景变化，"
              f"{counts['VERSION_ONLY']} 项仅版本变化，{counts['UNCHANGED']} 项未变。",
              f"- [覆盖清单](coverage.tsv) 共 {len(coverage)} 项不可比。新增缺失 {gaps['lost']}，两版均缺失 {gaps['missing_both']}，"
              f"新增覆盖 {gaps['gained']}，其他不可比 {gaps['incomparable']}。共同缺失仍会阻止自动复用。",
              f"- [受影响声明](affected-claims.tsv) " + (f"列出 {claims} 条声明的依赖、动作和原因。" if total
                                                else "缺少基线声明，无法判断对具体结论的影响。"),
              f"- [按实体查找](by-entity/index.tsv) 共 {len(groups)} 个实体页面。"
              f"[完整差异](../diff/drift.json) 共 {len(report['items'])} 项，含未变和仅版本变化的证据。", "",
              "## 项目与版本", "", "| 侧别 | 项目与范围 | 快照 ID |", "| --- | --- | --- |"]
    for side, title in (("baseline", "基线"), ("current", "当前")):
        snap = snapshots[side]
        lines.append(f"| [{title}](../snapshots/{side}/evidence.json) | {_scope(snap, specs[side], private)} | `{snap.id}` |")
    if not private:
        datasets = {s: (snap.manifest.get("release_lock") or {}).get("datasets", {}) for s, snap in snapshots.items()}
        names = sorted(set(datasets["baseline"]) | set(datasets["current"]))
        if names:
            lines += ["", "| 本地数据集 | 基线发布 | 当前发布 |", "| --- | --- | --- |"]
            for name in names:
                lines.append("| " + _md(name) + " | " + " | ".join(_md(_version(datasets[s].get(name))) for s in SIDES) + " |")
    equality = {True: "相同", False: "不同", None: "未确定"}
    lines += ["", f"归档{equality[report['archive_equal']]}，观测证据{equality[report['evidence_equal']]}，"
              f"执行条件{equality[report['execution_equal']]}。逐字段来源版本见队列和[差异报告](../diff/report.md)。", "",
              f"比较规则 `{report['rules']['version']}` · `{report['rules']['sha256']}`", "",
              "## 从队列回到原文", "",
              "从工作区根目录执行以下命令。每行的 `item` 是完整差异 `items` 数组中从 0 开始的编号，排序后保持不变。", "",
              "~~~bash", "head -n 11 review/queue.tsv | cut -f1-8",
              r"""awk -F '\t' 'NR==1 || $2=="lost"' review/coverage.tsv | cut -f1-8""",
              'cat review/by-entity/index.tsv', "~~~", "",
              "按 `detail` 打开实体页。`baseline_record` 和 `current_record` 分别相对 `snapshots/baseline/` 和 "
              "`snapshots/current/`。先核对快照 ID 和记录 SHA-256，再按两侧各自的 JSON Pointer 取值。"
              "`field` 指向原始值，`row` 和 `record` 只定位上下文，`source` 指向归档提取文件，"
              "`missing` 或 `ambiguous` 需要人工核对。受控记录以摘要在本地定位。"
              "计数范围 `selection` 只覆盖输入选集，零条不能证明全发布中没有记录。", ""]
    example = next((r for r in queue if r["baseline_scope"] == r["current_scope"] == "field"), None)
    if example:
        lines += ["以队列中首个两侧均有原值的条目为例。", "", "~~~bash", f"item={example['item']}",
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
        lines += ["~~~", "", "如需在报告中引用该条目的基线值，请明确登记引用。将读集保存在工作区外的私有目录。", "",
                  "~~~bash", f"item={example['item']}",
                  'reads=$(mktemp -d)/reads.json',
                  'biomount evidence read --workspace . --side baseline --item "$item" --read-set "$reads"',
                  'biomount evidence cite --workspace . --side baseline --item "$item" --read-set "$reads" --claim example',
                  'biomount evidence verify-reads --workspace . --side baseline --read-set "$reads"', "~~~", ""]
    lines += ["普通文件浏览不会自动登记引用。两个快照分别使用独立的读集。"
              "收到证据不代表它足以支持结论。使用前请用可信工作区 ID 执行 `biomount workspace verify . --expect ID --replay`。"]
    return "\n".join(lines) + "\n"


def views(report, snapshots):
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
        yield page_path(key), MD, _page(key, indices, items, rows, private, record, snapshots).encode()
    yield INDEX, TSV, _tsv(["entity_id", "entity", "type", "stable_id", "detail", "queued",
                            "not_comparable", "contains_sample_data"], index)
