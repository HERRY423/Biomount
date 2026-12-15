"""Canonical, human-readable views of one RNA study. Tables also serve the read-only MCP tools."""

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import groupby
import hashlib
import io
from importlib import resources

from . import execution, rna_gsea, rna_stats, rna_plots
from .local.projections import _digest

TSV = "text/tab-separated-values"
LEGACY_VIEWS = {"summary.md": "text/markdown", **{k + ".svg": "image/svg+xml" for k in ("qc", "differential", "enrichment")},
         **{k + ".tsv": TSV for k in ("samples", "cells", "libraries", "features", "counts", "differential",
                                       "background", "gene_sets", "enrichment")}}
VIEWS = {**LEGACY_VIEWS, "gsea.tsv": TSV, "ranks.tsv": TSV, "gsea.svg": "image/svg+xml"}
SENSITIVITY = {k: TSV for k in ("methods.tsv", "leave-one-out.tsv", "stability.tsv")}
INTERACTION = {"interactions.tsv": TSV}
INTERACTION_GSEA = {"interaction-gsea.tsv": TSV, "interaction-ranks.tsv": TSV}
OPTIONAL = {"sensitivity": SENSITIVITY, "interactions": INTERACTION, "interaction_gsea": INTERACTION_GSEA}
CELL = ["barcode", "sample_id", "donor_id", "condition", "cell_type", "total_counts", "detected_genes", "mt_fraction", "status"]
LIBRARY = ["library_id", "donor_id", "condition", "cell_type", "input_units", "retained_units", "cell_fraction",
           "total_counts", "detected_genes", "status"]
DIFF = ["cell_type", "feature_id", "symbol", "gene_id", "n_numerator", "n_denominator", "status", "delta_log2_cpm",
        "se", "p_value", "q_value", "log2_fold_change", "statistic"]
ORA = ["cell_type", "pathway", "direction", "status", "universe_size", "set_size", "in_background", "selected",
       "hits", "hit_ids", "p_value", "q_value"]


def _sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def _table(fields, rows):
    # All labels have already been checked for tabs, controls and line breaks.
    out = io.StringIO()
    out.write("\t".join(fields) + "\n")
    for row in rows:
        out.write("\t".join("" if v is None else str(v) for v in row) + "\n")
    return out.getvalue()


def _records(fields, rows):
    return _table(fields, ([row.get(k) for k in fields] for row in rows))


class Reuse:
    """A verified release is a read-only cache. Receipts stay outside scientific records."""
    def __init__(self, dataset):
        self.dataset = dataset
        self.reused = Counter()
        self.reused_fits = Counter()
        self.unadjusted = Counter()
        self._members = None
        self._ranges = {}

    @classmethod
    def from_record(cls, record, tables):
        cache = cls(None)
        cache.old = deepcopy(record)
        cache.tables = tables.copy()
        return cache

    def hypotheses(self, kind, cell, context, gene_sets):
        """Rerun BH jointly even when just one hypothesis has changed."""
        from .rna_tools import _rows, _typed
        old = self.old.get(kind, {}).get("groups", {}).get(cell, {})
        if old.get("context_sha256") != context:
            return {}
        if self._members is None:
            self._members = {r["pathway"]: set(r["member_ids"].split(";")) for r in _rows(self.tables["gene_sets.tsv"])}
        cache = {}
        group_key = "comparison" if kind == "interaction_gsea" else "cell_type"
        for r in self.rows(kind.replace("_", "-") + ".tsv", group_key, cell):
            if r["pathway"] in gene_sets and self._members.get(r["pathway"]) == gene_sets[r["pathway"]]:
                key = r["pathway"] if kind != "enrichment" else (r["pathway"], r["direction"])
                if key in cache:
                    raise ValueError("ambiguous cached pathway hypothesis")
                cache[key] = _typed(r)
        self.unadjusted[kind] += len(cache)
        return cache

    def select(self, key):
        from .local.projections import lookup
        self.old, self.tables = lookup(self.dataset, key, "RNA") or ({}, {})
        self._members = None
        self._ranges.clear()

    def rows(self, name, column, value):
        from .local.rna_index import Tables
        if isinstance(column, str):
            column, value = (column,), (value,)
        if isinstance(self.tables, Tables):
            yield from self.tables.group_rows(name, column, value)
            return
        # Legacy and newly derived tables are plain TSVs. Index ranges, not copies of all rows.
        text = self.tables[name]
        header = text[:text.index("\n")].split("\t")
        key = name, column
        if key not in self._ranges:
            indices, start = [header.index(k) for k in column], text.index("\n") + 1
            offsets = defaultdict(list)
            while start < len(text):
                end = text.index("\n", start) + 1
                tokens = text[start:end-1].split("\t", max(indices) + 1)
                group = tuple(tokens[i] for i in indices)
                ranges = offsets[group]
                if ranges and ranges[-1][1] == start:
                    ranges[-1][1] = end
                else:
                    ranges.append([start, end])
                start = end
            self._ranges[key] = offsets
        for start, end in self._ranges[key].get(value, ()):
            while start < end:
                stop = text.index("\n", start)
                yield dict(zip(header, text[start:stop].split("\t")))
                start = stop + 1

    def get(self, kind, cell, fingerprint):
        from .rna_tools import _typed
        summary = self.old.get(kind, {}).get("groups", {}).get(cell)
        if not summary or summary.get("inputs_sha256") != fingerprint:
            return None
        rows = [_typed(r) for r in self.rows(kind + ".tsv", "cell_type", cell)]
        fields = DIFF if kind == "differential" else rna_gsea.FIELDS
        if _sha(_records(fields, rows)) != summary["results_sha256"]:
            raise ValueError("cached group disagrees with the analysis record")
        self.reused[kind] += 1
        if kind == "gsea":
            ranks = [tuple(r.values()) for r in self.rows("ranks.tsv", "cell_type", cell)]
            if _sha(_table(rna_gsea.RANKS, ranks)) != summary["ranks_sha256"]:
                raise ValueError("cached rank table differs from the group record")
            return summary, ranks, rows
        return summary, rows


def _model_context(record, qc, features):
    source = resources.files("biomount").joinpath("_analysis")
    code = [_sha(source.joinpath(name).read_text(encoding="utf-8")) for name in ("rna_stats.py", "rna_native.py")]
    vocabulary = {k: v for k, v in record.get("cell_types", {}).items() if k != "assignments_sha256"}
    return execution.digest([code, record["study_identity"], record["reference"], record["pipeline_version"],
                             record["assay"], vocabulary, qc, record["design"], _digest(f for f, _, _ in features)])


def _group_input(context, group):
    # Fractions use cells from other groups. They never enter a pseudobulk fit.
    return execution.digest([context, [{k: v for k, v in r.items() if k != "cell_fraction"} for r in group]])


def _libraries(record, samples, cells, qc, counts, tables):
    single = record["assay"] == "single-cell"
    observed, retained, totals = Counter(), Counter(), Counter()
    by_sample, batches = defaultdict(list), defaultdict(set)
    for r in cells.values():
        key = r["key"]
        by_sample[r["sample_id"]].append(r)
        observed[key] += 1
        if r["status"] == "ok":
            batches[key].add(samples[r["sample_id"]].get("batch"))
            retained[key] += 1
            totals[key[1:]] += 1
    rows = []
    for k, sample in sorted(samples.items()):
        units = by_sample[k]
        kept = [r for r in units if r["status"] == "ok"]
        rows.append([k, sample["donor_id"], sample["condition"], sample.get("batch"), len(units), len(kept),
                     sum(r["total_counts"] for r in units), sum(r["total_counts"] for r in kept),
                     units[0]["detected_genes"] if not single else None, units[0]["mt_fraction"] if not single else None])
    tables["samples.tsv"] = _table(["sample_id", "donor_id", "condition", "batch", "input_units", "retained_units",
                                    "input_counts", "retained_counts", "detected_genes", "mt_fraction"], rows)
    cell_rows = ({"barcode": b, **samples[r["sample_id"]], **r} for b, r in sorted(cells.items()) if single)
    tables["cells.tsv"] = _records(CELL, cell_rows)
    if single:
        record["cell_types"]["assignments_sha256"] = _digest((b, r["cell_type"]) for b, r in sorted(cells.items()))
    groups = defaultdict(list)
    libraries = []
    strata = sorted({key[0] for key in observed})
    donors = sorted({key[1:] for key in observed})
    for cell_type in strata:
        for arm, donor in donors:
            key = cell_type, arm, donor
            n = retained[key]
            denom = totals[arm, donor]
            pooled = counts[key]
            status = ("absent" if not observed[key] else "zero_retained" if not n else
                      "too_few_cells" if n < qc.get("min_cells", 1) else "ok")
            row = {"library_id": f"L{len(libraries)+1:05d}", "donor_id": donor, "condition": arm, "cell_type": cell_type,
                   "input_units": observed[key], "retained_units": n, "cell_fraction": n / denom if single and denom else None,
                   "total_counts": sum(pooled.values()) if n else None, "detected_genes": len(pooled) if n else None,
                   "status": status, "counts": pooled, "batch": tuple(sorted(batches[key]))}
            groups[cell_type].append(row)
            libraries.append(row)
    tables["libraries.tsv"] = _records(LIBRARY, libraries)
    record["qc"] = {"samples": len(samples), "donors": len({r["donor_id"] for r in samples.values()}),
                    "input_units": len(cells), "retained_units": sum(retained.values()), "thresholds": qc,
                    "unit": "cell" if single else "sample", "status_counts": dict(Counter(r["status"] for r in cells.values())),
                    "samples_sha256": _sha(tables["samples.tsv"]), "cells_sha256": _sha(tables["cells.tsv"])}
    return groups, libraries


def _pathways(record, allowed, gene_sets, backgrounds, results, tables):
    tables["gene_sets.tsv"] = _table(["pathway", "member_ids"],
                                    ((k, ";".join(sorted(v))) for k, v in sorted(gene_sets.items())))
    tables["background.tsv"] = _table(["cell_type", "gene_id", "eligible", "selected_direction"],
                                      ((k, gene, int(gene in members), members.get(gene)) for k, members in sorted(backgrounds.items())
                                       for gene in sorted(allowed)))
    results.sort(key=lambda r: (r["cell_type"], r["q_value"] if r["q_value"] is not None else 2, r["pathway"], r["direction"]))
    tables["enrichment.tsv"] = _records(ORA, results)
    tables["enrichment.svg"] = rna_plots.enrichment(results)
    if not gene_sets:
        return
    record["gene_sets"].update(count=len(gene_sets), members_sha256=_sha(tables["gene_sets.tsv"]))
    record["background"] = {"source": "explicit" if "background" in record["input_sha256"] else "all_mapped",
                            "candidates": len(allowed), "members_sha256": _digest([sorted(allowed), *[(k, sorted(v)) for k, v in backgrounds.items()]]),
                            "eligible": {k: len(v) for k, v in backgrounds.items()}}
    tested = sum(row["status"] == "tested" for row in results)
    record["selection"]["selected_sha256"] = _digest((k, g, v[g]) for k, v in backgrounds.items()
                                                      for g in sorted(v) if v[g])
    record["enrichment"] = {"test": "hypergeometric upper tail", "correction": "BH across both directions within cell type",
                            "tested": tested, "status": "tested" if tested else "no_testable_sets",
                            "results_sha256": _sha(tables["enrichment.tsv"]),
                            "inputs_sha256": execution.digest([record[k] for k in ("mapping", "gene_sets", "background", "selection")])}


class _Pathways:
    """Single implementation for full import and release-driven rematerialization."""

    def __init__(self, record, allowed, gene_sets, reuse):
        self.record, self.allowed, self.gene_sets, self.reuse = record, allowed, gene_sets, reuse
        self.backgrounds, self.results, self.ora = {}, [], {}
        self.ranks, self.tests, self.groups = [], [], {}
        if not gene_sets:
            return
        self.members = execution.digest({k: sorted(v) for k, v in gene_sets.items()})
        self.context = execution.digest([record["gene_sets"]["name"], record["mapping"], sorted(allowed)])
        source = resources.files("biomount").joinpath("_analysis")
        self.code = [_sha(source.joinpath(name).read_text(encoding="utf-8")) for name in ("rna_stats.py", "rna_gsea.py")]
        self.selection = {k: v for k, v in record["selection"].items() if k != "selected_sha256"}

    def add(self, cell, summary, rows):
        if not self.gene_sets:
            return
        base = [self.context, summary]
        context = execution.digest([self.code[0], base, self.selection])
        key = execution.digest([context, self.members])
        reusable = self.reuse and self.reuse.hypotheses("enrichment", cell, context, self.gene_sets)
        universe, hits = rna_stats.enrichment(rows, self.gene_sets, self.allowed, self.selection, reusable=reusable)
        self.backgrounds[cell] = universe
        self.results.extend(hits)
        tested = sum(r["status"] == "tested" for r in hits)
        self.ora[cell] = {"tested": tested, "status": "tested" if tested else "no_testable_sets",
                          "inputs_sha256": key, "context_sha256": context,
                          "results_sha256": _sha(_records(ORA, hits))}
        if "gsea" not in self.record:
            return
        params = self.record["gsea"]["settings"]
        context = execution.digest([self.code, base, params])
        key = execution.digest([context, self.members])
        cached = self.reuse and self.reuse.get("gsea", cell, key)
        if cached:
            info, ranks, tests = cached
        else:
            reusable = self.reuse and self.reuse.hypotheses("gsea", cell, context, self.gene_sets)
            info, ranks, tests = rna_gsea.analyze(rows, self.allowed, self.gene_sets, params, reusable=reusable)
        info.update(inputs_sha256=key, context_sha256=context, ranks_sha256=_sha(_table(rna_gsea.RANKS, ranks)),
                    results_sha256=_sha(_records(rna_gsea.FIELDS, tests)))
        self.groups[cell] = info
        self.ranks.extend(ranks)
        self.tests.extend(tests)

    def write(self, tables):
        tables["ranks.tsv"] = _table(rna_gsea.RANKS, self.ranks)
        tables["gsea.tsv"] = _records(rna_gsea.FIELDS, self.tests)
        tables["gsea.svg"] = rna_plots.gsea(self.tests)
        if "gsea" in self.record:
            self.record["gsea"].update(groups=self.groups, tested=sum(g["tested"] for g in self.groups.values()),
                                       results_sha256=_sha(tables["gsea.tsv"]), ranks_sha256=_sha(tables["ranks.tsv"]))
        _pathways(self.record, self.allowed, self.gene_sets, self.backgrounds, self.results, tables)
        if self.gene_sets:
            self.record["enrichment"]["groups"] = self.ora


def recompute_pathways(record, tables, gene_sets, cache):
    from .rna_tools import _rows, _typed
    allowed = {r["gene_id"] for r in _rows(tables["background.tsv"])}
    if len(allowed) != record["background"]["candidates"]:
        raise ValueError("incomplete gene background for pathway refresh")
    pathway = _Pathways(record, allowed, gene_sets, cache)
    groups = record["differential"]["groups"]
    for cell, group in groupby(_rows(tables["differential.tsv"]), key=lambda r: r["cell_type"]):
        rows = [_typed(r) for r in group]
        if cell in pathway.ora or cell not in groups or _sha(_records(DIFF, rows)) != groups[cell]["results_sha256"]:
            raise ValueError("differential results disagree with the group being reused")
        pathway.add(cell, groups[cell], rows)
    if pathway.ora.keys() != groups.keys():
        raise ValueError("missing differential group for pathway refresh")
    pathway.write(tables)
    if "interaction_gsea" in record:
        from . import rna_interaction
        rna_interaction.pathways(record, tables, allowed, gene_sets, cache)


def finish(record, tables):
    tables["summary.md"] = _summary(record)
    record["tables_sha256"] = {k: _sha(v) for k, v in tables.items()}
    return record, tables


def materialize(record, samples, cells, qc, features, mt_genes, counts, allowed, gene_sets, reuse=None, extra=None):
    tables = dict(extra or {})
    groups, libraries = _libraries(record, samples, cells, qc, counts, tables)
    tables["qc.svg"] = rna_plots.qc(cells, qc)
    tables["features.tsv"] = _table(["feature_id", "symbol", "gene_id"], features)
    tables["counts.tsv"] = _table(["feature_id", *(r["library_id"] for r in libraries)],
                                  ([f, *(r["counts"][f] if r["retained_units"] else None for r in libraries)]
                                   for f, _, _ in features))
    record["expression"] = {"features": len(features), "mt_features": mt_genes, "libraries": len(libraries),
                            "usable": sum(r["status"] == "ok" for r in libraries),
                            "features_sha256": _digest((f, symbol) for f, symbol, _ in features),
                            "libraries_sha256": _sha(tables["libraries.tsv"]), "counts_sha256": _sha(tables["counts.tsv"])}
    summaries, plots = {}, []
    pathway = _Pathways(record, allowed, gene_sets, reuse)
    sensitivity = None
    if "sensitivity" in record:
        from .rna_sensitivity import Sensitivity
        sensitivity = Sensitivity(record, features, reuse)
    diff = io.StringIO()
    diff.write("\t".join(DIFF) + "\n")
    if record["design"]:
        context = _model_context(record, qc, features)
        if reuse:
            reuse.select(record["id"])
        for cell_type, group in groups.items():
            key = _group_input(context, group)
            cached = reuse and reuse.get("differential", cell_type, key)
            summary, rows = cached or rna_stats.differential(group, features, record["design"])
            if cached:
                labels = {f: (symbol, gene) for f, symbol, gene in features}
                for row in rows:
                    row["symbol"], row["gene_id"] = labels[row["feature_id"]]
            rows.sort(key=lambda r: (r["q_value"] if r["q_value"] is not None else 2, r["feature_id"]))
            text = _records(DIFF, rows)
            diff.write(text.partition("\n")[2])
            summary.update(inputs_sha256=key, results_sha256=_sha(text))
            summaries[cell_type] = summary
            if summary["tested"] and len(plots) < 6:
                plots.append(rna_plots.effects(cell_type, rows, record["design"]))
            pathway.add(cell_type, summary, rows)
            if sensitivity:
                sensitivity.add(cell_type, group, summary, rows)
        record["differential"] = {"groups": summaries, "results_sha256": _sha(diff.getvalue()),
                                  "tested": sum(r["tested"] for r in summaries.values())}
    tables["differential.tsv"] = diff.getvalue()
    tables["differential.svg"] = rna_plots.differential(plots, summaries)
    pathway.write(tables)
    if sensitivity:
        sensitivity.write(tables)
    if "interactions" in record:
        from . import rna_interaction
        rna_interaction.analyze(record, groups, features, tables, reuse)
        if "interaction_gsea" in record:
            rna_interaction.pathways(record, tables, allowed, gene_sets, reuse)
    return finish(record, tables)[1]


def _md(label):
    return "`" + str(label).replace("`", "ˋ").replace("|", "｜") + "`"


def _summary(r):
    qc, expr, ref = r["qc"], r["expression"], r["reference"]
    lines = [f'# {_md(r["id"])} · RNA', "", f'{_md(r["assay"])} · {_md(ref["assembly"])} · {_md(ref["name"])} '
             f'{_md(ref["release"])} · {_md(r["pipeline_version"])}', "",
             f'{qc["samples"]} 个样本，{qc["donors"]} 名供体，保留 {qc["retained_units"]}/{qc["input_units"]} '
             f'个计数列。{expr["usable"]}/{expr["libraries"]} 个供体分组达到覆盖要求。', "",
             "[样本质控](samples.tsv) · [供体与分组](libraries.tsv) · [原始汇总计数](counts.tsv) · "
             "[基因映射](features.tsv) · [参数与来源](record.json)", ""]
    if "derivation" in r:
        d = r["derivation"]
        lines += [f'通路来源策略 {_md(d["recipe"]["parameters"]["mode"])}，当前状态 {_md(d["status"])}。',
                  "[版本与派生规则](recipe.json) · [映射与排除原因](members.tsv) · [基因集](pathways.gmt)", ""]
        if d["status"] == "blocked":
            lines += [f'**本次更新无法核对，下方沿用已采纳的通路结果。** {_md(d["reason"])}', ""]
            if "mapping_issues" in d:
                lines += ["[查看候选版本中未映射及一对多的注释](mapping-issues.tsv)", ""]
        if d["status"] == "candidate":
            lines += ["**以下为候选通路结果，尚未采纳。**", ""]
    elif "gene_sets" in r:
        lines += ["外部 GMT 版本已固定，上游数据库更新尚未追踪。", ""]
    if r["assay"] == "single-cell":
        lines += ["[逐细胞质控](cells.tsv)保留未通过的条码。通过质控的细胞按供体、条件、细胞类型汇总。"
                  "缺少细胞的组在计数矩阵中留空。细胞注释、双细胞与环境 RNA 处理由输入方提供。", ""]
    lines += ["![计数深度、检出基因与线粒体占比](qc.svg)", ""]
    if r["mapping"]["unmapped"]:
        lines += [f'有 {r["mapping"]["unmapped"]} 个特征缺少一对一映射，已从通路背景中排除。', ""]
    design = r["design"]
    if not design:
        return "\n".join(lines + ["未指定比较，仅提供描述性汇总。", ""])
    test = (f'{design["engine"]} {design["test"]} 检验，采用 {design["normalization"]} 归一化。效应为模型估计的 log₂ 倍数变化。'
            if "runtime" in design else "双侧置换检验。效应为两组 log₂(1 + CPM) 均值之差。")
    lines += [f'## {_md(design["numerator"])} 减 {_md(design["denominator"])}', "",
              f'以供体为单位做{"配对" if design["paired"] else "独立组"}{test}按细胞类型对全部受检基因做 BH 校正。'
              "结果仅供探索，需复查分组、批次与组成偏差。", "",
              "| 分组 | 分子组供体 | 分母组供体 | 受检基因 | 置换次数 | 状态 |", "|---|---:|---:|---:|---:|---|"]
    for key, g in r["differential"]["groups"].items():
        lines.append(f'| {_md(key)} | {g["n_numerator"]} | {g["n_denominator"]} | {g["tested"]} | '
                     f'{g["permutations"]} | {_md(g["status"])} |')
    lines += ["", "[差异表与未检验原因](differential.tsv)", ""]
    for key, g in r["differential"]["groups"].items():
        if "formula" in g:
            lines += [f'- {_md(key)} 使用 {_md(g["formula"])}，拟合方式为 {_md(g["fit"])}。']
        if g.get("method") == "sampled":
            lines += [f'- {_md(key)} 使用固定种子的抽样置换，采用加一校正。']
        elif g.get("method") == "exact":
            numerator = 2 if g["n_numerator"] == g["n_denominator"] else 1
            floor = numerator / g["permutations"]
            if floor > 0.05:
                lines += [f'- {_md(key)} 的供体数限制了检验分辨率，双侧 p 值下限为 {floor:.4g}。']
        if g.get("incomplete_pairs"):
            lines += [f'- {_md(key)} 有 {g["incomplete_pairs"]} 名供体仅一侧达到覆盖要求，未纳入配对检验。']
    lines += ["", "![效应量与校正后的显著性](differential.svg)", ""]
    if "sensitivity" in r:
        options = r["sensitivity"]["settings"]
        lines += ["## 方法与供体敏感性", "",
                  f'采用 {_md(options["methods"])}，每种方法与每次拟合分别做组内 BH 校正，'
                  f'判定阈值为 q ≤ {options["max_q"]}。不同效应尺度只比较方向，未检验不视为阴性。', "",
                  "[完整拟合](methods.tsv) · [逐基因稳定性](stability.tsv)", ""]
        if options["leave_one_donor_out"]:
            lines += ["[逐次去掉一名供体](leave-one-out.tsv)，配对设计同时移除两侧。", ""]
        lines += ["| 分组 | 完整数据共同参检 | 各方法均过线 | 其中全程参检 | 其中方向稳定 | 其中始终过线 |",
                  "|---|---:|---:|---:|---:|---:|"]
        for cell, g in r["sensitivity"]["groups"].items():
            lines += [f'| {_md(cell)} | {g["common_tested"]} | {g["shared_significant"]} | {g["shared_all_tested"]} | '
                      f'{g["shared_direction_retained"]} | {g["shared_significance_retained"]} |']
        lines.append("")
    if "interactions" in r:
        info = r["interactions"]
        lines += ["## 条件与细胞类型交互", "",
                  "对同一供体同一条件的两类细胞计算 log₂(1 + CPM) 差值，再比较条件。"
                  "置换以供体为单位，所有预设比较和受检基因共同做 BH 校正。", "",
                  "[差中之差、标准误与检验](interactions.tsv)", "",
                  "| 比较 | 左侧 | 右侧 | 分子组供体 | 分母组供体 | 受检基因 | 状态 |",
                  "|---|---|---|---:|---:|---:|---|"]
        for name, (left, right) in info["pairs"].items():
            g = info["groups"][name]
            lines.append(f'| {_md(name)} | {_md(left)} | {_md(right)} | {g["n_numerator"]} | '
                         f'{g["n_denominator"]} | {g["tested"]} | {_md(g["status"])} |')
        lines.append("")
        if "interaction_gsea" in r:
            lines += ["用[交互效应排序](interaction-ranks.tsv)做[预排序通路分析](interaction-gsea.tsv)，"
                      "对所有比较和受检通路联合做 BH 校正。此处检验基因集富集，零分布按基因集大小匹配。", ""]
    if "gene_sets" in r:
        params = r["selection"]
        lines += [f'## {_md(r["gene_sets"]["name"])} · {_md(r["gene_sets"]["release"])}', "",
                  f'选取 q ≤ {params["max_q"]} 且绝对效应 ≥ {params["min_delta"]} 的非零效应基因。'
                  "背景限于成功映射并实际检验的基因。每个细胞类型内对上下调通路联合做 BH 校正。"
                  "富集反映集合重叠，不能据此判定通路活性。", "",
                  "[通路成员](gene_sets.tsv) · [实际背景](background.tsv) · [富集和命中基因](enrichment.tsv)", "",
                  "![富集概览](enrichment.svg)", ""]
    if "gsea" in r:
        options = r["gsea"]["settings"]
        lines += ["## 按细胞类型做预排序 GSEA", "",
                  f'以 {_md(options["metric"])} 排序，纳入背景内所有受检基因。集合大小限 '
                  f'{options["min_size"]} 到 {options["max_size"]}。每种大小最多 {options["permutations"]} '
                  f'次基因集置换，种子 {options["seed"]}。按同方向零分布计算 NES 和 p，组内 BH 校正。'
                  "并列分数按基因 ID 排序，较多并列可能影响方向。不能从组内富集推断组间差异。", "",
                  "[基因排名](ranks.tsv) · [ES、NES、核心基因与未检验原因](gsea.tsv)", "",
                  "| 分组 | 排序基因 | 额外并列 | 受检通路 |", "|---|---:|---:|---:|"]
        for key, g in r["gsea"]["groups"].items():
            lines.append(f'| {_md(key)} | {g["ranked"]} | {g["tied_excess"]} | {g["tested"]} |')
        lines += ["", "![各分组的通路富集方向与组内 BH q](gsea.svg)", ""]
    return "\n".join(lines)
