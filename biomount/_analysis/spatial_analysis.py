"""Deterministic classic Visium tables and descriptive statistics shared by MCP and snapshots."""

import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from importlib import resources
from statistics import median
from typing import NamedTuple, Optional

from .fetch import LocalMiss

TSV = "text/tab-separated-values"
VIEWS = {"summary.md": "text/markdown", "map.html": "text/html", "spots.tsv": TSV, "regions.tsv": TSV,
         "genes.tsv": TSV, "expression.tsv": TSV}
STATS = ["spots", "measured", "missing", "zero_depth", "positive_depth", "total_umi"]
GENE = ["feature_id", "symbol", *STATS, "gene_umi", "detected", "detection_fraction", "pooled_cp10k"]
MORAN = ["moran_i", "status", "n", "edges", "isolates"]
OFFSETS = ((0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1))


class Spot(NamedTuple):
    barcode: str
    in_tissue: int
    array_row: int
    array_col: int
    x: float
    y: float
    region_id: Optional[str]
    umi: Optional[int]
    detected_genes: Optional[int]
    mt_umi: Optional[int]
    counts: tuple


def _tsv(columns, rows):
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    writer.writerows(rows)
    return out.getvalue()


def _sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def read_spots(text):
    rows = csv.reader(io.StringIO(text), delimiter="\t")
    next(rows)
    for row in rows:
        yield Spot(row[0], *map(int, row[1:4]), *(int(v) if v.isdecimal() else float(v) for v in row[4:6]), row[6] or None,
                   *(int(v) if v else None for v in row[7:10]), tuple(int(v) if v else None for v in row[10:]))


def coverage(spots):
    measured = [s.umi for s in spots if s.umi is not None]
    zero = measured.count(0)
    return {"spots": len(spots), "measured": len(measured), "missing": len(spots) - len(measured),
            "zero_depth": zero, "positive_depth": len(measured) - zero, "total_umi": sum(measured) if measured else None}


def _qc(spots):
    measured = [s for s in spots if s.umi is not None]
    return {**coverage(spots),
            "median_umi": median(s.umi for s in measured) if measured else None,
            "median_detected_genes": median(s.detected_genes for s in measured) if measured else None}


def groups(spots):
    buckets = defaultdict(list)
    for spot in spots:
        buckets[spot.region_id].append(spot)
    for key in sorted(buckets, key=lambda k: (k is None, k)):
        yield key, buckets[key]


def expression(spots, feature, index):
    stats = coverage(spots)
    counts = [s.counts[index] for s in spots if s.umi is not None]
    positive = stats["positive_depth"]
    detected = sum(n > 0 for n in counts)
    return {"feature_id": feature["id"], "symbol": feature["symbol"], **stats,
            "gene_umi": sum(counts) if counts else None, "detected": detected if counts else None,
            "detection_fraction": detected / positive if positive else None,
            "pooled_cp10k": 10000 * sum(counts) / stats["total_umi"] if positive else None}


def neighbors(center, grid):
    for dr, dc in OFFSETS:
        key = center.array_row + dr, center.array_col + dc
        if key in grid:
            yield grid[key]


def graph(spots):
    """Binary, symmetric first ring on the Visium array. Never bridge missing positions."""
    points = [s for s in spots if s.umi]
    grid = {(s.array_row, s.array_col): i for i, s in enumerate(points)}
    edges = [(i, j) for i, s in enumerate(points) for j in neighbors(s, grid) if i < j]
    connected = sorted({i for edge in edges for i in edge})
    remap = {old: new for new, old in enumerate(connected)}
    return ([points[i] for i in connected], [(remap[i], remap[j]) for i, j in edges], len(points) - len(connected))


def moran(network, index):
    spots, edges, isolates = network
    n = len(spots)
    result = {"moran_i": None, "n": n, "edges": len(edges), "isolates": isolates}
    if not edges or n < 3:
        return {**result, "status": "no_edges" if not edges else "too_few_spots"}
    values = [math.log1p(10000 * s.counts[index] / s.umi) for s in spots]
    if min(values) == max(values):
        return {**result, "status": "constant"}
    mean = math.fsum(values) / n
    z = [v - mean for v in values]
    cross = math.fsum(z[i] * z[j] for i, j in edges)
    value = (n / len(edges)) * cross / math.fsum(d * d for d in z)
    return {**result, "moran_i": round(value, 12), "status": "ok"}


def _table(columns, rows):
    return _tsv(columns, ([r[k] for k in columns] for r in rows))


def _summary(record):
    count = (record.get("regions") or {}).get("annotated_spots", 0)
    n = record["tissue_spots"]
    lines = [f"# Visium · {record['id']}", "", f"组织内点 {n} / {record['total_spots']} · 已标注 {count} · 未标注 {n-count}", "",
             "[交互切片图](map.html) · [位置与质控](spots.tsv) · [区域覆盖](regions.tsv) · [基因统计](genes.tsv) · "
             "[区域表达](expression.tsv) · [参考版本与来源](record.json)", "",
             "坐标为全分辨率像素，左上角为原点，x 向右，y 向下。区域统计限于组织内点，空区域表示未标注。", ""]
    if "registration" in record:
        lines += ["[逐点配准坐标](coordinates.tsv) 保留原像素及变换后的 x、y。切片图、邻接和自相关仍使用原生坐标与阵列。", ""]
    expr = record.get("expression")
    if not expr:
        lines.append("没有导入表达矩阵。空计数和空表表示缺少观测。")
    else:
        qc = expr["tissue_qc"]
        lines += [f"表达面板包含 {len(expr['features'])} 个基因。质控分母覆盖输入矩阵的 {expr['gex_features']} 个 RNA 特征。",
                  f"组织内测得 {qc['measured']} 个点，未测 {qc['missing']} 个，零深度 {qc['zero_depth']} 个。", "",
                  "计数列按特征 ID 命名。空值表示未测，0 表示测量值为零。检测率仅使用有正深度的点。",
                  "pooled_cp10k 是区域内该基因 UMI 总数除以 RNA UMI 总数，再乘一万。",
                  "Moran’s I 使用 log1p(CP10K) 和六邻接二元权重，排除零深度及孤立点。"
                  "未做显著性检验。统计量仅描述这张切片。"]
    return "\n".join(lines) + "\n"


def materialize(record, positions, assignments, meta, observations):
    """Store small evidence fields and hash-bound TSVs, never the whole input count matrix."""
    from .local.projections import _digest
    panel = meta["features"] if meta else []
    missing = [None] * (3 + len(panel))
    spots = []
    for barcode, coords in sorted(positions.items()):
        umi, detected, mt, *counts = observations.get(barcode, missing)
        spots.append(Spot(barcode, *coords, assignments.get(barcode), umi, detected, mt, tuple(counts)))
    tissue = [s for s in spots if s.in_tissue]
    tables = {}
    columns = [*Spot._fields[:-1], *("umi:" + g["id"] for g in panel)]
    tables["spots.tsv"] = _tsv(columns, ((*s[:-1], *s.counts) for s in spots))
    if "registration" in record:
        from .spatial_frames import positions as registered
        tables["coordinates.tsv"] = registered(record["registration"], spots)
    regions, by_region = [], []
    for key, subset in groups(tissue):
        regions.append({"region_id": key, **_qc(subset)})
        by_region.extend({"region_id": key, **expression(subset, gene, j)} for j, gene in enumerate(panel))
    tables["regions.tsv"] = _table(["region_id", *STATS, "median_umi", "median_detected_genes"], regions)
    tables["expression.tsv"] = _table(["region_id", *GENE], by_region)
    network = graph(tissue)
    grid = {(s.array_row, s.array_col): s.barcode for s in spots}
    links = sorted((s.barcode, b) for s in spots for b in neighbors(s, grid) if s.barcode < b)
    record["neighborhood"] = {"definition": "binary_visium_first_ring.v1", "array_offsets": list(map(list, OFFSETS)),
                              "scope": "all_array_positions", "vertices": len(spots),
                              "edges": len(links), "edges_sha256": _digest(links)}
    genes = [{**expression(tissue, gene, j), **moran(network, j)} for j, gene in enumerate(panel)]
    tables["genes.tsv"] = _table([*GENE, *MORAN], genes)
    if meta:
        nodes, edges, isolates = network
        active = {"scope": "positive_depth_in_tissue_without_isolates", "vertices": len(nodes),
                  "edges": len(edges), "isolates": isolates,
                  "edges_sha256": _digest(sorted((nodes[i].barcode, nodes[j].barcode) for i, j in edges))}
        # Stable keyed fields let a read receipt cite one statistic, independent of table order.
        record["gene_stats"] = {g["feature_id"]: g for g in genes}
        record["expression"] = {**meta, "moran_graph": active, "tissue_qc": _qc(tissue), "genes_sha256": _sha(tables["genes.tsv"]),
                                "tissue_mask_sha256": record["tissue_mask_sha256"]}
        if record["regions"]:
            record["regional_expression"] = {
                "assignments_sha256": record["regions"]["assignments_sha256"],
                "annotated_positive_depth": sum(bool(s.umi and s.region_id) for s in tissue),
                "table_sha256": _sha(tables["expression.tsv"])}
    tables["summary.md"] = _summary(record)
    template = resources.files("biomount").joinpath("data").joinpath("visium.html").read_text(encoding="utf-8")
    data = {"id": record["id"], "frame": record["frame"]["id"], "diameter": record["scale"]["spot_diameter_fullres"],
            "panel": panel, "spots": spots, "table": _sha(tables["spots.tsv"])}
    # The only insertion is inert JSON. Never let provider text close the script element.
    tables["map.html"] = template.replace("__VISIUM_DATA__", json.dumps(data, separators=(",", ":")).replace("<", "\\u003c"))
    record["tables_sha256"] = {name: _sha(body) for name, body in tables.items()}
    return tables


def select_gene(record, key):
    if not record.get("expression"):
        raise LocalMiss("This section has no expression matrix.")
    panel = record["expression"]["features"]
    for i, gene in enumerate(panel):
        if gene["id"] == key:
            return i, gene
    for i, gene in enumerate(panel):
        if gene["symbol"] == key and gene["unique_symbol"]:
            return i, gene
    raise LocalMiss("Gene absent from the selected panel or ambiguous. Use a feature ID from spatial_qc.")
