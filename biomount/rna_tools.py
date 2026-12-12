"""Paged selections over the same typed values as the frozen RNA tables."""

import io

from .assemblies import ToolInputError, assembly_name
from .fetch import LocalMiss
from .local import rna
from .rna_analysis import CELL, LIBRARY, DIFF, ORA
from .rna_gsea import FIELDS as GSEA
from .tools import table, validate_local

INTEGER = {"total_counts", "detected_genes", "input_units", "retained_units", "n_numerator", "n_denominator",
           "universe_size", "set_size", "in_background", "selected", "hits", "same_sign", "permutations"}
NUMBER = {"mt_fraction", "cell_fraction", "delta_log2_cpm", "se", "p_value", "q_value", "log2_fold_change", "statistic", "es", "nes"}
EXPR = ["feature_id", "symbol", "gene_id", "library_id", "donor_id", "condition", "cell_type", "status",
        "retained_units", "total_counts", "raw_count", "cpm"]


def _rows(text):
    lines = io.StringIO(text)
    fields = next(lines).rstrip("\n").split("\t")
    for line in lines:
        yield dict(zip(fields, line.rstrip("\n").split("\t")))


def _typed(row):
    return {k: None if not v and k != "hit_ids" else int(v) if k in INTEGER else float(v) if k in NUMBER else v
            for k, v in row.items()}


def _feature(tables, key):
    matches = []
    for row in _rows(tables["features.tsv"]):
        if row["feature_id"] == key:
            return key
        if row["symbol"] == key:
            matches.append(row["feature_id"])
    if len(matches) == 1:
        return matches[0]
    raise LocalMiss("Feature absent or symbol ambiguous. Select a feature_id from features.tsv.")


def _expression(tables, filters, n_features, start, end):
    """Page the feature by library product before constructing any per-observation rows."""
    libraries = [_typed(row) for row in _rows(tables["libraries.tsv"])
                 if all(row[k] == v for k, v in filters.items() if k in LIBRARY)]
    n = len(libraries)
    selected = filters.get("feature_id")
    total = n if selected else n_features * n
    page = []
    if start >= total:
        return page, total
    counts = iter(io.StringIO(tables["counts.tsv"]))
    header = next(counts).rstrip("\n").split("\t")
    offset = 0
    for features, line in zip(_rows(tables["features.tsv"]), counts):
        if selected and features["feature_id"] != selected:
            continue
        if start < offset + n:
            values = dict(zip(header, line.rstrip("\n").split("\t")))
            for lib in libraries[max(0, start - offset):end - offset]:
                count = values[lib["library_id"]]
                raw = int(count) if count else None
                page.append({**_typed(features), **{k: v for k, v in lib.items() if k in EXPR}, "raw_count": raw,
                             "cpm": 1_000_000 * raw / lib["total_counts"] if raw is not None else None})
        offset += n
        if offset >= end or selected:
            break
    return page, total


def query(tool, args):
    validate_local(tool, args)
    try:
        key = rna.identifier(args["study"])
        record, tables = rna.study(key, assembly_name(args.get("build")))
    except ValueError as exc:
        raise ToolInputError(str(exc)) from None
    name = tool.name
    if name == "rna_qc":
        return {"study": key, **record}
    if name.startswith("scrna_") and record["assay"] != "single-cell":
        raise LocalMiss("The study has no cell-level evidence.")
    if name == "rna_differential" and not record["design"]:
        raise LocalMiss("No contrast specified for this study.")
    if name == "pathway_enrichment" and "gene_sets" not in record:
        raise LocalMiss("The study has no gene sets.")
    filters = {k: v for k, v in args.items() if k in ("cell_type", "sample_id", "donor_id", "condition", "barcode",
                                                     "pathway", "direction")}
    if "gene" in args:
        filters["feature_id"] = _feature(tables, args["gene"])
    meta = {"study": key, "assembly": record["reference"]["assembly"], "assay": record["assay"]}
    if name in ("rna_differential", "pathway_enrichment"):
        groups = record["differential"]["groups"]
        meta.update(design=record["design"], groups={k: v for k, v in groups.items()
                                                    if "cell_type" not in filters or k == filters["cell_type"]})
    if name == "pathway_enrichment":
        method = args.get("method", "ora")
        if method == "gsea" and "gsea" not in record:
            raise LocalMiss("The study has no preranked GSEA. Configure gsea during import.")
        meta.update(method=method, gene_sets=record["gene_sets"], background=record["background"])
        if method == "gsea":
            meta.update(gsea=record["gsea"])
        else:
            meta.update(selection=record["selection"], enrichment=record["enrichment"])
    start = args.get("offset", 0)
    end = start + args.get("limit", 100)
    if name == "rna_expression":
        fields = EXPR
        page, total = _expression(tables, filters, record["expression"]["features"], start, end)
    else:
        filename, fields = {"scrna_cells": ("cells", CELL), "scrna_composition": ("libraries", LIBRARY),
                            "rna_differential": ("differential", DIFF), "pathway_enrichment": ("enrichment", ORA)}[name]
        if name == "pathway_enrichment" and method == "gsea":
            filename, fields = "gsea", GSEA
        page, total = [], 0
        for row in _rows(tables[filename + ".tsv"]):
            if all(row[k] == v for k, v in filters.items()):
                if start <= total < end:
                    page.append(_typed(row))
                total += 1
    if not total:
        raise LocalMiss("No matching observations in this study.")
    return table(page, args.get("format"), fields, **meta, total_matches=total, next_offset=end if total > end else None)
