"""Paged selections over the same typed values as the frozen RNA tables."""

import io

from .assemblies import ToolInputError, assembly_name
from .fetch import LocalMiss
from .local import rna, rna_index
from . import rna_interaction, rna_sensitivity
from .rna_analysis import CELL, LIBRARY, DIFF, ORA
from .rna_gsea import FIELDS as GSEA
from .tools import table, validate_local

INTEGER = {"total_counts", "detected_genes", "input_units", "retained_units", "n_numerator", "n_denominator",
           "universe_size", "set_size", "in_background", "selected", "hits", "same_sign", "permutations", "passes",
           "full_tested", "full_passes", "fits", "tested", "shared_significant", "all_tested", "direction_retained",
           "significance_retained"}
NUMBER = {"mt_fraction", "cell_fraction", "delta_log2_cpm", "se", "p_value", "q_value", "log2_fold_change", "statistic",
          "es", "nes", "delta_delta_log2_cpm", "effect", "primary_effect", "primary_q"}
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


def _page(tables, name, filters, features, start, end, columns=None):
    if isinstance(tables, rna_index.Tables):
        return tables.page(name, filters, features, start, end, columns)
    page, total = [], 0
    for row in _rows(tables[name]):
        if features and row["feature_id"] not in features:
            continue
        if all(row[k] == v for k, v in filters.items()):
            if start <= total < end:
                page.append({k: row[k] for k in columns} if columns else row)
            total += 1
    return page, total


def _expression(tables, filters, features, n_features, start, end):
    libraries = [_typed(row) for row in _rows(tables["libraries.tsv"])
                 if all(row[k] == v for k, v in filters.items() if k in LIBRARY)]
    n = len(libraries)
    total = (len(features) if features else n_features) * n
    if start >= total:
        return [], total
    first, stop = start // n, (min(total, end) + n - 1) // n
    labels, count = _page(tables, "features.tsv", {}, features, first, stop)
    chosen = libraries[start % n:((end-1) % n)+1] if stop - first == 1 and end <= total else libraries
    columns = ["feature_id", *(r["library_id"] for r in chosen)]
    values, count_rows = _page(tables, "counts.tsv", {}, features, first, stop, columns)
    if count != count_rows or count * n != total or len(labels) != len(values):
        raise ValueError("RNA feature and count indexes disagree")
    page = []
    for i, (row, counts) in enumerate(zip(labels, values), first):
        if row["feature_id"] != counts["feature_id"]:
            raise ValueError("misaligned RNA feature and count rows")
        for lib in libraries[max(0, start - i*n):end - i*n]:
            count = counts[lib["library_id"]]
            raw = int(count) if count else None
            page.append({**_typed(row), **{k: v for k, v in lib.items() if k in EXPR}, "raw_count": raw,
                         "cpm": 1_000_000 * raw / lib["total_counts"] if raw is not None else None})
    return page, total


def _analysis(record, args, meta):
    analysis = args.get("analysis", "primary")
    meta["analysis"] = analysis
    if analysis == "primary":
        return "differential.tsv", DIFF
    if analysis == "interactions":
        if "interactions" not in record:
            raise LocalMiss("No donor interaction analysis configured.")
        meta["interactions"] = record["interactions"]
        return "interactions.tsv", rna_interaction.FIELDS
    if "sensitivity" not in record:
        raise LocalMiss("No sensitivity analysis configured.")
    meta["sensitivity"] = record["sensitivity"]["settings"]
    filename = analysis + ".tsv"
    return filename, rna_sensitivity.TABLES[filename]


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
                                                     "pathway", "direction", "engine", "comparison", "omitted_donor")}
    if "gene" in args and "genes" in args:
        raise ToolInputError("choose gene or genes")
    wanted = [args["gene"]] if "gene" in args else args.get("genes", [])
    features = None
    if wanted:
        features = (tables.resolve(wanted) if isinstance(tables, rna_index.Tables)
                    else {_feature(tables, k) for k in wanted})
        if len(features) != len(wanted):
            raise ToolInputError("genes resolve to duplicate feature IDs")
    meta = {"study": key, "assembly": record["reference"]["assembly"], "assay": record["assay"]}
    if name in ("rna_differential", "pathway_enrichment"):
        groups = record["differential"]["groups"]
        meta.update(design=record["design"], groups={k: v for k, v in groups.items()
                                                    if "cell_type" not in filters or k == filters["cell_type"]})
    if name == "pathway_enrichment":
        method = args.get("method", "ora")
        if method == "interaction-gsea" and "interaction_gsea" not in record:
            raise LocalMiss("No ranked interaction pathways configured.")
        if method == "gsea" and "gsea" not in record:
            raise LocalMiss("The study has no preranked GSEA. Configure gsea during import.")
        meta.update(method=method, gene_sets=record["gene_sets"], background=record["background"])
        if method == "interaction-gsea":
            meta.update(interaction_gsea=record["interaction_gsea"], pairs=record["interactions"]["pairs"])
        elif method == "gsea":
            meta.update(gsea=record["gsea"])
        else:
            meta.update(selection=record["selection"], enrichment=record["enrichment"])
    start = args.get("offset", 0)
    end = start + args.get("limit", 100)
    if name == "rna_expression":
        fields = EXPR
        page, total = _expression(tables, filters, features, record["expression"]["features"], start, end)
    else:
        if name == "rna_differential":
            filename, fields = _analysis(record, args, meta)
        elif name == "pathway_enrichment":
            filename, fields = {"gsea": ("gsea.tsv", GSEA), "ora": ("enrichment.tsv", ORA),
                                "interaction-gsea": ("interaction-gsea.tsv", rna_interaction.PATHWAYS)}[method]
        else:
            filename, fields = {"scrna_cells": ("cells.tsv", CELL), "scrna_composition": ("libraries.tsv", LIBRARY)}[name]
        if filters.keys() - set(fields):
            raise ToolInputError("incompatible filter for the selected analysis")
        raw, total = _page(tables, filename, filters, features, start, end)
        page = [_typed(r) for r in raw]
    if not total:
        raise LocalMiss("No matching observations in this study.")
    return table(page, args.get("format"), fields, **meta, total_matches=total, next_offset=end if total > end else None)
