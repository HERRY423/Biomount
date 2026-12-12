"""Stream 10x GEX counts into per-barcode QC and a bounded, explicitly selected panel."""

from collections import Counter

from . import tenx
from .projections import _digest, _label

MAX_PANEL = 64
ROLES = tenx.ROLES


def _aggregate(features, barcodes, dims, entries, requested, positions):
    nf, nb = len(features), len(barcodes)
    if not nf or not nb or len(dims) != 3 or dims[:2] != (nf, nb) or not 0 <= dims[2] <= nf * nb:
        raise ValueError("matrix dimensions must match features and barcodes")
    return summarize(features, barcodes, tenx.coordinates(dims, entries), requested, positions)


def summarize(features, barcodes, checked_entries, requested, positions):
    """The caller checks all coordinates and raw counts before counting any RNA feature."""
    if not barcodes or len(set(barcodes)) != len(barcodes) or not set(barcodes) <= positions.keys():
        raise ValueError("matrix barcodes must be unique and present in this section")
    genes = {}
    for i, (ident, name, kind) in enumerate(features):
        if _label(kind) == "Gene Expression":
            if _label(ident) in genes:
                raise ValueError("duplicate Gene Expression feature ID")
            genes[ident] = (i, _label(name))
    if not genes:
        raise ValueError("matrix has no Gene Expression features")
    symbols = Counter(v[1] for v in genes.values())
    selected = set()
    for key in requested:
        if key in genes:
            selected.add(key)
        elif symbols[key] == 1:
            selected.add(next(k for k, (_, name) in genes.items() if name == key))
        else:
            raise ValueError("absent or ambiguous expression gene, select a unique feature ID")
    if len(selected) != len(requested):
        raise ValueError("duplicate selected Gene Expression feature")
    panel = [{"id": k, "symbol": genes[k][1], "unique_symbol": symbols[genes[k][1]] == 1}
             for k in sorted(selected)]
    column = {genes[g["id"]][0]: k + 3 for k, g in enumerate(panel)}
    rna = {i for i, name in genes.values()}
    mt = {i for i, name in genes.values() if name.upper().startswith("MT-")}
    values = [[0, 0, 0 if mt else None] + [0] * len(panel) for _ in barcodes]
    for i, j, count in checked_entries:
        if i not in rna or not count:
            continue
        row = values[j]
        row[0] += count
        row[1] += 1
        if i in mt:
            row[2] += count
        if i in column:
            row[column[i]] = count
    observed = dict(zip(barcodes, values))
    meta = {"features": panel, "gex_features": len(genes), "mt_features": len(mt), "matrix_spots": len(barcodes),
            "features_sha256": _digest(sorted((k, v[1]) for k, v in genes.items())),
            "measured_barcodes_sha256": _digest(sorted(observed)),
            "panel_and_qc_sha256": _digest(sorted(observed.items()))}
    return meta, observed


def panel(spec):
    requested = spec.get("expression_genes")
    if not isinstance(requested, list) or not 1 <= len(requested) <= MAX_PANEL:
        raise ValueError(f"expression_genes requires 1–{MAX_PANEL} feature IDs or unique symbols")
    return [_label(k) for k in requested]


def read(paths, spec, positions):
    roles = ROLES.intersection(paths)
    if not roles and "expression_genes" not in spec:
        return None, {}
    if roles not in (tenx.MEX, {"matrix_h5"}):
        raise ValueError("provide matrix, barcodes and features together or a single matrix_h5")
    requested = panel(spec)

    def consume(*args):
        return _aggregate(*args, requested, positions)
    return tenx.read(paths, spec["assembly"], consume)
