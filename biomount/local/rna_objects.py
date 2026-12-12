"""Read raw counts and selected metadata from local, trusted single-cell objects."""

from pathlib import Path

from . import arrays
from .projections import _label
from .rna import _fields, _id, _metadata

ROLES = {"h5ad", "seurat_rds"}
COLUMNS = ["sample_id", "donor_id", "condition", "cell_type"]


def _self_contained(group, h5py, seen):
    if group.id in seen:
        raise ValueError("expected a self-contained H5AD tree")
    seen.add(group.id)
    for key in group:
        if not isinstance(group.get(key, getlink=True), h5py.HardLink):
            raise ValueError("external or symbolic H5AD links are unsupported")
        item = group[key]
        if isinstance(item, h5py.Group):
            _self_contained(item, h5py, seen)
        elif isinstance(item, h5py.Dataset) and (item.is_virtual or item.external):
            raise ValueError("external H5AD storage is unsupported")


def _anndata(path, tmp, options, columns):
    try:
        import h5py
        from importlib.metadata import version
        from anndata.io import read_elem
    except ImportError:
        raise ValueError("install biomount[anndata] for local H5AD import") from None
    layer = options["layer"]
    if "/" in layer:
        raise ValueError("expected X or a single AnnData layer name")
    try:
        with h5py.File(path, "r") as f:
            _self_contained(f, h5py, set())
            obs, var = read_elem(f["obs"]), read_elem(f["var"])
            matrix = f["X"] if layer == "X" else f["layers"][layer]
            storage = arrays.layout(matrix, len(obs), len(var))
        if not obs.index.is_unique or not var.index.is_unique:
            raise ValueError("AnnData requires unique cell and feature IDs matching the matrix")
        labels = [obs[options[k]] for k in columns]
        symbols = var[options["symbol"]] if "symbol" in options else var.index
        if any(v.isna().any() for v in [*labels, symbols, obs.index, var.index]):
            raise ValueError("missing AnnData labels")
        with (tmp / "metadata.tsv").open("w", encoding="utf-8") as out:
            out.write("\t".join(["barcode", *columns]) + "\n")
            for row in zip(obs.index, *labels):
                out.write("\t".join(_id(str(v)) for v in row) + "\n")
        with (tmp / "features.tsv").open("w", encoding="utf-8") as out:
            for gene, symbol in zip(var.index, symbols):
                out.write(_id(str(gene)) + "\t" + _id(str(symbol)) + "\n")
    except (KeyError, OSError, TypeError, AttributeError, IndexError):
        raise ValueError("invalid H5AD, missing raw layer or missing metadata column") from None
    return {"storage": storage, "packages": {key: version(key) for key in ("anndata", "scipy", "numpy", "pandas", "h5py")}}


def convert(paths, spec, record, directory):
    tmp = Path(directory)
    kind, = ROLES.intersection(paths)
    extra = ("symbol", "layer") if kind == "h5ad" else ("assay",)
    supplied = _fields(spec.get("object", {}), (), [*COLUMNS, "batch", *extra])
    columns = COLUMNS + (["batch"] if "batch" in supplied else [])
    options = {"layer": "counts", **{k: k for k in columns}, **{k: _label(v) for k, v in supplied.items()}}
    if kind == "h5ad":
        runtime = _anndata(paths[kind], tmp, options, columns)
    else:
        from ..rna_native import run
        assay = options.setdefault("assay", "RNA")
        runtime = run(tmp, "seurat", str(paths[kind]), assay, *(options[k] for k in columns))
    metadata = _metadata(tmp / "metadata.tsv", ["barcode", *columns])
    samples = {}
    with (tmp / "cells.tsv").open("w", encoding="utf-8") as cells:
        cells.write("barcode\tsample_id\tcell_type\n")
        for barcode, r in metadata.items():
            name = r["sample_id"]
            values = [r["donor_id"], r["condition"]] + ([r["batch"]] if "batch" in columns else [])
            if samples.setdefault(name, values) != values:
                raise ValueError("inconsistent donor, condition or batch within a sample")
            cells.write("\t".join([barcode, name, r["cell_type"]]) + "\n")
    with (tmp / "samples.tsv").open("w", encoding="utf-8") as out:
        out.write("sample_id\tdonor_id\tcondition" + ("\tbatch" if "batch" in columns else "") + "\n")
        for name, values in samples.items():
            out.write("\t".join([name, *values]) + "\n")
    (tmp / "barcodes.tsv").write_text("\n".join(metadata) + "\n", encoding="utf-8")
    record["input_adapter"] = {"kind": kind, "fields": options, **runtime}
    return {**paths, **{k: tmp / (k + ".tsv") for k in ("samples", "cells", "barcodes", "features")},
            **({"h5ad_layer": options["layer"]} if kind == "h5ad" else {"matrix": tmp / "matrix.mtx"})}


def visit(paths, consume):
    import h5py
    from .tenx import _lines
    features = [(f, label, "Gene Expression") for f, label in _lines(paths["features"])]
    barcodes = [b for b, in _lines(paths["barcodes"])]
    layer = paths["h5ad_layer"]
    with h5py.File(paths["h5ad"], "r") as handle:
        matrix = handle["X"] if layer == "X" else handle["layers"][layer]
        return consume(features, barcodes, arrays.entries(matrix, len(barcodes), len(features)))
