"""Select one explicitly named count layer into a minimal, self-contained H5AD."""

from contextlib import contextmanager
import math
import tempfile

from .local import arrays, rna, rna_objects
from .local.projections import identifier
from .projects import json_bytes

AXIS = 250000
CHUNK = 32 << 20
ELEMENTS = 100_000_000


def check_zarr_node(meta):
    if meta.get("zarr_format") != 3 or meta.get("node_type") not in ("group", "array"):
        raise ValueError("expected a local Zarr v3 node")
    if meta["node_type"] == "array":
        allowed = {"bytes", "vlen-utf8", "zstd", "blosc", "gzip", "crc32c", "transpose"}
        if meta.get("storage_transformers") or any(c["name"] not in allowed for c in meta["codecs"]):
            raise ValueError("unsupported Zarr transformer or codec")
        if meta["chunk_key_encoding"]["configuration"]["separator"] not in ("/", "."):
            raise ValueError("invalid Zarr chunk separator")


def _key(key):
    if not isinstance(key, str) or key in (".", "..") or "/" in key or "\\" in key:
        raise ValueError("expected a single object field name")
    return rna._id(key)


@contextmanager
def _source(paths, obj):
    if "zarr" in paths:
        import zarr
        if "modality" in obj:
            raise ValueError("modality is only valid for MuData")
        # Never trust stale consolidated metadata to select data or codecs.
        yield zarr.open_group(paths["zarr"], mode="r", zarr_format=3, use_consolidated=False)
    else:
        import h5py
        if "modality" not in obj:
            raise ValueError("MuData requires an explicit RNA modality")
        with h5py.File(paths["h5mu"], "r") as root:
            rna_objects._self_contained(root, h5py, set())
            if root.attrs.get("encoding-type") != "mudata":
                raise ValueError("expected MuData")
            yield root["mod"][_key(obj["modality"])]


def _bounded(array, ndim, limit):
    if (array.ndim != ndim or math.prod(array.shape) > limit
            or (array.chunks and math.prod(array.chunks) * max(array.dtype.itemsize, 8) > CHUNK)):
        raise ValueError("unsupported dimensions or excessive array or chunk size")
    if hasattr(array, "id"):
        props = array.id.get_create_plist()
        if any(props.get_filter(i)[0] not in (1, 2, 3) for i in range(props.get_nfilters())):
            raise ValueError("unsupported HDF5 filter")


def _column(column):
    from anndata.io import read_elem
    encoding = column.attrs.get("encoding-type")
    if encoding == "categorical":
        for key in ("codes", "categories"):
            _bounded(column[key], 1, AXIS)
    elif encoding in ("array", "string-array"):
        _bounded(column, 1, AXIS)
    else:
        raise ValueError("unsupported metadata column")
    values = read_elem(column)
    import pandas as pd
    if pd.isna(values).any():
        raise ValueError("missing RNA metadata")
    return [rna._id(str(value)) for value in values]


def _frame(group, keys):
    import pandas as pd
    if group.attrs.get("encoding-type") != "dataframe":
        raise ValueError("expected an AnnData dataframe")
    index = _column(group[_key(group.attrs["_index"])])
    if not index or len(index) != len(set(index)):
        raise ValueError("empty or duplicate cell or feature IDs")
    return pd.DataFrame({name: _column(group[_key(key)]) for name, key in keys.items()}, index=index)


def _copy(parent, name, array, ndim):
    _bounded(array, ndim, ELEMENTS)
    if array.dtype.kind not in "iuf" or array.dtype.itemsize > 8:
        raise ValueError("expected a numeric AnnData matrix")
    target = parent.create_dataset(name, shape=array.shape, dtype=array.dtype)
    target.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
    block = max(1, 262144 // math.prod(array.shape[1:]))
    for first in range(0, array.shape[0], block):
        target[first:first+block] = array[first:first+block]


def _write(source, obj, path):
    import h5py
    from anndata.io import write_elem
    if source.attrs.get("encoding-type") != "anndata":
        raise ValueError("expected an AnnData table")
    fields = {k: obj.get(k, k) for k in rna_objects.COLUMNS}
    if "batch" in obj:
        fields["batch"] = obj["batch"]
    if len(set(fields.values())) != len(fields):
        raise ValueError("RNA metadata roles must use distinct columns")
    obs = _frame(source["obs"], fields)
    var = _frame(source["var"], {"symbol": obj["symbol"]} if "symbol" in obj else {})
    layer = _key(obj["layer"])
    matrix = source["X"] if layer == "X" else source["layers"][layer]
    layout = arrays.layout(matrix, len(obs), len(var))
    with h5py.File(path, "x") as output:
        output.attrs.update({"encoding-type": "anndata", "encoding-version": "0.1.0"})
        write_elem(output, "obs", obs)
        write_elem(output, "var", var)
        if layout == "array":
            _copy(output, "X", matrix, 2)
        else:
            target = output.create_group("X")
            target.attrs.update({"encoding-type": layout, "encoding-version": "0.1.0",
                                 "shape": [len(obs), len(var)]})
            size = len(obs) if layout == "csr_matrix" else len(var)
            if (matrix["indptr"].shape != (size + 1,) or matrix["indices"].shape != matrix["data"].shape
                    or matrix["data"].shape[0] > len(obs) * len(var)):
                raise ValueError("invalid sparse dimensions")
            for name in ("data", "indices", "indptr"):
                _copy(target, name, matrix[name], 1)
        nonzero = sum(1 for _ in arrays.entries(output["X"], len(obs), len(var)))
    return {"observations": len(obs), "features": len(var), "nonzero": nonzero, "layout": layout}


def convert(spec, paths, work):
    rna._fields(spec, ("format", "id", "assay", "reference", "study_identity", "pipeline_version",
                       "files", "object", "cell_vocabulary"))
    if spec["format"] != rna.FORMAT or spec["assay"] != "single-cell":
        raise ValueError("expected biomount.rna.v1 single-cell")
    identifier(spec["id"])
    rna._id(spec["pipeline_version"])
    rna._labels(spec["study_identity"], "namespace", "accession")
    rna._labels(spec["cell_vocabulary"], "name", "release")
    ref = rna._labels(spec["reference"], "assembly", "name", "release")
    if ref["assembly"] not in ("GRCh37", "GRCh38"):
        raise ValueError("unsupported human RNA reference")
    obj = rna._fields(spec["object"], ("layer",), (*rna_objects.COLUMNS, "batch", "symbol", "modality"))
    output = work / "counts.h5ad"
    with _source(paths, obj) as source:
        summary = _write(source, obj, output)
    study = {**spec, "files": {"h5ad": output.name},
             "object": {"layer": "X", **{k: k for k in ("batch", "symbol") if k in obj}}}
    # Use the existing adapter to enforce donor/sample/batch consistency here too.
    with tempfile.TemporaryDirectory(dir=work) as scratch:
        rna_objects.convert({"h5ad": output}, study, {}, scratch)
    (work / "study.json").write_bytes(json_bytes(study))
    return {**summary, "source": next(iter(paths)), "layer": obj["layer"], "modality": obj.get("modality")}
