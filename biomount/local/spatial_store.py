"""Selected Visium circles and linked raw counts from a local SpatialData Zarr store."""

from importlib.metadata import version
import math
from numbers import Integral, Real
from pathlib import Path
import re

from . import _hash, _stamp, arrays, spatial_counts
from .projections import _digest, _label

FORMAT = "biomount.spatialdata.v1"
REQUIRED = {"table", "shapes", "counts_layer", "symbol_key"}
OPTIONAL = {"region_key", "measured_key", "feature_type_key"}


def location(root, name):
    if (not isinstance(name, str) or not name or Path(name).is_absolute() or ".." in Path(name).parts
            or "://" in name or (root / name).resolve() != root / name or not (root / name).is_dir()
            or (root / name) == root):
        raise ValueError("expected a local SpatialData Zarr directory under the descriptor, without links")
    return root / name


def stamps(store):
    index = {}
    for item in store.rglob("*"):
        if item.is_symlink() or not (item.is_dir() or item.is_file()):
            raise ValueError("SpatialData store must be self-contained without links or special files")
        if item.is_file():
            index[item.relative_to(store).as_posix()] = _stamp(item)
    if not index:
        raise ValueError("empty SpatialData Zarr directory")
    return index


def fingerprint(store, index):
    return _digest((name, _hash(store / name)) for name in sorted(index))


def _key(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]{0,127}", value):
        raise ValueError("expected a simple SpatialData table, shape, layer or column name")
    return value


def _matrix(shapes, frame):
    from spatialdata.transformations import get_transformation
    transforms = get_transformation(shapes, get_all=True)
    if frame not in transforms:
        raise ValueError("missing declared SpatialData coordinate system")
    return transforms[frame].to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y")).tolist()


def _int(value, flag=False):
    if hasattr(value, "item"):
        value = value.item()
    if flag and isinstance(value, bool):
        return int(value)
    if not isinstance(value, Integral) or value < 0 or (flag and value > 1):
        raise ValueError("invalid Visium array coordinates, tissue or measurement flag")
    return int(value)


def _pixel(value):
    if not isinstance(value, Real) or not math.isfinite(value) or value < 0:
        raise ValueError("expected finite nonnegative full-resolution coordinates")
    return int(value) if float(value).is_integer() else float(value)


def _identity(value):
    if isinstance(value, Integral) and not isinstance(value, bool):
        return int(value)
    return _label(value)


def _geometry(table, shapes, obs, fields):
    import numpy as np
    import pandas as pd
    from anndata.io import read_elem
    attrs = read_elem(table["uns/spatialdata_attrs"])
    region = attrs["region"]
    if isinstance(region, np.ndarray):
        region = region.tolist()
    if isinstance(region, list) and len(region) == 1:
        region = region[0]
    rk, ik = _key(attrs["region_key"]), _key(attrs["instance_key"])
    if (region != fields["shapes"] or set(obs[rk]) != {region}
            or any(table.attrs.get(k, attrs[k]) != attrs[k] for k in ("region_key", "instance_key"))):
        raise ValueError("SpatialData table must link exactly one declared Visium shape element")
    if "region" in table.attrs and table.attrs["region"] not in (region, [region]):
        raise ValueError("SpatialData region metadata disagrees with the table")
    ids = list(map(_identity, obs[ik].tolist()))
    shape_ids = list(map(_identity, shapes.index.tolist()))
    if (not ids or not obs.index.is_unique or len(set(ids)) != len(ids) or len(set(shape_ids)) != len(shape_ids)
            or set(ids) != set(shape_ids)):
        raise ValueError("expected one distinct table row per SpatialData spot instance")
    points = shapes.loc[ids]
    geo = points.geometry
    if (points.crs is not None or "radius" not in points or not all(geo.geom_type == "Point")
            or geo.is_empty.any() or geo.has_z.any() or not geo.is_valid.all()):
        raise ValueError("only planar classic Visium circles are supported")
    radii = set(points["radius"].tolist())
    if len(radii) != 1 or not (radius := _pixel(next(iter(radii)))):
        raise ValueError("expected a constant positive Visium spot radius")
    centers = list(zip(geo.x.tolist(), geo.y.tolist()))
    if "obsm/spatial" in table and not np.array_equal(read_elem(table["obsm/spatial"]), np.array(centers)):
        raise ValueError("AnnData spatial coordinates disagree with linked Visium circles")
    if len(set(centers)) != len(ids):
        raise ValueError("duplicate Visium spot centers")
    grid, spots, measured, assignments = set(), {}, {}, {}
    labels = obs[fields["region_key"]].tolist() if "region_key" in fields else [None] * len(ids)
    flags = obs[fields["measured_key"]].tolist() if "measured_key" in fields else [1] * len(ids)
    for ordinal, (raw, (x, y)) in enumerate(zip(obs.index, centers)):
        barcode = _label(raw)
        r, c = _int(obs["array_row"].iat[ordinal]), _int(obs["array_col"].iat[ordinal])
        tissue = _int(obs["in_tissue"].iat[ordinal], True)
        if (r, c) in grid:
            raise ValueError("duplicate Visium grid position")
        grid.add((r, c))
        spots[barcode] = tissue, r, c, _pixel(x), _pixel(y)
        if _int(flags[ordinal], True):
            measured[ordinal] = barcode
        label = labels[ordinal]
        if not pd.isna(label) and label != "":
            if not tissue:
                raise ValueError("region assignments require in-tissue spots")
            assignments[barcode] = _label(label)
    if len({(r + c) % 2 for r, c in grid}) != 1:
        raise ValueError("expected a classic Visium staggered hexagonal array")
    links = _digest(sorted(zip(spots, ids)))
    return spots, measured, assignments, links, 2 * radius


def _counts(table, var, spec, fields, positions, measured):
    kinds = (var[fields["feature_type_key"]].tolist() if "feature_type_key" in fields else
             var["feature_types"].tolist() if "feature_types" in var else ["Gene Expression"] * len(var))
    assembly = spec["assembly"]
    allowed = {"", assembly, "hg19" if assembly == "GRCh37" else "hg38"}
    if "genome" in var and any(v not in allowed for v, k in zip(var["genome"], kinds) if k == "Gene Expression"):
        raise ValueError("SpatialData genome conflicts with reference assembly")
    features = list(zip(var.index, var[fields["symbol_key"]], kinds))
    layer = fields["counts_layer"]
    matrix = table["X" if layer == "X" else "layers/" + layer]
    kind = arrays.layout(matrix, len(positions), len(features))
    columns = {i: j for j, i in enumerate(measured)}

    def entries():
        for i, j, count in arrays.entries(matrix, len(positions), len(features)):
            if j not in columns:
                raise ValueError("nonzero counts at an unmeasured SpatialData spot")
            yield i, columns[j], count

    return kind, spatial_counts.summarize(features, list(measured.values()), entries(), spatial_counts.panel(spec), positions)


def load(store, spec):
    try:
        import spatialdata
        import zarr
        from anndata.io import read_elem
    except ImportError:
        raise ValueError("install biomount[spatialdata] to import a trusted local SpatialData store") from None
    fields = spec.get("spatialdata")
    if not isinstance(fields, dict) or not REQUIRED <= fields.keys() or fields.keys() - REQUIRED - OPTIONAL:
        raise ValueError("declare SpatialData table, shapes, counts_layer, symbol_key and optional annotation columns")
    for value in fields.values():
        _key(value)
    try:
        # Decode only shapes, table metadata and the selected raw matrix. No images, other assays or dense conversion.
        shapes = spatialdata.read_zarr(store, selection=("shapes",)).shapes[fields["shapes"]]
        if _matrix(shapes, spec["frame"]) != [[1, 0, 0], [0, 1, 0], [0, 0, 1]]:
            raise ValueError("native SpatialData full-resolution frame must be an explicit identity")
        matrix = _matrix(shapes, spec["registration"]["target"]) if "registration" in spec else None
        group = zarr.open_group(store, mode="r", use_consolidated=False)
        table = group["tables/" + fields["table"]]
        if table.attrs.get("encoding-type") != "anndata":
            raise ValueError("expected a SpatialData AnnData table")
        obs, var = read_elem(table["obs"]), read_elem(table["var"])
        spots, measured, assignments, links, diameter = _geometry(table, shapes, obs, fields)
        storage, expression = _counts(table, var, spec, fields, spots, measured)
    except (KeyError, IndexError, AttributeError, TypeError) as exc:
        raise ValueError("invalid SpatialData table, count layer, region link or declared column") from exc
    adapter = {"format": FORMAT, "selection": fields, "links_sha256": links, "storage": storage,
               "versions": {p: version(p) for p in ("spatialdata", "anndata", "zarr")}}
    return spots, assignments, expression, adapter, matrix, diameter
