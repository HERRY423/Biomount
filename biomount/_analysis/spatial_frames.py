"""Explicit 2-D affine registrations from Visium full-resolution pixels to a named frame."""

import math

from .local.projections import _label

COLUMNS = ["barcode", "native_x", "native_y", "registered_x", "registered_y"]
VIEWS = {"coordinates.tsv": "text/tab-separated-values"}
VERSIONS = {"tissue_mask": "mask_version", "regions": "region_version", "image": "image_version"}


def registration(frame, value, matrix=None):
    required = {"target", "version", "units"}
    if not isinstance(value, dict) or set(value) != (required if matrix is not None else required | {"affine"}):
        raise ValueError("declare a target, units and registration version. Only classic Visium takes an explicit affine")
    if _label(value["target"]) == frame or value["units"] not in ("pixel", "micrometer", "millimeter"):
        raise ValueError("expected a distinct registration target in pixel, micrometer or millimeter")
    matrix = value.get("affine", matrix)
    if (not isinstance(matrix, list) or len(matrix) != 3 or any(
            not isinstance(row, list) or len(row) != 3 or any(
                type(x) not in (int, float) or abs(x) > 1e100 or not math.isfinite(x) for x in row) for row in matrix)
            or matrix[2] != [0, 0, 1]):
        raise ValueError("expected a finite homogeneous 3 by 3 2D affine transform")
    (a, b, _), (c, d, _), _ = matrix
    if abs(a*d - b*c) <= 1e-12 * max(abs(a), abs(b), abs(c), abs(d))**2:
        raise ValueError("singular or ill-conditioned spatial registration")
    return {"source": frame, **{k: _label(value[k]) for k in required}, "axes": ["x", "y"],
            "affine": [list(map(float, row)) for row in matrix]}


def attach(record, spec, matrix=None):
    versions = spec.get("versions", {})
    if not isinstance(versions, dict) or versions.keys() - VERSIONS.keys():
        raise ValueError("unknown section versions. Supported layers are tissue_mask, regions and image")
    if ("regions" in versions and not record["regions"]) or ("image" in versions and not record["frame"]["image_sha256"]):
        raise ValueError("a layer version requires the corresponding region assignments or image file")
    for name, text in versions.items():
        record[VERSIONS[name]] = _label(text)
    if "registration" in spec:
        record["registration"] = registration(record["frame"]["id"], spec["registration"], matrix)


def transform(mapping, x, y):
    values = tuple(math.fsum((a*x, b*y, t)) for a, b, t in mapping["affine"][:2])
    if not all(map(math.isfinite, values)):
        raise ValueError("non-finite registered position")
    return values


def positions(mapping, spots):
    from .spatial_analysis import _tsv
    return _tsv(COLUMNS, ((s.barcode, s.x, s.y, *transform(mapping, s.x, s.y)) for s in spots))


def verify(record, spots, coordinates):
    from .spatial_analysis import read_spots
    raw = record["registration"]
    mapping = registration(record["frame"]["id"], {k: raw[k] for k in ("target", "version", "units", "affine")})
    if raw != mapping or coordinates != positions(mapping, read_spots(spots.decode())).encode():
        raise ValueError("registered coordinates disagree with the frozen frame or affine")
