"""Point graphs in registered micrometres, isolated by sample and source frame."""

from collections import defaultdict
import math

from . import spatial_frames
from .local.rna import _fields, _id
from .omics import read_json

MAX_POINTS = 100000
MAX_EDGES = 1000000


def _table(path, header):
    if path.stat().st_size > 32 << 20:
        raise ValueError("point table exceeds 32 MiB")
    result = {}
    with path.open(encoding="utf-8-sig") as rows:
        if next(rows, "").rstrip("\n").split("\t") != header:
            raise ValueError("expected TSV columns " + ", ".join(header))
        for line in rows:
            row = line.rstrip("\n").split("\t", len(header))
            if len(row) != len(header) or row[0] in result or len(result) >= MAX_POINTS:
                raise ValueError("duplicate, malformed or excessive point rows")
            result[_id(row[0])] = tuple(_id(value) for value in row[1:])
    if not result:
        raise ValueError("empty point table")
    return result


def _delaunay(points, limit):
    """Accept only a strict planar triangulation. Never perturb a tied diagonal."""
    from scipy.spatial import Delaunay, QhullError
    if len(points) < 3:
        raise ValueError("Delaunay needs at least three points per sample and frame")
    xy = [p for _, p in points]
    try:
        mesh = Delaunay(xy)
    except QhullError:
        raise ValueError("degenerate or unsupported planar Delaunay geometry") from None
    offsets, indices = mesh.vertex_neighbor_vertices
    degrees = offsets[1:] - offsets[:-1]
    if len(mesh.coplanar) or min(degrees) < 2:
        raise ValueError("Delaunay omitted a point")
    if max(degrees) > limit:
        raise ValueError("Delaunay degree exceeds max_neighbors")

    # SciPy orients planar simplices counterclockwise. A fourth point opposite
    # an interior edge must be strictly outside the triangle's circumcircle.
    # Scale tolerances by the local geometry, independent of origin and units.
    for row, (face, neighbors) in enumerate(zip(mesh.simplices, mesh.neighbors)):
        vertices = tuple(map(int, face))
        a, b, c = (xy[i] for i in vertices)
        area2 = (b[0]-a[0]) * (c[1]-a[1]) - (b[1]-a[1]) * (c[0]-a[0])
        scale = max(math.dist(a, b), math.dist(b, c), math.dist(c, a))
        if area2 <= 1e-12 * scale**2:
            raise ValueError("degenerate or near-collinear Delaunay triangle")
        for other in neighbors:
            if other <= row:  # Includes -1 on the convex hull.
                continue
            x, y = next(xy[i] for i in mesh.simplices[other] if i not in vertices)
            ax, ay = a[0]-x, a[1]-y
            bx, by = b[0]-x, b[1]-y
            cx, cy = c[0]-x, c[1]-y
            det = math.fsum(((ax*ax + ay*ay) * (bx*cy - by*cx),
                             (bx*bx + by*by) * (cx*ay - cy*ax),
                             (cx*cx + cy*cy) * (ax*by - ay*bx)))
            bound = max(scale, abs(ax), abs(ay), abs(bx), abs(by), abs(cx), abs(cy))
            if det >= -1e-12 * bound**4:
                raise ValueError("ambiguous or non-Delaunay diagonal, including cocircular points")

    for i, (source, center) in enumerate(points):
        adjacent = indices[offsets[i]:offsets[i+1]]
        for distance, target in sorted((math.dist(center, xy[j]), points[j][0]) for j in adjacent):
            yield source, target, distance


def _edges(points, k, radius):
    from scipy.spatial import cKDTree
    if len(points) == 1:
        return
    tree = cKDTree([xy for _, xy in points])
    for i, (source, xy) in enumerate(points):
        bound = radius
        if k:
            distances, _ = tree.query(xy, k=min(k + 1, len(points)))
            # Include equal-distance candidates, then break ties by identifier.
            bound = float(distances[-1])
        neighbors = tree.query_ball_point(xy, math.nextafter(bound, math.inf))
        ordered = sorted((math.dist(xy, points[j][1]), points[j][0]) for j in neighbors if i != j)
        for distance, target in ordered[:k]:
            if radius is None or distance <= radius:
                yield source, target, distance


def convert(spec, paths, work):
    _fields(spec, ("format", "files", "neighbors"))
    if spec["format"] != "biomount.points.v1":
        raise ValueError("expected biomount.points.v1")
    method = _fields(spec["neighbors"], (), ("k", "radius_um", "delaunay"))
    k, radius = method.get("k"), method.get("radius_um")
    limit = None
    if len(method) != 1:
        raise ValueError("declare exactly one neighborhood method")
    if "delaunay" in method:
        limit = _fields(method["delaunay"], ("max_neighbors",))["max_neighbors"]
        if type(limit) is not int or not 2 <= limit <= 256:
            raise ValueError("declare Delaunay max_neighbors in 2..256")
    elif not (type(k) is int and 1 <= k <= 256 or type(radius) in (float, int) and 0 < radius <= 1e12):
        raise ValueError("declare k in 1..256 or a positive radius_um")
    metadata = _table(paths["table"], ["point_id", "sample_id", "frame_id"])
    coordinates = _table(paths["coordinates"], ["point_id", "x", "y"])
    if coordinates.keys() != metadata.keys():
        raise ValueError("coordinate IDs must match the point table")
    registrations = read_json(paths["transform"])
    if not isinstance(registrations, dict) or set(registrations) != {v[1] for v in metadata.values()}:
        raise ValueError("supply exactly one transform per frame")
    for frame, raw in registrations.items():
        _fields(raw, ("source_units", "target", "units", "version", "affine"))
        if raw["source_units"] not in ("pixel", "micrometer", "millimeter") or raw["units"] != "micrometer":
            raise ValueError("declare native units and a micrometer target")
        registrations[frame] = spatial_frames.registration(frame, {k: v for k, v in raw.items() if k != "source_units"})
    groups = defaultdict(list)
    with (work / "points.tsv").open("w", encoding="utf-8", newline="") as f:
        f.write("point_id\tsample_id\tframe_id\ttarget\tx_um\ty_um\n")
        for name, (sample, frame) in sorted(metadata.items()):
            mapping = registrations[frame]
            xy = spatial_frames.transform(mapping, *map(float, coordinates[name]))
            if any(abs(v) > 1e12 for v in xy):
                raise ValueError("coordinates outside graph bounds")
            groups[sample, frame].append((name, xy))
            f.write("\t".join((name, sample, frame, mapping["target"], *map(str, xy))) + "\n")
    count = 0
    with (work / "edges.tsv").open("w", encoding="utf-8", newline="") as f:
        f.write("source\ttarget\tdistance_um\n")
        for _, points in sorted(groups.items()):
            if len({xy for _, xy in points}) != len(points):
                raise ValueError("duplicate registered positions within sample and frame")
            edges = _delaunay(points, limit) if limit else _edges(points, k, radius)
            for source, target, distance in edges:
                count += 1
                if count > MAX_EDGES:
                    raise ValueError("excessive edge count")
                f.write(f"{source}\t{target}\t{distance}\n")
    return {"points": len(metadata), "groups": len(groups), "directed_edges": count, "neighbors": method}
