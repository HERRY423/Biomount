"""Offline evidence from a single classic 10x Visium capture area in a declared reference frame."""

import csv
import json
import math
import re
from collections import Counter
from contextlib import closing
from itertools import chain

from . import _hash, _stamp, projections
from .projections import _digest, _label, _source, _text, identifier

DATASET = "spatial-references"
FORMAT = "biomount.visium.v1"
COLUMNS = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]


def _positions(path):
    spots, grid = {}, set()
    with _text(path) as f:
        rows = csv.reader(f)
        first = next(rows, None)
        for row in rows if first == COLUMNS else chain((first,), rows):
            if not row or len(row) != 6:
                raise ValueError("expected six Space Ranger tissue-position columns")
            barcode = _label(row[0])
            if row[1] not in ("0", "1") or any(not re.fullmatch(r"[0-9]+", v) for v in row[2:]):
                raise ValueError("invalid Visium tissue flag, grid or full-resolution pixel position")
            r, c, y, x = map(int, row[2:])
            if barcode in spots or (r, c) in grid:
                raise ValueError("duplicate Visium barcode or array position")
            spots[barcode] = (int(row[1]), r, c, x, y)
            grid.add((r, c))
    if not spots:
        raise ValueError("empty Visium capture area")
    if len({(r + c) % 2 for r, c in grid}) != 1:
        raise ValueError("expected a classic Visium staggered hexagonal array")
    return spots


def _regions(path, spots):
    counts, assignments = Counter(), {}
    with _text(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames != ["barcode", "region_id"]:
            raise ValueError("region table requires barcode and region_id columns")
        for row in reader:
            barcode, label = row["barcode"], _label(row["region_id"])
            if None in row or barcode not in spots or barcode in assignments or not spots[barcode][0]:
                raise ValueError("region assignment must identify a unique in-tissue barcode in this section")
            assignments[barcode] = label
            counts[label] += 1
    return {"spots_per_region": dict(sorted(counts.items())), "annotated_spots": len(assignments),
            "assignments_sha256": _digest(sorted(assignments.items()))}, assignments


def project(spec, root):
    from ..spatial_analysis import materialize
    from . import spatial_counts
    required = {"format", "id", "section_identity", "assembly", "reference", "frame", "pipeline_version", "files"}
    optional = {"region_vocabulary", "expression_genes"}
    if not isinstance(spec, dict) or not required <= spec.keys() or spec.keys() - required - optional or spec["format"] != FORMAT:
        raise ValueError(f"expected {FORMAT} descriptor")
    name = identifier(spec["id"])
    section = spec["section_identity"]
    if not isinstance(section, dict) or set(section) != {"namespace", "accession"}:
        raise ValueError("identify the physical section by a stable collection namespace and section accession")
    section = {k: _label(v) for k, v in section.items()}
    if spec["assembly"] not in ("GRCh37", "GRCh38"):
        raise ValueError("spatial section requires a supported human assembly")
    ref = spec["reference"]
    if not isinstance(ref, dict) or set(ref) != {"assembly", "name", "release"} or ref["assembly"] != spec["assembly"]:
        raise ValueError("spatial reference and section assemblies must agree")
    reference = {"assembly": ref["assembly"], "name": _label(ref["name"]),
                 "release": _label(ref["release"]) if ref["release"] is not None else None}
    files = spec["files"]
    if not isinstance(files, dict) or not {"positions", "scalefactors"} <= files.keys() or files.keys() - spatial_counts.ROLES - {
            "positions", "scalefactors", "reference_fasta", "reference_gtf", "fullres_image", "regions"}:
        raise ValueError("unknown or missing Visium file roles")
    paths = {k: _source(root, v) for k, v in files.items()}
    stamps = {k: _stamp(p) for k, p in paths.items()}
    hashes = {k: _hash(p).removeprefix("sha256:") for k, p in paths.items()}
    spots = _positions(paths["positions"])
    with _text(paths["scalefactors"]) as stream:
        raw = json.load(stream)
    scale = {}
    factors = ["spot_diameter_fullres", "tissue_hires_scalef", "tissue_lowres_scalef"]
    if isinstance(raw, dict) and "fiducial_diameter_fullres" in raw:
        factors.append("fiducial_diameter_fullres")
    for k in factors:
        v = raw.get(k) if isinstance(raw, dict) else None
        if type(v) not in (float, int) or not math.isfinite(v) or v <= 0:
            raise ValueError(f"invalid Visium scale factor {k}")
        scale[k] = v
    for role in ("reference_fasta", "reference_gtf"):
        if role in hashes:
            reference[role + "_sha256"] = hashes[role]
    frame = {"id": _label(spec["frame"]), "axes": ["x", "y"], "origin": "top-left", "units": "fullres_pixel",
             "directions": ["right", "down"], "image_sha256": hashes.get("fullres_image")}
    ordered = sorted(spots.items())
    result = {"id": name, "section_identity": section, "assay": "10x-visium", "reference": reference, "frame": frame,
              "pipeline_version": _label(spec["pipeline_version"]), "scale": scale, "total_spots": len(spots),
              "tissue_spots": sum(v[0] for v in spots.values()), "barcodes_sha256": _digest(b for b, _ in ordered),
              "geometry_sha256": _digest([b, *v[1:]] for b, v in ordered),
              "tissue_mask_sha256": _digest([b, v[0]] for b, v in ordered),
              "pixel_bounds_xy": [[min(v[i] for v in spots.values()), max(v[i] for v in spots.values())] for i in (3, 4)],
              "regions": None, "input_sha256": hashes}
    if ("regions" in paths) != ("region_vocabulary" in spec):
        raise ValueError("region assignments and their versioned vocabulary must be supplied together")
    assignments = {}
    if "regions" in paths:
        vocabulary = spec["region_vocabulary"]
        if not isinstance(vocabulary, dict) or set(vocabulary) != {"name", "release"}:
            raise ValueError("expected a region vocabulary name and release")
        regions, assignments = _regions(paths["regions"], spots)
        result["regions"] = {"vocabulary": {k: _label(v) for k, v in vocabulary.items()}, **regions}
    meta, observations = spatial_counts.read(paths, spec, spots)
    result["_tables"] = materialize(result, spots, assignments, meta, observations)
    if stamps != {k: _stamp(p) for k, p in paths.items()}:
        raise ValueError("spatial inputs changed during import")
    return result


def install(descriptors, release, url):
    return projections.install(DATASET, project, "section_identity", descriptors, release, url)


def section(key, assembly):
    return projections.read(DATASET, key, assembly, "spatial")


def record(key, assembly):
    return section(key, assembly)[0]


def readiness(project, assembly):
    from . import load, release_selection
    available = Counter()
    release = release_selection().get(DATASET)
    if release:
        ds = load(DATASET, release)
        with closing(ds.connect()) as db:
            for key, raw in db.execute("SELECT id, data FROM records"):
                if project and key not in project.spatial:
                    continue
                value = json.loads(raw)
                if value["reference"]["assembly"] == assembly:
                    available["sections"] += 1
                    available["spot tables"] += int("spots.tsv" in value.get("_tables", {}))
                    available["expression panels"] += int("expression" in value)

    def status(kind):
        count = available[kind]
        if not count:
            return "BLOCKED", f"no matching {kind}, use data import-spatial"
        total = len(project.spatial) if project else available["sections"]
        return ("LOCAL" if count == total else "PARTIAL"), f"{count}/{total} {kind} for {assembly}"

    return {"spatial_qc": status("sections"), "spatial_spots": status("spot tables"),
            "spatial_neighbors": status("spot tables"), "spatial_expression": status("expression panels"),
            "spatial_autocorrelation": status("expression panels")}
