"""Offline evidence from a single classic 10x Visium capture area in a declared reference frame."""

import csv
import gzip
import hashlib
import json
import math
import re
import tempfile
from collections import Counter
from contextlib import closing
from itertools import chain
from pathlib import Path
import sqlite3

from ..fetch import LocalMiss
from ..projects import WINDOWS_DEVICES, json_bytes
from . import _hash, _install, _release, _stamp, _url, selected

DATASET = "spatial-references"
FORMAT = "biomount.visium.v1"
COLUMNS = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]


def identifier(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-z0-9][a-z0-9-]{0,95}", value) or value.upper() in WINDOWS_DEVICES:
        raise ValueError("invalid spatial section identifier")
    return value


def _label(value):
    if not isinstance(value, str) or not value.strip() or not value.isprintable() or len(value) > 200:
        raise ValueError("expected a nonempty spatial reference label")
    return value


def _source(root, name):
    if not isinstance(name, str) or Path(name).is_absolute():
        raise ValueError("spatial inputs require paths relative to the descriptor")
    path = (root / name).resolve()
    if root not in path.parents or not path.is_file():
        raise ValueError("spatial input is missing or outside the descriptor directory")
    return path


def _text(path):
    with path.open("rb") as f:
        packed = f.read(2) == b"\x1f\x8b"
    return (gzip.open if packed else open)(path, "rt", encoding="utf-8-sig", newline="")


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
    return spots


def _digest(rows):
    h = hashlib.sha256()
    for row in rows:
        h.update(json.dumps(row, separators=(",", ":"), ensure_ascii=True).encode() + b"\n")
    return h.hexdigest()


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
            "assignments_sha256": _digest(sorted(assignments.items()))}


def project(spec, root):
    required = {"format", "id", "section_identity", "assembly", "reference", "frame", "pipeline_version", "files"}
    if not isinstance(spec, dict) or not required <= spec.keys() or spec.keys() - required - {"region_vocabulary"} or spec["format"] != FORMAT:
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
    if not isinstance(files, dict) or not {"positions", "scalefactors"} <= files.keys() or files.keys() - {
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
    if "regions" in paths:
        vocabulary = spec["region_vocabulary"]
        if not isinstance(vocabulary, dict) or set(vocabulary) != {"name", "release"}:
            raise ValueError("expected a region vocabulary name and release")
        result["regions"] = {"vocabulary": {k: _label(v) for k, v in vocabulary.items()}, **_regions(paths["regions"], spots)}
    if stamps != {k: _stamp(p) for k, p in paths.items()}:
        raise ValueError("spatial inputs changed during import")
    return result


def install(descriptors, release, url):
    rows = []
    for path in descriptors:
        path = path.resolve()
        rows.append(project(json.loads(path.read_text(encoding="utf-8-sig")), path.parent))
    if (len({r["id"] for r in rows}) != len(rows) or
            len({(r["section_identity"]["namespace"], r["section_identity"]["accession"]) for r in rows}) != len(rows)):
        raise ValueError("duplicate spatial section in release")
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "source.json"
        source.write_bytes(json_bytes(sorted(rows, key=lambda row: row["id"])))
        return _install(DATASET, _release(release), source, _url(DATASET, release, url), None, False)


def build(source, index):
    with closing(sqlite3.connect(index)) as db:
        db.execute("CREATE TABLE records(id TEXT PRIMARY KEY, data TEXT NOT NULL) WITHOUT ROWID")
        db.executemany("INSERT INTO records VALUES (?, ?)", ((r["id"], json.dumps(r, sort_keys=True))
                       for r in json.loads(source.read_bytes())))
        db.commit()


def record(key, assembly):
    ds = selected(DATASET, local_only=True)
    if ds:
        with closing(ds.connect()) as db:
            row = db.execute("SELECT data FROM records WHERE id=?", (key,)).fetchone()
        if row:
            value = json.loads(row[0])
            if value["reference"]["assembly"] != assembly:
                raise ValueError("spatial reference differs from project assembly")
            ds.record(value)
            return value
        ds.track()
    raise LocalMiss("No local spatial reference covers this section.")
