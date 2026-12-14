"""Offline projections with pinned, explicitly scoped input and output manifests."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import stat
import sys
import tempfile

from .projects import json_bytes
from .recheck import _private_output


def _unique(pairs):
    value = dict(pairs)
    if len(value) != len(pairs):
        raise ValueError("duplicate JSON field")
    return value


def _regular(path):
    mode = path.lstat().st_mode
    if not stat.S_ISREG(mode):
        raise ValueError("expected a regular file without links")


def read_json(path):
    _regular(path)
    if path.stat().st_size > 1 << 20:
        raise ValueError("descriptor or manifest exceeds 1 MiB")
    return json.loads(path.read_bytes(), object_pairs_hook=_unique)


def _hash(path):
    _regular(path)
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while data := stream.read(1 << 20):
            digest.update(data)
    return digest.hexdigest()


def _tree(directory):
    from .omics_rna import check_zarr_node
    if not directory.is_dir() or directory.is_symlink():
        raise ValueError("expected a local Zarr v3 directory")
    digest = hashlib.sha256()
    count = 0

    def walk(root, depth):
        nonlocal count
        if depth > 32:
            raise ValueError("excessive Zarr directory nesting")
        children = []
        for path in root.iterdir():
            count += 1
            if count > 200000:
                raise ValueError("too many Zarr entries")
            children.append(path)
        for path in sorted(children):
            mode = path.lstat().st_mode
            if stat.S_ISDIR(mode):
                walk(path, depth + 1)
            else:
                if path.name == "zarr.json":
                    check_zarr_node(read_json(path))
                digest.update(json_bytes([path.relative_to(directory).as_posix(), _hash(path)]))

    walk(directory, 0)
    return digest.hexdigest()


def _inputs(descriptor, output):
    spec = read_json(descriptor)
    files = spec.get("files") if isinstance(spec, dict) else None
    if not isinstance(files, dict) or set(files) not in (
            {"zarr"}, {"h5mu"}, {"table", "coordinates", "transform"}):
        raise ValueError("expected a single RNA object or table, coordinates and transform")
    root = descriptor.parent.resolve()
    paths = {}
    for role, name in files.items():
        if not isinstance(name, str) or not name or Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError("expected a relative input path under the descriptor directory")
        path = root
        for part in Path(name).parts:
            path /= part
            if path.is_symlink():
                raise ValueError("input links are unsupported")
        if path == root or path == output or path in output.parents or output in path.parents:
            raise ValueError("input and output must be disjoint")
        paths[role] = path
    return spec, paths


def _sources(paths):
    return {role: _tree(path) if role == "zarr" else _hash(path) for role, path in paths.items()}


def project(action, descriptor, out, expect=None):
    descriptor, out = Path(descriptor), Path(out)
    if out.is_symlink():
        raise ValueError("output links are unsupported")
    out = out.resolve()
    spec, paths = _inputs(descriptor, out)
    kind = "graph" if "coordinates" in paths else "rna"
    outputs = ("edges.tsv", "points.tsv") if kind == "graph" else ("counts.h5ad", "study.json")
    if action == "verify":
        file = out / "manifest.json"
        if _hash(file) != expect:
            raise ValueError("manifest pin mismatch")
        manifest = read_json(file)
        if (manifest["format"] != "biomount.omics.v1" or manifest["kind"] != kind
                or manifest["inputs"] != _sources(paths) or manifest["descriptor"] != _hash(descriptor)
                or manifest["outputs"] != {name: _hash(out / name) for name in outputs}):
            raise ValueError("selected inputs or projected files changed")
        return {"verified": True, "kind": kind, "manifest_sha256": expect}
    if action != kind or out.exists():
        raise ValueError("expected matching descriptor and a new output directory")
    _private_output(out)
    before = _sources(paths)
    if kind == "rna":
        from .omics_rna import convert
    else:
        from .omics_graph import convert
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".omics-") as private:
        work = Path(private) / "result"
        work.mkdir(mode=0o700)
        summary = convert(spec, paths, work)
        if before != _sources(paths) or json_bytes(spec) != json_bytes(read_json(descriptor)):
            raise ValueError("inputs changed during projection")
        manifest = {"format": "biomount.omics.v1", "kind": kind, "descriptor": _hash(descriptor),
                    "inputs": before, "outputs": {name: _hash(work / name) for name in outputs},
                    "summary": summary}
        (work / "manifest.json").write_bytes(json_bytes(manifest))
        pin = _hash(work / "manifest.json")
        os.rename(work, out)
    return {"kind": kind, "manifest_sha256": pin, **summary}


def command(argv):
    parser = argparse.ArgumentParser(prog="bm admin omics", description=__doc__, allow_abbrev=False)
    subs = parser.add_subparsers(dest="action", required=True)
    for name in ("rna", "graph", "verify"):
        cmd = subs.add_parser(name, allow_abbrev=False)
        cmd.add_argument("descriptor", type=Path)
        cmd.add_argument("--out", required=True, type=Path)
        if name == "verify":
            cmd.add_argument("--expect", required=True, help="manifest SHA-256 from a trusted record")
    args = parser.parse_args(argv)
    try:
        print(json.dumps(project(**vars(args)), sort_keys=True))
    except ImportError:
        print("omics requires the optional anndata stack with zarr>=3 for Zarr or scipy for graphs", file=sys.stderr)
        return 2
    except (OSError, ValueError, LookupError, AttributeError, TypeError, RuntimeError, OverflowError) as exc:
        print(f"omics: {exc}", file=sys.stderr)
        return 2
    return 0
