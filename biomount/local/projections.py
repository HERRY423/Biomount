"""Shared file and immutable table handling for local expression studies."""

import gzip
import hashlib
import json
import re
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

from ..fetch import LocalMiss
from ..projects import WINDOWS_DEVICES, json_bytes
from . import _install, _release, _url, selected


def identifier(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-z0-9][a-z0-9-]{0,95}", value) or value.upper() in WINDOWS_DEVICES:
        raise ValueError("invalid study or section identifier")
    return value


def _label(value):
    if not isinstance(value, str) or not value.strip() or not value.isprintable() or len(value) > 200:
        raise ValueError("expected a nonempty reference label")
    return value


def _source(root, name):
    if not isinstance(name, str) or Path(name).is_absolute():
        raise ValueError("study inputs require paths relative to the descriptor")
    path = (root / name).resolve()
    if root not in path.parents or not path.is_file():
        raise ValueError("study input is missing or outside the descriptor directory")
    return path


def _text(path):
    with path.open("rb") as f:
        packed = f.read(2) == b"\x1f\x8b"
    return (gzip.open if packed else open)(path, "rt", encoding="utf-8-sig", newline="")


def _digest(rows):
    h = hashlib.sha256()
    for row in rows:
        h.update(json.dumps(row, separators=(",", ":"), ensure_ascii=True).encode() + b"\n")
    return h.hexdigest()


def install(dataset, project, identity, descriptors, release, url):
    rows = []
    for path in descriptors:
        path = path.resolve()
        rows.append(project(json.loads(path.read_text(encoding="utf-8-sig")), path.parent))
    if (not rows or len({r["id"] for r in rows}) != len(rows)
            or len({(r[identity]["namespace"], r[identity]["accession"]) for r in rows}) != len(rows)):
        raise ValueError("missing or duplicate " + ("spatial section" if identity == "section_identity" else "RNA study") + " in release")
    return save(dataset, rows, release, url)


def save(dataset, rows, release, url, *, expected_active=None):
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "source.json"
        source.write_bytes(json_bytes(sorted(rows, key=lambda row: row["id"])))
        return _install(dataset, _release(release), source, _url(dataset, release, url), None, False,
                        expected_active=expected_active)


def build(source, index):
    with closing(sqlite3.connect(index)) as db:
        db.execute("CREATE TABLE records(id TEXT PRIMARY KEY, data TEXT NOT NULL) WITHOUT ROWID")
        db.executemany("INSERT INTO records VALUES (?, ?)", ((r["id"], json.dumps(r, sort_keys=True))
                       for r in json.loads(source.read_bytes())))
        db.commit()


def unpack(value, kind):
    tables = value.pop("_tables", {})
    if value.get("tables_sha256", {}) != {k: hashlib.sha256(v.encode()).hexdigest() for k, v in tables.items()}:
        raise ValueError(f"{kind} table digest mismatch")
    return value, tables


def lookup(ds, key, kind):
    from . import rna_index
    with closing(ds.connect()) as db:
        row = db.execute("SELECT data FROM records WHERE id=?", (key,)).fetchone()
    if not row:
        return None
    value = json.loads(row[0])
    if ds.meta["index"].get("format") == rna_index.FORMAT:
        return value, rna_index.Tables(ds, value)
    return unpack(value, kind)


def published_views(kind, key, assembly):
    """Resolve optional project resources against this release without decoding RNA column blocks."""
    from . import load, release_selection
    dataset = {"spatial": "spatial-references", "transcriptome": "rna-studies"}[kind]
    tag = release_selection().get(dataset)
    if tag:
        with closing(load(dataset, tag).connect()) as db:
            row = db.execute("SELECT data FROM records WHERE id=?", (key,)).fetchone()
        if row:
            record = json.loads(row[0])
            if record["reference"]["assembly"] == assembly:
                return set(record.get("tables_sha256", {}))
    return set()


def read(dataset, key, assembly, kind, *, transform=None):
    ds = selected(dataset, local_only=True)
    if ds:
        row = lookup(ds, key, kind)
        if row:
            value, tables = row
            if value["reference"]["assembly"] != assembly:
                raise ValueError(f"{kind} reference differs from project assembly")
            if transform:
                value, tables = transform(value, tables)
            ds.record(value)
            return value, tables
        ds.track()
    raise LocalMiss(f"No local {kind} record covers this identifier.")
