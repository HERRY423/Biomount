"""Pinned, read-only dependency lookup. A candidate set never substitutes for evidence replay."""

import argparse
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import tempfile
from weakref import finalize

from .readset import DEPENDENCIES as FORMAT, _key, _pin, claim_id, dependency_manifest as manifest
from .recheck import _private_output

INDEX = "biomount.claim.index.v1"
_MAX_BYTES = 256 << 20
_MAX_EDGES = 16_000_000
_MAX_CHANGED = 65_536


# SQL is part of the validation contract. Never evaluate arbitrary views or triggers.
_SCHEMA = (
    "CREATE TABLE metadata(snapshot BLOB, rules BLOB, identity_hash BLOB, claims INTEGER, keys INTEGER, edges INTEGER)",
    "CREATE TABLE postings(dependency BLOB, ordinal INTEGER, PRIMARY KEY(dependency, ordinal)) WITHOUT ROWID",
)
_DESERIALIZE = hasattr(sqlite3.Connection, "deserialize")


def _graph(graph):
    if (not isinstance(graph, dict) or set(graph) != {"format", "snapshot_id", "rules_sha256", "claims"}
            or graph["format"] != FORMAT or not isinstance(graph["claims"], list) or not graph["claims"]):
        raise ValueError(f"expected {FORMAT}")
    snapshot, rules = _pin(graph["snapshot_id"]), _pin(graph["rules_sha256"])
    names, identity = set(), hashlib.sha256()
    postings = {}
    edges = 0
    for ordinal, row in enumerate(graph["claims"]):
        if (not isinstance(row, dict) or set(row) != {"id", "dependencies"} or claim_id(row["id"]) in names
                or not isinstance(row["dependencies"], list) or not row["dependencies"]):
            raise ValueError("invalid claim dependency row")
        names.add(row["id"])
        identity.update(row["id"].encode() + b"\0")
        for key in row["dependencies"]:
            ids = postings.setdefault(hashlib.sha256(_key(key).encode()).digest(), [])
            if ids and ids[-1] == ordinal:
                raise ValueError("duplicate dependency for claim")
            ids.append(ordinal)
            edges += 1
            if edges > _MAX_EDGES:
                raise ValueError("too many dependency edges")
    return (bytes.fromhex(snapshot), bytes.fromhex(rules), identity.digest(), len(names), len(postings), edges), postings


def _items(postings):
    return ((key, ordinal) for key in sorted(postings) for ordinal in postings[key])


def _read(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file() or path.stat().st_size > _MAX_BYTES:
        raise ValueError("expected a regular file up to 256 MiB")
    with path.open("rb") as stream:
        data = stream.read(_MAX_BYTES + 1)
    if len(data) > _MAX_BYTES:
        raise ValueError("input exceeds 256 MiB")
    return data


def _metadata(row, digest):
    snapshot, rules, names, claims, keys, edges = row
    if (not all(type(d) is bytes and len(d) == 32 for d in (snapshot, rules, names))
            or not all(type(n) is int for n in (claims, keys, edges))
            or not 0 < claims <= edges <= _MAX_EDGES or not 0 < keys <= edges):
        raise ValueError("invalid claim index identity or counts")
    return {"format": INDEX, "snapshot_id": snapshot.hex(), "rules_sha256": rules.hex(),
            "index_sha256": digest, "claims": claims, "keys": keys, "edges": edges, "candidates_only": True}


def build(graph, out):
    """Publish a new private index without overwriting another generation."""
    out = Path(out).absolute()
    _private_output(out)
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new private index outside the public feed store")
    meta, postings = _graph(graph)
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "index"
        stage.touch(mode=0o600, exist_ok=False)
        try:
            with closing(sqlite3.connect(stage)) as db, db:
                db.execute("PRAGMA page_size=4096")
                db.execute(f"PRAGMA max_page_count={_MAX_BYTES // 4096}")
                for statement in _SCHEMA:
                    db.execute(statement)
                db.execute("INSERT INTO metadata VALUES (?,?,?,?,?,?)", meta)
                db.executemany("INSERT INTO postings VALUES (?,?)", _items(postings))
        except sqlite3.Error as exc:
            raise ValueError("could not build private SQLite index within 256 MiB") from exc
        digest = hashlib.sha256(_read(stage)).hexdigest()
        os.link(stage, out)
    return _metadata(meta, digest)


def _restore(db, raw):
    if not raw.startswith(b"SQLite format 3\0"):
        raise ValueError("expected SQLite index, rebuild legacy BMIDX001 from verified dependencies")
    if _DESERIALIZE:
        db.deserialize(raw)
    else:  # Python 3.10 and SQLite builds without deserialize.
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / "index"
            copy.write_bytes(raw)
            with closing(sqlite3.connect(copy.as_uri() + "?immutable=1&mode=ro", uri=True)) as source:
                source.execute("PRAGMA trusted_schema=OFF")
                source.backup(db)
    db.execute("PRAGMA trusted_schema=OFF")
    db.execute("PRAGMA query_only=ON")
    size, = db.execute("PRAGMA page_size").fetchone()
    count, = db.execute("PRAGMA page_count").fetchone()
    if (size * count != len(raw) or tuple(sql for sql, in db.execute(
            "SELECT sql FROM sqlite_schema ORDER BY name")) != _SCHEMA
            or db.execute("PRAGMA quick_check(1)").fetchone() != ("ok",)):
        raise ValueError("invalid SQLite claim index")


class Index:
    """Own an authenticated SQLite image. The source file is never opened for SQL."""

    def __init__(self, path, expect, *, dependencies=None):
        _pin(expect)
        raw = _read(path)
        if hashlib.sha256(raw).hexdigest() != expect:
            raise ValueError("claim index digest mismatch")
        self._db = sqlite3.connect(":memory:", check_same_thread=False)
        self.close = finalize(self, self._db.close)
        self._names = None
        try:
            _restore(self._db, raw)
            meta, = self._db.execute("SELECT * FROM metadata LIMIT 2")
            self.info = _metadata(meta, expect)
            self._validate(meta, dependencies)
        except sqlite3.Error as exc:
            self.close()
            raise ValueError("invalid SQLite claim index") from exc
        except BaseException:
            self.close()
            raise

    def _validate(self, meta, dependencies):
        expected = None
        if dependencies is not None:
            provenance, postings = _graph(dependencies)
            if provenance != meta:
                raise ValueError("dependency graph, identity or claim order changed")
            expected = _items(postings)
            self._names = [row["id"] for row in dependencies["claims"]]
        seen = bytearray(self.info["claims"])
        edges = keys = 0
        previous, last = b"", -1
        for key, n in self._db.execute("SELECT dependency, ordinal FROM postings ORDER BY dependency, ordinal"):
            if (type(key) is not bytes or len(key) != 32 or key < previous or type(n) is not int
                    or not 0 <= n < len(seen) or (key == previous and n <= last)):
                raise ValueError("invalid dependency or claim ordinal")
            if expected is not None and next(expected, None) != (key, n):
                raise ValueError("dependency identity mismatch")
            keys += key != previous
            edges += 1
            seen[n] = 1
            previous, last = key, n
        if (keys, edges) != meta[-2:] or 0 in seen:
            raise ValueError("incomplete claim index")

    def query(self, changed):
        """Return sorted unique zero-based ordinals. Unknown keys never imply zero impact."""
        if isinstance(changed, (str, bytes)):
            raise ValueError("expected a collection of dependency keys")
        keys = sorted({hashlib.sha256(_key(k).encode()).digest() for k in changed})
        if not 0 < len(keys) <= _MAX_CHANGED:
            raise ValueError("expected 1..65536 distinct changed keys")
        result = set()
        for key in keys:
            rows = self._db.execute("SELECT ordinal FROM postings WHERE dependency=?", (key,))
            first = rows.fetchone()
            if first is None:
                raise ValueError("unknown dependency key")
            result.add(first[0])
            result.update(n for n, in rows)
        return sorted(result)

    def report(self, changed):
        ordinals = self.query(changed)
        result = {**self.info, "backend": "sqlite", "affected_ordinals": ordinals}
        if self._names is not None:
            result["claim_ids"] = [self._names[i] for i in ordinals]
        return result


def _unique(pairs):
    value = dict(pairs)
    if len(value) != len(pairs):
        raise ValueError("duplicate key in dependency manifest")
    return value


def command(argv):
    parser = argparse.ArgumentParser(prog="bm claim index", description=__doc__, allow_abbrev=False)
    actions = parser.add_subparsers(dest="action", required=True)
    create = actions.add_parser("build", allow_abbrev=False)
    create.add_argument("--dependencies", type=Path, required=True)
    create.add_argument("--dependencies-sha256", help="pin exact input bytes from a verified evaluation")
    create.add_argument("--out", type=Path, required=True)
    query = actions.add_parser("query", allow_abbrev=False)
    query.add_argument("--index", type=Path, required=True)
    query.add_argument("--expect", required=True, help="independently trusted index SHA-256")
    query.add_argument("--changed", action="append", required=True, help="exact dependency key, repeatable")
    query.add_argument("--dependencies", type=Path, help="rebuild and compare graph, then include claim IDs")
    args = parser.parse_args(argv)
    graph = None
    if args.dependencies:
        raw = _read(args.dependencies)
        if args.action == "build" and args.dependencies_sha256 is not None:
            if hashlib.sha256(raw).hexdigest() != _pin(args.dependencies_sha256):
                raise ValueError("dependency manifest digest mismatch")
        try:
            graph = json.loads(raw, object_pairs_hook=_unique)
        except RecursionError as exc:
            raise ValueError("excessive dependency manifest nesting") from exc
        if not isinstance(graph, dict):
            raise ValueError("expected a dependency manifest")
    if args.action == "build":
        result = build(graph, args.out)
    else:
        with closing(Index(args.index, args.expect, dependencies=graph)) as index:
            result = index.report(args.changed)
    print(json.dumps(result, indent=2))
    return 0
