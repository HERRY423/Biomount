"""Pinned, read-only dependency lookup. A candidate set never substitutes for evidence replay."""

import argparse
from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import tempfile

from .readset import claim_id
from .recheck import _private_output

FORMAT = "biomount.claim.dependencies.v1"
INDEX = "biomount.claim.index.v1"
_MAGIC = b"BMIDX001"
_HEADER = struct.Struct(">8s32s32s32sIII")
_ENTRY = struct.Struct(">32sI")
_ORDINAL = struct.Struct(">I")
_MAX_BYTES = 256 << 20
_MAX_EDGES = 16_000_000
_MAX_CHANGED = 65_536


def _pin(value):
    if not isinstance(value, str) or not re.fullmatch("[0-9a-f]{64}", value):
        raise ValueError("expected a lowercase SHA-256 digest")
    return value


def _key(value):
    if (not isinstance(value, str) or not value.strip() or len(value.encode()) > 8192
            or any(ord(c) < 32 for c in value)):
        raise ValueError("invalid dependency key")
    return value


def manifest(snapshot_id, rules_sha256, rows):
    """Build a graph in original claim order. Include dependencies of *every* branch."""
    claims, names = [], set()
    for name, keys in rows:
        name = claim_id(name)
        if name in names or isinstance(keys, (str, bytes, dict)):
            raise ValueError("expected distinct claims and dependency collections")
        names.add(name)
        deps = sorted({_key(key) for key in keys})
        if not deps:
            raise ValueError("claim without dependencies")
        claims.append({"id": name, "dependencies": deps})
    if not claims:
        raise ValueError("empty dependency graph")
    return {"format": FORMAT, "snapshot_id": _pin(snapshot_id), "rules_sha256": _pin(rules_sha256),
            "claims": claims}


def _encode(graph):
    if (not isinstance(graph, dict) or set(graph) != {"format", "snapshot_id", "rules_sha256", "claims"}
            or graph["format"] != FORMAT or not isinstance(graph["claims"], list) or not graph["claims"]):
        raise ValueError(f"expected {FORMAT}")
    snapshot, rules = _pin(graph["snapshot_id"]), _pin(graph["rules_sha256"])
    names, identity = set(), hashlib.sha256()
    postings = defaultdict(list)
    edges = 0
    for ordinal, row in enumerate(graph["claims"]):
        if (not isinstance(row, dict) or set(row) != {"id", "dependencies"} or claim_id(row["id"]) in names
                or not isinstance(row["dependencies"], list) or not row["dependencies"]):
            raise ValueError("invalid claim dependency row")
        names.add(row["id"])
        identity.update(row["id"].encode() + b"\0")
        for key in row["dependencies"]:
            ids = postings[hashlib.sha256(_key(key).encode()).digest()]
            if ids and ids[-1] == ordinal:
                raise ValueError("duplicate dependency for claim")
            ids.append(ordinal)
            edges += 1
            if edges > _MAX_EDGES:
                raise ValueError("too many dependency edges")
    size = _HEADER.size + _ENTRY.size * len(postings) + _ORDINAL.size * edges
    if size > _MAX_BYTES:
        raise ValueError("index exceeds 256 MiB")
    data = bytearray(size)
    _HEADER.pack_into(data, 0, _MAGIC, bytes.fromhex(snapshot), bytes.fromhex(rules),
                      identity.digest(), len(names), len(postings), edges)
    start = _HEADER.size + _ENTRY.size * len(postings)
    count = 0
    for i, key in enumerate(sorted(postings)):
        for ordinal in postings[key]:
            _ORDINAL.pack_into(data, start + 4 * count, ordinal)
            count += 1
        _ENTRY.pack_into(data, _HEADER.size + i * _ENTRY.size, key, count)
    return bytes(data)


def _read(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file() or path.stat().st_size > _MAX_BYTES:
        raise ValueError("expected a regular file up to 256 MiB")
    with path.open("rb") as stream:
        data = stream.read(_MAX_BYTES + 1)
    if len(data) > _MAX_BYTES:
        raise ValueError("input exceeds 256 MiB")
    return data


def _metadata(data, digest):
    if len(data) < _HEADER.size:
        raise ValueError("truncated claim index")
    magic, snapshot, rules, _, claims, keys, edges = _HEADER.unpack_from(data)
    if (magic != _MAGIC or not 0 < claims <= edges <= _MAX_EDGES or not 0 < keys <= edges
            or _HEADER.size + _ENTRY.size * keys + 4 * edges != len(data)):
        raise ValueError("invalid claim index version, counts or size")
    return {"format": INDEX, "snapshot_id": snapshot.hex(), "rules_sha256": rules.hex(),
            "index_sha256": digest, "claims": claims, "keys": keys, "edges": edges, "candidates_only": True}


def build(graph, out):
    """Publish a new private index without overwriting another generation."""
    out = Path(out).absolute()
    _private_output(out)
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new private index outside the public feed store")
    data = _encode(graph)
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "index"
        with stage.open("xb") as stream:
            stage.chmod(0o600)
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(stage, out)
    return _metadata(data, hashlib.sha256(data).hexdigest())


def _backend(path, expected, data):
    # Only an explicitly selected, trusted local plugin can execute in this process.
    import ctypes as ct
    path = Path(path).absolute()
    if hashlib.sha256(_read(path)).hexdigest() != _pin(expected):
        raise ValueError("native library digest mismatch")
    try:
        lookup = ct.CDLL(str(path)).biomount_claim_query_v1
    except (AttributeError, OSError) as exc:
        raise ValueError("unable to load native index ABI v1") from exc
    lookup.restype = ct.c_ssize_t
    lookup.argtypes = [ct.c_char_p, ct.c_size_t, ct.c_char_p, ct.c_size_t, ct.POINTER(ct.c_uint32), ct.c_size_t]
    if lookup(data, len(data), None, 0, None, 0) != 0:
        raise ValueError("invalid native claim index")

    def query(keys, total):
        request = b"".join(keys)
        capacity = min(128, total)
        for _ in range(2):
            out = (ct.c_uint32 * capacity)()
            n = lookup(data, len(data), request, len(request), out, capacity)
            if not 0 < n <= total:
                raise ValueError("unknown dependency key or invalid native result")
            if n <= capacity:
                found = out[:n]
                if found[-1] >= total or any(i >= j for i, j in zip(found, found[1:])):
                    raise ValueError("invalid native claim ordinals")
                return found
            capacity = n
        raise ValueError("unstable native query result")
    return query


class Index:
    """One authenticated immutable byte snapshot shared across repeated queries."""

    def __init__(self, path, expect, *, dependencies=None, native=None, native_sha256=None):
        _pin(expect)
        self._raw = _read(path)
        if hashlib.sha256(self._raw).hexdigest() != expect:
            raise ValueError("claim index digest mismatch")
        self.info = _metadata(self._raw, expect)
        self._keys, self._claims = self.info["keys"], self.info["claims"]
        self._start = _HEADER.size + _ENTRY.size * self._keys
        self._names = None
        if dependencies is not None:
            if _encode(dependencies) != self._raw:
                raise ValueError("dependency graph, identity or claim order changed")
            self._names = [row["id"] for row in dependencies["claims"]]
        if (native is None) != (native_sha256 is None):
            raise ValueError("supply both --native and --native-sha256")
        self._native = _backend(native, native_sha256, self._raw) if native is not None else None
        if self._native is None:
            self._validate()

    def _entry(self, i):
        return _ENTRY.unpack_from(self._raw, _HEADER.size + i * _ENTRY.size)

    def _rows(self, start, stop):
        data = memoryview(self._raw)[self._start + 4 * start:self._start + 4 * stop]
        return (n for (n,) in _ORDINAL.iter_unpack(data))

    def _validate(self):
        seen = bytearray(self._claims)
        previous, start = b"", 0
        for i in range(self._keys):
            digest, stop = self._entry(i)
            if previous >= digest or not start < stop <= self.info["edges"]:
                raise ValueError("invalid claim index directory")
            last = -1
            for n in self._rows(start, stop):
                if not last < n < self._claims:
                    raise ValueError("invalid claim ordinal")
                seen[n] = 1
                last = n
            previous, start = digest, stop
        if start != self.info["edges"] or 0 in seen:
            raise ValueError("incomplete claim index")

    def query(self, changed):
        """Return sorted unique zero-based ordinals. Unknown keys never imply zero impact."""
        if isinstance(changed, (str, bytes)):
            raise ValueError("expected a collection of dependency keys")
        keys = sorted({hashlib.sha256(_key(k).encode()).digest() for k in changed})
        if not 0 < len(keys) <= _MAX_CHANGED:
            raise ValueError("expected 1..65536 distinct changed keys")
        if self._native:
            return self._native(keys, self._claims)
        result = set()
        for key in keys:
            lo, hi = 0, self._keys
            while lo < hi:
                mid = (lo + hi) // 2
                if self._entry(mid)[0] < key:
                    lo = mid + 1
                else:
                    hi = mid
            if lo == self._keys or self._entry(lo)[0] != key:
                raise ValueError("unknown dependency key")
            result.update(self._rows(self._entry(lo - 1)[1] if lo else 0, self._entry(lo)[1]))
        return sorted(result)

    def report(self, changed):
        ordinals = self.query(changed)
        result = {**self.info, "backend": "rust" if self._native else "python", "affected_ordinals": ordinals}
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
    query.add_argument("--native", type=Path, help="trusted local Rust shared library")
    query.add_argument("--native-sha256", help="independently trusted library SHA-256")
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
        index = Index(args.index, args.expect, dependencies=graph, native=args.native, native_sha256=args.native_sha256)
        result = index.report(args.changed)
    print(json.dumps(result, indent=2))
    return 0
