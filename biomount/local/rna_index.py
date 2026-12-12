"""Lossless, column-oriented RNA tables in verified SQLite. Only the requested blocks are decoded."""

from collections.abc import Mapping
from contextlib import closing
import hashlib
import io
from itertools import groupby, islice
import json
import sqlite3
import zlib

from ..fetch import LocalMiss

FORMAT = "biomount.rna-columns.v1"
BLOCK = 1024


def build(source, index):
    from .projections import unpack
    with closing(sqlite3.connect(index)) as db:
        db.executescript("""
        CREATE TABLE records(id TEXT PRIMARY KEY, data TEXT NOT NULL) WITHOUT ROWID;
        CREATE TABLE views(view_id INTEGER PRIMARY KEY, id TEXT, name TEXT, header TEXT, n INTEGER, UNIQUE(id,name));
        CREATE TABLE blocks(id TEXT, name TEXT, segment INTEGER, col INTEGER, data BLOB NOT NULL,
                            PRIMARY KEY(id,name,segment,col)) WITHOUT ROWID;
        CREATE TABLE features(view_id INTEGER, key TEXT, ordinal INTEGER, PRIMARY KEY(view_id,key)) WITHOUT ROWID;
        CREATE TABLE symbols(view_id INTEGER, key TEXT, ordinal INTEGER, PRIMARY KEY(view_id,key,ordinal)) WITHOUT ROWID;
        CREATE TABLE positions(view_id INTEGER, feature INTEGER, ordinal INTEGER,
                               PRIMARY KEY(view_id,feature,ordinal)) WITHOUT ROWID;
        """)
        for entry in json.loads(source.read_bytes()):
            value, tables = unpack(entry, "RNA")
            key = value["id"]
            db.execute("INSERT INTO records VALUES (?,?)", (key, json.dumps(value, sort_keys=True)))
            ordinals = {}
            view_order = ["features.tsv", *sorted(tables.keys() - {"features.tsv"})]
            for name in view_order:
                text = tables[name]
                view = db.execute("INSERT INTO views(id,name) VALUES (?,?)", (key, name)).lastrowid
                if not name.endswith(".tsv"):
                    db.execute("UPDATE views SET n=0 WHERE view_id=?", (view,))
                    db.execute("INSERT INTO blocks VALUES (?,?,0,0,?)", (key, name, zlib.compress(text.encode())))
                    continue
                stream = io.StringIO(text)
                header = next(stream, "").rstrip("\n").split("\t")
                if not text.endswith("\n") or not all(header) or len(set(header)) != len(header):
                    raise ValueError("invalid RNA table header or line ending")
                n = 0
                while True:
                    rows = [line[:-1].split("\t") for line in islice(stream, BLOCK)]
                    if not rows:
                        break
                    if any(len(r) != len(header) for r in rows):
                        raise ValueError("inconsistent RNA table width")
                    if name == "features.tsv":
                        ordinals.update((r[0], i) for i, r in enumerate(rows, n))
                        db.executemany("INSERT INTO features VALUES (?,?,?)",
                                       ((view, r[0], i) for i, r in enumerate(rows, n)))
                        db.executemany("INSERT INTO symbols VALUES (?,?,?)",
                                       ((view, r[1], i) for i, r in enumerate(rows, n)))
                    elif name == "counts.tsv":
                        if any(ordinals.get(r[0]) != i for i, r in enumerate(rows, n)):
                            raise ValueError("misaligned feature and RNA count rows")
                    elif "feature_id" in header:
                        pos = header.index("feature_id")
                        db.executemany("INSERT INTO positions VALUES (?,?,?)",
                                       ((view, ordinals[r[pos]], i) for i, r in enumerate(rows, n)))
                    db.executemany("INSERT INTO blocks VALUES (?,?,?,?,?)", (
                        (key, name, n // BLOCK, i, zlib.compress("\n".join(v).encode())) for i, v in enumerate(zip(*rows))))
                    n += len(rows)
                if name == "counts.tsv" and len(ordinals) != n:
                    raise ValueError("incomplete RNA counts")
                db.execute("UPDATE views SET header=?, n=? WHERE view_id=?", (json.dumps(header), n, view))
        db.commit()


class Tables(Mapping):
    def __init__(self, ds, value):
        self.dataset, self.key = ds, value["id"]
        self._groups = {}
        self.hashes = value["tables_sha256"]
        with closing(ds.connect()) as db:
            meta = db.execute("SELECT name, header, n, view_id FROM views WHERE id=? ORDER BY name", (self.key,)).fetchall()
            self.views = {name: (json.loads(header) if header else None, n) for name, header, n, _ in meta}
            self.ids = {name: ident for name, _, _, ident in meta}
        if self.views.keys() != self.hashes.keys():
            raise ValueError("inconsistent RNA view index")

    def __iter__(self):
        return iter(self.views)

    def __len__(self):
        return len(self.views)

    def __contains__(self, name):
        return name in self.views

    def _columns(self, db, name, segment, indices=None):
        query = "SELECT col,data FROM blocks WHERE id=? AND name=? AND segment=?"
        params = [self.key, name, segment]
        if indices is not None and len(indices) <= 500:
            query += " AND col IN (" + ",".join("?" for _ in indices) + ")"
            params.extend(indices)
        header, n = self.views[name]
        length = min(BLOCK, n - segment * BLOCK)
        values = {}
        for col, block in db.execute(query, params):
            if indices is None or col in indices:
                data = zlib.decompress(block).decode().split("\n")
                if len(data) != length:
                    raise ValueError("invalid RNA column block")
                values[col] = data
        if values.keys() != (set(range(len(header))) if indices is None else set(indices)):
            raise ValueError("incomplete RNA column block")
        return values

    def __getitem__(self, name):
        header, n = self.views[name]
        with closing(self.dataset.connect()) as db:
            if header is None:
                row = db.execute("SELECT data FROM blocks WHERE id=? AND name=?", (self.key, name)).fetchone()
                if not row:
                    raise ValueError("missing RNA view")
                text = zlib.decompress(row[0]).decode()
            else:
                out = io.StringIO()
                out.write("\t".join(header) + "\n")
                for seg in range((n + BLOCK - 1) // BLOCK):
                    cols = self._columns(db, name, seg)
                    for row in zip(*(cols[i] for i in range(len(header)))):
                        out.write("\t".join(row) + "\n")
                text = out.getvalue()
        if hashlib.sha256(text.encode()).hexdigest() != self.hashes[name]:
            raise ValueError("RNA table digest mismatch")
        return text

    def resolve(self, genes):
        result = set()
        with closing(self.dataset.connect()) as db:
            for key in genes:
                args = (self.ids["features.tsv"], key)
                row = db.execute("SELECT ordinal FROM features WHERE view_id=? AND key=?", args).fetchone()
                if not row:
                    matches = db.execute("SELECT ordinal FROM symbols WHERE view_id=? AND key=? LIMIT 2", args).fetchall()
                    if len(matches) != 1:
                        raise LocalMiss("Feature absent or symbol ambiguous. Select a feature_id from features.tsv.")
                    row = matches[0]
                result.add(row[0])
        return result

    def _segments(self, db, name, selected):
        n = self.views[name][1]
        if not selected:
            for segment in range((n + BLOCK - 1) // BLOCK):
                yield segment, range(min(BLOCK, n - segment * BLOCK))
            return
        if name in ("features.tsv", "counts.tsv"):
            ordinals = sorted(selected)
        else:
            placeholders = ",".join("?" for _ in selected)
            sql = ("SELECT ordinal FROM positions WHERE view_id=? AND feature IN (" +
                   placeholders + ") ORDER BY ordinal")
            ordinals = (r[0] for r in db.execute(sql, (self.ids[name], *sorted(selected))))
        for segment, rows in groupby(ordinals, key=lambda i: i // BLOCK):
            yield segment, [i % BLOCK for i in rows]

    def group_rows(self, name, columns, group):
        """Stream one fit's rows. Build a block map from just the grouping column once per view."""
        header, n = self.views[name]
        fields = tuple(header.index(column) for column in columns)
        with closing(self.dataset.connect()) as db:
            key = name, columns
            if key not in self._groups:
                positions = {}
                for segment in range((n + BLOCK - 1) // BLOCK):
                    labels = self._columns(db, name, segment, set(fields))
                    for value in set(zip(*(labels[k] for k in fields))):
                        positions.setdefault(value, []).append(segment)
                self._groups[key] = positions
            for segment in self._groups[key].get(group, ()):
                cols = self._columns(db, name, segment)
                for j, value in enumerate(zip(*(cols[k] for k in fields))):
                    if value == group:
                        yield {k: cols[i][j] for i, k in enumerate(header)}

    def page(self, name, filters, selected, start, end, columns=None):
        """Read filter columns first. Project payload columns only for blocks intersecting this page."""
        header, n = self.views[name]
        lookup = {v: i for i, v in enumerate(header)}
        predicates = {lookup[k]: v for k, v in filters.items()}
        output = {k: lookup[k] for k in (columns or header)}
        page, total = [], 0
        with closing(self.dataset.connect()) as db:
            for seg, rows in self._segments(db, name, selected):
                cache = {}
                if predicates:
                    cache = self._columns(db, name, seg, set(predicates))
                    rows = [j for j in rows if all(cache[i][j] == v for i, v in predicates.items())]
                positions = rows[max(0, start - total):max(0, end - total)]
                total += len(rows)
                if positions:
                    missing = set(output.values()) - cache.keys()
                    if missing:
                        cache.update(self._columns(db, name, seg, missing))
                    page.extend({k: cache[i][j] for k, i in output.items()} for j in positions)
                if not selected and not predicates and total >= end:
                    return page, n
        return page, total
