"""Compile a deterministic, range-addressable catalog from the public projections."""

from collections import Counter
from hashlib import sha256
import io
import gzip
import json
from pathlib import Path
import sqlite3
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from biomount.delta_shards import Shards, U64, locator, LIMIT
from biomount.storage import json_bytes


def _compact(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def _page(rows, codec):
    if codec in ("gzip", "bz2"):
        # One JSON item per line inside the array. A verified block can be
        # sliced by ordinal without decoding a thousand unrelated objects.
        data = b"[" + b",\n".join(map(_compact, rows)) + b"]"
        if len(data) > LIMIT:
            raise ValueError("reduce the shard page size")
        if codec == "bz2":
            import bz2
            return bz2.compress(data)
        # Explicit time and file name headers for portable builds.
        out = io.BytesIO()
        with gzip.GzipFile(fileobj=out, mode="wb", compresslevel=6, mtime=0, filename="") as f:
            f.write(data)
        return out.getvalue()
    import pyarrow as pa
    import pyarrow.parquet as pq
    table = pa.table(dict(key=[x for x, _ in rows], events=[_compact(y) for _, y in rows]))
    buf = io.BytesIO()
    pq.write_table(table, buf, compression="zstd", row_group_size=len(rows), write_statistics=False,
                   use_dictionary=False, store_schema=False)
    return buf.getvalue()


def _groups(db, events, coverage, locate):
    db.execute("CREATE TABLE entries(h BLOB, k TEXT, e BLOB, PRIMARY KEY(h,k,e)) WITHOUT ROWID")
    counts, by_month = Counter(), Counter()
    publishers = set()
    for keys, event in events:
        payload = _compact(event)
        if not keys or not all(isinstance(k, str) and k and k.isprintable() for k in keys):
            raise ValueError("invalid shard key")
        if event.get("origin") == "crossref-publisher":
            # A notice has a shared DOI record and may have per-paper PMID provenance.
            publishers.add(event["id"])
        else:
            counts[event["source"]] += 1
        if event["source"] == "clinvar" and "default_baseline" in coverage["clinvar"]:
            default = coverage["clinvar"]["default_baseline"]
            months = {k.split("|", 1)[0] if "|" in k else default for k in keys}
            if len(months) != 1:
                raise ValueError("mixed comparison windows")
            by_month[months.pop()] += 1
        db.executemany("INSERT OR IGNORE INTO entries VALUES (?, ?, ?)",
                       [(U64.pack(locate(k)), k, payload) for k in keys])
    db.commit()
    previous, key, group = None, None, []
    for h, k, e in db.execute("SELECT h,k,e FROM entries ORDER BY h,k,e"):
        if previous != h:
            if group:
                yield previous, key, group
            previous, key, group = h, k, []
        elif key != k:
            raise ValueError("index fingerprint collision, refuse ambiguous publication")
        group.append(json.loads(e))
    if group:
        yield previous, key, group
    counts["retractions"] += len(publishers)
    for source in coverage:
        coverage[source]["records"] = counts[source]
    if by_month:
        coverage["clinvar"]["by_baseline"] = dict(by_month)


def build(events, out, observed, inputs, coverage, *, codec="parquet", page_size=1024):
    """Publish a new directory only after replaying all pages against their index."""
    if codec not in ("gzip", "bz2", "parquet") or not 1 <= page_size <= 32768:
        raise ValueError("invalid block options")
    out = Path(out)
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new output directory")
    coverage = {k: dict(v) for k, v in coverage.items()}
    blocks, page = [], []
    with TemporaryDirectory(dir=out.parent) as tmp:
        destination = Path(tmp) / "catalog"
        destination.mkdir()
        db = sqlite3.connect(Path(tmp) / "build.sqlite")
        try:
            db.execute("PRAGMA journal_mode=OFF")
            db.execute("PRAGMA synchronous=OFF")
            db.execute("PRAGMA cache_size=-64000")
            with (destination / "radar.blocks").open("xb") as data, (destination / "radar.idx").open("xb") as idx:
                def flush():
                    raw = _page(page, codec)
                    if len(raw) > LIMIT:
                        raise ValueError("reduce the shard page size")
                    blocks.append([data.tell(), len(raw), len(page), sha256(raw).hexdigest()])
                    data.write(raw)
                    page.clear()

                for h, key, records in _groups(db, events, coverage, locator(codec)):
                    idx.write(h)
                    page.append([key, records])
                    if len(page) == page_size:
                        flush()
                if page:
                    flush()
                count = idx.tell() // 8
        finally:
            db.close()
        index = sha256((destination / "radar.idx").read_bytes()).hexdigest()
        doc = json_bytes(dict(observed=observed, coverage=coverage, inputs=inputs, codec=codec,
                              keys=count, index_sha256=index, blocks=blocks))
        (destination / "radar.json").write_bytes(doc)
        with Shards(destination, expect=sha256(doc).hexdigest()) as reader:
            result = reader.verify_all()
        destination.rename(out)
    return result
