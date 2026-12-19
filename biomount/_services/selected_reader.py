"""Stream selected public fields from content-pinned local sources.

The projection is an input to the existing table reader. Live replay checks the
original object *and* reproduces the projection. No path is taken from file data.
"""

from contextlib import contextmanager
import csv
from hashlib import sha256
import io
import math

from . import execution, evidence_session
from .snapshots import safe_path

ARRAYS = (".h5ad", ".zarr")
COLUMNS = (".parquet", ".arrow", ".feather")
VARIANTS = (".vcf", ".vcf.gz", ".vcf.bgz", ".vcf.bgzf")


def fingerprint(path):
    """Streaming SHA-256 for a file, or a path-bound manifest root for a directory."""
    if path.is_symlink():
        raise ValueError("links in a selected source")
    if path.is_dir():
        if path.suffix != ".zarr":
            raise ValueError("expected a local Zarr store")
        entries = []
        for part in sorted(path.rglob("*")):
            if part.is_symlink() or len(entries) >= 1_000_000:
                raise ValueError("linked or oversized Zarr store")
            if not part.is_dir():
                entries.append([part.relative_to(path).as_posix(), fingerprint(part)])
        if not entries:
            raise ValueError("empty Zarr store")
        return execution.digest(entries)
    if not path.is_file():
        raise ValueError("expected a regular local file")
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _fields(header, cols):
    if len(set(header)) != len(header) or not all(isinstance(s, str) and s.isprintable() and s for s in header):
        raise ValueError("invalid or duplicate field name")
    if "log2fc" in cols and "log2fc" not in header:
        cols = (cols - {"log2fc"}) | {"log2FoldChange"}
    if "padj" in cols and "pvalue" in header:
        cols = cols | {"pvalue"}
    if not cols <= set(header):
        raise ValueError("missing selected field")
    return sorted(cols)


def _scalar(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if value is None or isinstance(value, float) and math.isnan(value):
        return "NA"
    if type(value) in (int, float, str, bool):
        return str(value)
    raise ValueError("expected scalar annotation values")


def _delimited(path, key, ids, cols):
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        source = csv.reader(stream, delimiter="," if path.suffix == ".csv" else "\t", strict=True)
        header = next(source, [])
        keep = _fields(header, cols)
        pos, indices = header.index(key), [header.index(k) for k in keep]
        yield keep
        for row in source:
            if len(row) != len(header):
                raise ValueError("invalid table width")
            if row[pos] in ids:
                yield [row[j] for j in indices]


def _columnar(path, key, ids, cols, engine):
    from . import columnar
    pa, pq = columnar._arrow()
    import pyarrow.compute as pc

    with pa.memory_map(str(path), "r") as mmap:
        if path.suffix == ".parquet":
            table = pq.ParquetFile(mmap)
            # Never follow paths embedded in Parquet metadata.
            if any(table.metadata.row_group(i).column(j).file_path
                   for i in range(table.num_row_groups) for j in range(table.metadata.num_columns)):
                raise ValueError("external Parquet chunks are not allowed")
            schema = table.schema_arrow
            keep = _fields(schema.names, cols)
            batches = table.iter_batches(batch_size=65536, columns=keep, use_threads=False)
            schema = pa.schema([schema.field(c) for c in keep])
        else:
            table = pa.ipc.open_file(mmap)
            keep = _fields(table.schema.names, cols)
            batches = (table.get_batch(i).select(keep) for i in range(table.num_record_batches))
            schema = pa.schema([table.schema.field(c) for c in keep])
        if not (pa.types.is_string(schema.field(key).type) or pa.types.is_large_string(schema.field(key).type)
                or pa.types.is_integer(schema.field(key).type)):
            raise ValueError("expected a string or integer entity column")
        yield keep
        if engine == "duckdb":
            # Bind Arrow objects only. SQL contains no paths or row literals.
            quote = lambda name: '"' + name.replace('"', '""') + '"'
            if len({x.casefold() for x in keep}) != len(keep):
                raise ValueError("DuckDB needs distinct case-insensitive column names")
            with columnar._connection() as db:
                db.register("src", pa.RecordBatchReader.from_batches(schema, batches))
                db.register("wanted", pa.table({"id": sorted(ids)}))
                query = f"SELECT src.* FROM src SEMI JOIN wanted ON CAST(src.{quote(key)} AS VARCHAR)=wanted.id"
                cursor = db.execute(query)
                while rows := cursor.fetchmany(4096):
                    for row in rows:
                        yield [_scalar(v) for v in row]
        else:
            wanted = pa.array(sorted(ids), type=pa.string())
            for batch in batches:
                mask = pc.is_in(pc.cast(batch.column(key), pa.string()), value_set=wanted)
                for row in batch.filter(mask).to_pylist():
                    yield [_scalar(row[k]) for k in keep]


@contextmanager
def _var(path, axis="var"):
    if axis not in ("var", "obs"):
        raise ValueError("unsupported annotation axis")
    try:
        if path.suffix == ".h5ad":
            import h5py
            with h5py.File(path, "r") as file:
                def read(group, key):
                    if not isinstance(group.get(key, getlink=True), h5py.HardLink):
                        raise ValueError("refusing linked HDF5 objects")
                    obj = group[key]
                    if isinstance(obj, h5py.Dataset) and (obj.is_virtual or obj.external):
                        raise ValueError("refusing external HDF5 data")
                    return obj
                yield read(file, axis), read
        else:
            import zarr
            yield zarr.open_group(str(path), mode="r")[axis], lambda group, key: group[key]
    except ImportError as exc:
        raise ValueError("install the matching local h5py or zarr extra") from exc


def _obs_fields(obs):
    if hasattr(obs, "keys"):
        return set(obs.keys())
    fields = set(obs.dtype.names or ())
    if obs.ndim != 1 or obs.shape[0] > 1_000_000 or len(fields & {"index", "_index"}) != 1:
        raise ValueError("expected a bounded observation table with one cell index")
    return fields


def _legacy_observations(obs, read, cols):
    """AnnData's older compound obs table stores category names separately in uns."""
    import h5py
    fields = _obs_fields(obs)
    index = "index" if "index" in fields else "_index"
    if index in cols - {"_index"} or _scalar(obs.attrs.get("_index", index)) != index:
        raise ValueError("ambiguous cell index or index used as a design label")
    keep = _fields(fields | {"_index"}, cols)
    names = [index if k == "_index" else k for k in keep]
    file = obs.file
    uns = read(file, "uns") if file.get("uns", getlink=True) is not None else None
    if uns is not None and not isinstance(uns, h5py.Group):
        raise ValueError("invalid category container")
    levels = {}
    for k in names:
        dtype = obs.dtype.fields[k][0]
        if dtype.kind not in "iu" and h5py.check_string_dtype(dtype) is None:
            raise ValueError("expected an integer or string observation field")
        key = k + "_categories"
        if k == index or uns is None or uns.get(key, getlink=True) is None:
            continue
        labels = read(uns, key)
        if (dtype.kind not in "iu" or not isinstance(labels, h5py.Dataset) or labels.ndim != 1
                or not 0 < len(labels) <= 1_000_000
                or labels.dtype.kind not in "iu" and h5py.check_string_dtype(labels.dtype) is None):
            raise ValueError("invalid observation categories")
        levels[k] = [_scalar(x) for x in labels[:].tolist()]
        if len(set(levels[k])) != len(levels[k]):
            raise ValueError("duplicate observation categories")
    yield keep
    table = obs.fields(names)
    for offset in range(0, len(obs), 16384):
        for cells in table[offset:offset + 16384].tolist():
            row = []
            for name, value in zip(names, cells):
                if name in levels:
                    if not 0 <= value < len(levels[name]):
                        raise ValueError("missing or invalid observation category code")
                    value = levels[name][value]
                row.append(_scalar(value))
            yield row


def _annotations(path, key, ids, cols, *, axis="var"):
    # Session projections use only var. Only the local design check opts into obs.
    try:
        import numpy as np
    except ImportError as exc:
        raise ValueError("install the optional omics extra for feature annotations") from exc
    with _var(path, axis) as (group, read):
        if not hasattr(group, "keys"):
            if path.suffix == ".h5ad" and axis == "obs" and key == "_index" and ids is None:
                yield from _legacy_observations(group, read, cols)
                return
            raise ValueError("expected an annotation group")
        index = _scalar(group.attrs.get("_index", "_index"))
        fields = set(group.keys())
        if "/" in index or index not in fields or key not in (index, "_index") and key not in fields:
            raise ValueError("unknown annotation index")
        if axis == "obs" and key == "_index" and index in cols - {"_index"}:
            raise ValueError("the cell index cannot also identify the experimental unit")
        keep = _fields(fields | {key}, cols)
        arrays = {k: read(group, index if k == "_index" else k) for k in keep}
        entity = arrays[key]
        if getattr(entity, "ndim", None) != 1:
            raise ValueError("expected a one-dimensional annotation key")
        yield keep
        for start in range(0, entity.shape[0], 65536):
            end = min(start + 65536, entity.shape[0])
            keys = entity[start:end].tolist()
            selected = (np.arange(len(keys)) if ids is None else
                        np.array([i for i, name in enumerate(keys) if _scalar(name) in ids], dtype=int))
            if not len(selected):
                continue
            batch = []
            for array in arrays.values():
                if hasattr(array, "shape"):
                    if array.ndim != 1 or array.shape[0] != entity.shape[0]:
                        raise ValueError("unaligned annotation column")
                    data = array[start:end][selected].tolist()
                elif array.attrs.get("encoding-type") in ("nullable-integer", "nullable-boolean",
                                                          "nullable-string-array"):
                    values, mask = read(array, "values"), read(array, "mask")
                    if values.shape != entity.shape or mask.shape != entity.shape or mask.dtype.kind != "b":
                        raise ValueError("unaligned nullable annotation column")
                    data = [None if missing else x for x, missing in
                            zip(values[start:end][selected].tolist(), mask[start:end][selected])]
                else:
                    if array.attrs.get("encoding-type") != "categorical":
                        raise ValueError("unsupported annotation encoding")
                    codes, categories = read(array, "codes"), read(array, "categories")
                    if codes.shape != entity.shape or categories.ndim != 1 or codes.dtype.kind not in "iu":
                        raise ValueError("unaligned category codes")
                    data = []
                    for i in codes[start:end][selected]:
                        if not -1 <= i < categories.shape[0]:
                            raise ValueError("invalid category code")
                        value = None if i == -1 else categories[int(i)]
                        data.append(value.item() if hasattr(value, "item") else value)
                batch.append([_scalar(v) for v in data])
            yield from zip(*batch)


def project(root, declaration, path, requests, public):
    key, where = declaration["key"], declaration.get("where", {})
    ids, cols = {row for row, _ in requests}, {field for _, field in requests}
    cols.update([key, *where, *declaration.get("identity", [])])
    if not ids or len(cols) > 1024 or not isinstance(where, dict):
        raise ValueError("projection needs a bounded set of explicit field selectors")
    if declaration.get("check_bh"):
        raise ValueError("verify BH on a declared full family, not a selected projection")
    engine = declaration.get("engine", "arrow")
    if engine not in ("arrow", "duckdb") or "engine" in declaration and path.suffix not in COLUMNS:
        raise ValueError("select arrow or duckdb for a columnar table")
    if declaration.get("tabix") and not path.name.endswith(VARIANTS[1:]):
        raise ValueError("tabix requires a BGZF VCF")
    index = safe_path(root, path.relative_to(root).as_posix() + ".tbi") if declaration.get("tabix") else None
    raw = fingerprint(path)
    sidecar = fingerprint(index) if index else None
    if path.name.endswith(VARIANTS):
        if key != "allele":
            raise ValueError("VCF key must be allele")
        from .vcf_projection import variant_rows
        it = variant_rows(path, declaration.get("assembly"), public, ids, cols, index)
    elif path.suffix in COLUMNS:
        it = _columnar(path, key, ids, cols, engine)
    elif path.suffix in ARRAYS:
        it = _annotations(path, key, ids, cols)
    elif path.suffix in (".tsv", ".csv", ".txt"):
        it = _delimited(path, key, ids, cols)
    else:
        raise ValueError("unsupported projected file type")
    try:
        header = next(it)
        pos = header.index(key)
        filters = [(header.index(k), v) for k, v in where.items()]
        records, total = {}, 0
        for row in it:
            if any(row[i] != v for i, v in filters):
                continue
            identity = row[pos]
            if identity not in ids or identity in records:
                raise ValueError("ambiguous selected row identity")
            total += sum(len(v) + 1 for v in row)
            if total > evidence_session.MAX_OBJECT:
                raise ValueError("selected fields exceed the portable projection budget")
            records[identity] = row
    except (StopIteration, KeyError, OSError, IndexError, TypeError, RuntimeError) as exc:
        raise ValueError("invalid selected source") from exc
    if fingerprint(path) != raw or index and fingerprint(index) != sidecar:
        raise ValueError("source changed during projection")
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(records[k] for k in sorted(records))
    return raw, sidecar, buf.getvalue().encode()
