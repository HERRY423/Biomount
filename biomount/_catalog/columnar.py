"""Query verified Parquet releases or authenticate a local file as opaque bytes."""

import argparse
from contextlib import closing, contextmanager, ExitStack
from itertools import islice, zip_longest
import json
import os
import re
import stat
from pathlib import Path
import sqlite3
import tempfile
from threading import Lock

from . import clinvar_variants, columnar_blocks, local, policy, variants
from .assemblies import DATASET_BUILDS
from .config import CONFIG
from .execution import digest
from .projects import json_bytes
from .recheck import _safe_output
from .reference import chromosome
from .snapshots import safe_path

LEGACY = "biomount.columnar.v1"
FORMAT = "biomount.columnar.v2"
CLINVAR = "clinvar-variants"
DELTA = ("source", "key", "change", "before", "after")
SCAN_BATCH = 4096
ROW_GROUP = 65_536
EXTENSIONS = ("bam", "cram", "vcf", "vcf.gz", "h5ad", "bin")


def _arrow():
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise ValueError("Parquet needs the optional biomount[columnar] extra") from exc
    return pa, pq


def _schema(dataset):
    pa, _ = _arrow()
    text, integer = pa.string(), pa.int64()
    fields = [("chrom", text), ("position", integer), ("vrs_id", text)]
    if dataset == CLINVAR:
        fields += [("variation_id", integer), ("vcv", text), ("allele_id", integer),
                   ("ref_vcf", text), ("alt_vcf", text), ("clnsig_class", text),
                   ("clnsig_raw", text), ("review_status", text), ("stars", integer),
                   ("submitters", integer), ("last_evaluated", text)]
    else:
        fields += [("allele", text), ("rsids", pa.list_(text)), ("ac", integer),
                   ("an", integer), ("af", pa.float64()), ("filters", pa.list_(text)),
                   ("homozygote_count", integer), ("joint_ac", integer), ("joint_an", integer)]
    return pa.schema(fields)


def _write(path, rows, schema, *, proof=None):
    pa, pq = _arrow()
    iterator = iter(rows)
    n = 0
    with path.open("xb") as stream:
        try:
            with pq.ParquetWriter(stream, schema, compression="zstd") as writer:
                # Convert small Python batches, retaining only typed Arrow
                # buffers until a full row group can be compressed together.
                chunks, pending = [], 0
                while batch := list(islice(iterator, min(SCAN_BATCH, ROW_GROUP-pending))):
                    chunks.append(pa.RecordBatch.from_pylist(batch, schema=schema))
                    pending += len(batch)
                    n += len(batch)
                    if pending == ROW_GROUP:
                        writer.write_table(pa.Table.from_batches(chunks), row_group_size=ROW_GROUP)
                        chunks, pending = [], 0
                if chunks:
                    writer.write_table(pa.Table.from_batches(chunks), row_group_size=ROW_GROUP)
        except BaseException:
            stream.close()
            path.unlink(missing_ok=True)
            raise
    if proof is not None:
        return {"rows": n, **columnar_blocks.build(path, proof)}
    return {"rows": n, "sha256": local._hash(path).removeprefix("sha256:")}


def write_delta(path, rows):
    """Write a fixed-schema observatory delta, including empty and all-null columns."""
    pa, _ = _arrow()

    def checked():
        for row in rows:
            if (not isinstance(row, dict) or row.keys() != set(DELTA)
                    or any(v is not None and not isinstance(v, str) for v in row.values())):
                raise ValueError("expected five string or null fields in an observatory delta")
            yield row

    return _write(Path(path), checked(), pa.schema([(k, pa.string()) for k in DELTA]))


def _has_table(db, name):
    return bool(db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)).fetchone())


def _clinvar(db, assembly):
    # Use the existing location index to cluster row groups for genomic range scans.
    with_vcv = _has_table(db, "accessions")
    accession = "a.accession" if with_vcv else "NULL"
    join = "LEFT JOIN accessions a USING (variation_id)" if with_vcv else ""
    rows = db.execute(
        f"SELECT v.*, {accession} FROM variants v {join} WHERE v.assembly=? "
        "ORDER BY v.chrom,v.pos_vcf,v.ref_vcf,v.alt_vcf,v.variation_id", (assembly,))
    for raw in rows:
        row = dict(zip((*clinvar_variants.FIELDS, "vcv"), raw))
        row.pop("assembly")
        row["position"] = row.pop("pos_vcf")
        yield row


def _sites(db, assembly):
    # records.id is the representative allele, not an input ALT offset. Older
    # installed slices may not have a lineage or aliases table.
    vrs = ("(SELECT vrs FROM lineage WHERE lineage.id=records.id LIMIT 1)"
           if _has_table(db, "lineage") else "NULL")
    for allele, data, vrs_id in db.execute(f"SELECT id,data,{vrs} FROM records ORDER BY id"):
        rsids, pop, joint = json.loads(data)
        edit = variants.parse_edit(allele, assembly)
        yield {"chrom": edit.contig.chrom, "position": edit.start + 1, "allele": allele,
               "vrs_id": vrs_id, "rsids": rsids, "ac": pop.get("ac"), "an": pop.get("an"),
               "af": pop.get("af"), "filters": pop.get("filters"), "homozygote_count": pop.get("homozygote_count"),
               "joint_ac": (joint or {}).get("ac"), "joint_an": (joint or {}).get("an")}


@contextmanager
def _source(name, release, assembly):
    if not isinstance(name, str) or (name != CLINVAR and name not in local.SITE_DATASETS):
        raise ValueError("expected clinvar-variants or an installed gnomad-sites dataset")
    if assembly not in ("GRCh37", "GRCh38") or (name != CLINVAR and DATASET_BUILDS[name.split(":")[1]] != assembly):
        raise ValueError("incompatible columnar assembly")
    dataset = local.load(name, release)
    paths = [dataset.index, dataset.directory / "dataset.json", *(dataset.directory / f for f in dataset.meta["files"])]
    stamps = local.pointer_stamps(paths)
    local.verify(dataset, rebuild=False)
    source = {**dataset.version, "url_sha256": digest(dataset.meta["source_url"])}
    with closing(dataset.connect()) as db:
        db.execute("BEGIN")
        if name == CLINVAR:
            if db.execute("SELECT format,review_table FROM metadata").fetchall() != [
                (clinvar_variants.FORMAT, clinvar_variants.STAR_TABLE)
            ]:
                raise ValueError("unexpected ClinVar index version")
            source["complete_release"] = clinvar_variants._complete(db, dataset, assembly)
            rows = _clinvar(db, assembly)
        else:
            complete, original, version = db.execute("SELECT complete,input_sha,data_version FROM meta").fetchone()
            source.update(complete_regions=bool(complete), input_sha256=original, data_version=version)
            rows = _sites(db, assembly)
        yield source, rows
    if local.pointer_stamps(paths) != stamps:
        raise ValueError("columnar source changed during operation")


def _export(args):
    schema = _schema(args.dataset)
    dest = args.out.resolve()
    if args.out.is_symlink() or dest.exists() or dest.is_relative_to(CONFIG.data_dir.resolve()):
        raise ValueError("use a new private output directory outside the local registry")
    _safe_output(dest)
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "projection"
        stage.mkdir(mode=0o700)
        with _source(args.dataset, args.release, args.assembly) as (source, rows):
            table = _write(stage / "records.parquet", rows, schema, proof=stage / "records.merkle")
            if not table["rows"] and args.dataset == CLINVAR:
                raise ValueError("no ClinVar rows for this assembly")
        manifest = {"format": FORMAT, "dataset": args.dataset, "assembly": args.assembly,
                    "source": source, "table": table}
        manifest["projection_id"] = digest(manifest)
        (stage / "manifest.json").write_bytes(json_bytes(manifest))
        stage.rename(dest)
    return manifest


def _ranges(table):
    """Only use inclusive bounds that the full verifier checks against actual rows."""
    def bounds(column):
        stats = column.statistics
        return (stats.min, stats.max) if stats and stats.has_min_max else None

    for i in range(table.metadata.num_row_groups):
        group = table.metadata.row_group(i)
        yield bounds(group.column(0)), bounds(group.column(1))


def _replay(table, groups):
    for i, ranges in enumerate(groups):
        for batch in table.iter_batches(batch_size=SCAN_BATCH, row_groups=[i], use_threads=False):
            for row in batch.to_pylist():
                for field, bounds in zip(("chrom", "position"), ranges):
                    value = row[field]
                    if bounds is not None and value is not None and not bounds[0] <= value <= bounds[1]:
                        raise ValueError("Parquet row group statistics exclude a source row")
                yield row


def _connection():
    try:
        import duckdb
    except ImportError as exc:
        raise ValueError("query needs the optional biomount[columnar] extra") from exc
    opts = {"enable_external_access": "false", "threads": "1", "memory_limit": "128MB"}
    return closing(duckdb.connect(":memory:", config=opts))


def _query(conn, table, groups, manifest, chrom, start, end, limit, reader=None):
    import duckdb
    import pyarrow.compute as pc
    pa, _ = _arrow()
    if not isinstance(chrom, str) or not all(type(x) is int for x in (start, end, limit)):
        raise ValueError("expected chromosome name and integer bounds and limit")
    contig = chromosome(manifest["assembly"], chrom)
    if not 1 <= start <= end <= contig.length or not 1 <= limit <= 1000:
        raise ValueError("use a valid 1-based closed interval and a limit of 1 to 1000")
    selected = [i for i, (c, p) in enumerate(groups)
                if (c is None or c[0] <= contig.chrom <= c[1]) and (p is None or p[0] <= end and start <= p[1])]

    # DuckDB 1.2.0 can push a null-typed predicate into PyArrow 17. Keep the
    # inclusive filter typed and streaming, then let DuckDB do the global top-k.
    def matches():
        for batch in table.iter_batches(batch_size=SCAN_BATCH, row_groups=selected, use_threads=False):
            pos = batch.column("position")
            in_range = pc.and_(pc.greater_equal(pos, start), pc.less_equal(pos, end))
            yield batch.filter(pc.and_(pc.equal(batch.column("chrom"), contig.chrom), in_range))

    stream = pa.RecordBatchReader.from_batches(table.schema_arrow, matches())
    # DuckDB only receives Arrow batches, never a filename, URL, extension or SQL from the caller.
    key = "variation_id" if manifest["dataset"] == CLINVAR else "allele"
    try:
        conn.register("slice_rows", stream)
        try:
            rows = conn.execute(f"SELECT * FROM slice_rows ORDER BY position,{key} LIMIT ?",
                                [limit + 1]).fetchall()
        finally:
            conn.unregister("slice_rows")
    except duckdb.Error as exc:
        raise ValueError("Parquet query failed: " + str(exc)) from exc
    result = {"projection_id": manifest["projection_id"], "dataset": manifest["dataset"],
              "assembly": manifest["assembly"], "release": manifest["source"]["release"],
              "chrom": contig.chrom, "start": start, "end": end, "truncated": len(rows) > limit,
              "records": [dict(zip(table.schema_arrow.names, row)) for row in rows[:limit]]}
    if reader is not None:
        result["verification"] = {"scope": "pinned_blocks", "source_rechecked": False,
                                  "table_bytes": manifest["table"]["bytes"], "data_bytes_read": reader.data_bytes,
                                  "proof_bytes_read": reader.proof_bytes, "groups_read": len(selected),
                                  "groups_total": len(groups)}
    return result


def _opaque_meta(m):
    """Names are claims by the operator. They select neither a parser nor an external path."""
    if not (set(m) == {"format", "profile", "dataset", "extension", "assembly", "source", "table"}
            and m["format"] == FORMAT and m["profile"] == m["dataset"] == "opaque"
            and m["extension"] in EXTENSIONS and isinstance(m["assembly"], str)
            and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}", m["assembly"])
            and isinstance(m["source"], dict) and set(m["source"]) == {"release"}
            and isinstance(m["source"]["release"], str) and m["source"]["release"].strip()
            and m["source"]["release"].isprintable() and len(m["source"]["release"].encode()) <= 1024
            and isinstance(m["table"], dict) and set(m["table"]) == {"sha256", "bytes", "merkle_root"}
            and all(isinstance(m["table"][k], str) and re.fullmatch("[0-9a-f]{64}", m["table"][k])
                    for k in ("sha256", "merkle_root"))):
        raise ValueError("invalid opaque projection metadata")
    list(columnar_blocks._layout(m["table"]["bytes"]))
    return "records." + m["extension"]


def pack_bytes(path, out, *, extension, release, assembly="none"):
    """Copy one explicitly chosen regular file. Authenticate bytes without interpreting their contents."""
    path, out = Path(path), Path(out)
    dest = out.resolve()
    if out.is_symlink() or dest.exists() or dest.is_relative_to(CONFIG.data_dir.resolve()):
        raise ValueError("use a new private output directory outside the local registry")
    _safe_output(dest)
    if extension not in EXTENSIONS or path.is_symlink() or not path.is_file():
        raise ValueError("expected a regular file and a supported extension")
    stamp = local._stamp(path)
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "projection"
        stage.mkdir(mode=0o700)
        data = stage / ("records." + extension)
        flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_BINARY", 0)
        with os.fdopen(os.open(path, flags), "rb") as source, data.open("xb") as output:
            info = os.fstat(source.fileno())
            if not stat.S_ISREG(info.st_mode) or (info.st_dev, info.st_ino, info.st_size) != stamp[:3]:
                raise ValueError("source changed before packing")
            for block in iter(lambda: source.read(1 << 20), b""):
                if output.tell() + len(block) > stamp[2]:
                    raise ValueError("source grew during packing")
                output.write(block)
            if output.tell() != stamp[2] or local._stamp(path) != stamp:
                raise ValueError("source changed during packing")
        table = columnar_blocks.build(data, stage / "records.merkle")
        doc = {"format": FORMAT, "profile": "opaque", "dataset": "opaque", "extension": extension,
               "source": {"release": release}, "assembly": assembly, "table": table}
        _opaque_meta(doc)
        doc["projection_id"] = digest(doc)
        (stage / "manifest.json").write_bytes(json_bytes(doc))
        stage.rename(dest)
    return doc


@contextmanager
def _regular_stream(path):
    # A FIFO must never stall a verifier, even if substituted after enumeration.
    if not path.is_file():
        raise ValueError("expected a regular projection file")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_BINARY", 0)
    with os.fdopen(os.open(path, flags), "rb", buffering=0) as f:
        if not stat.S_ISREG(os.fstat(f.fileno()).st_mode):
            raise ValueError("expected a regular projection file")
        yield f


def _manifest(root, expect, *, allow_opaque=False):
    with _regular_stream(safe_path(root, "manifest.json")) as stream:
        raw = stream.read(1024 * 1024 + 1)
    if len(raw) > 1024 * 1024:
        raise ValueError("oversized columnar manifest")
    m = json.loads(raw)
    if (not isinstance(m, dict) or m.get("format") not in (FORMAT, LEGACY) or raw != json_bytes(m)
            or not isinstance(m.get("source"), dict) or not isinstance(m.get("table"), dict)
            or m.get("projection_id") != digest({k: v for k, v in m.items() if k != "projection_id"})
            or (expect is not None and m["projection_id"] != expect)):
        raise ValueError("columnar manifest or expected digest mismatch")
    if "profile" in m or "extension" in m or m.get("dataset") == "opaque":
        if not allow_opaque or not expect:
            raise ValueError("opaque bytes require --expect and do not support columnar queries")
        filename = _opaque_meta({k: v for k, v in m.items() if k != "projection_id"})
        names = {"manifest.json", "records.merkle", filename}
        if {p.name for p in root.iterdir()} != names or not all(safe_path(root, n).is_file() for n in names):
            raise ValueError("unexpected opaque file inventory")
        return m
    meta = m["table"]
    hashes = ("sha256", "merkle_root") if m["format"] == FORMAT else ("sha256",)
    if (type(meta.get("rows")) is not int or meta["rows"] < 0
            or any(not isinstance(meta.get(k), str) or not re.fullmatch("[0-9a-f]{64}", meta[k]) for k in hashes)):
        raise ValueError("invalid columnar counts or digests")
    names = {"manifest.json", "records.parquet"}
    if m["format"] == FORMAT:
        names.add("records.merkle")
    if {p.name for p in root.iterdir()} != names:
        raise ValueError("unexpected columnar file inventory")
    return m


@contextmanager
def _open_table(root, m, *, pinned):
    _, pq = _arrow()
    path = safe_path(root, "records.parquet")
    with ExitStack() as stack:
        reader = None
        if m["format"] == FORMAT:
            proof = safe_path(root, "records.merkle")
            data = stack.enter_context(_regular_stream(path))
            index = stack.enter_context(_regular_stream(proof))
            reader = stack.enter_context(columnar_blocks.VerifiedFile(data, index, m["table"]))
            if not pinned:
                reader.check_all(m["table"]["sha256"])
        elif pinned:
            raise ValueError("pinned queries require a v2 projection, re-export the local release")
        elif local._hash(path) != "sha256:" + str(m["table"].get("sha256")):
            raise ValueError("Parquet digest mismatch")
        table = stack.enter_context(pq.ParquetFile(reader if reader is not None else path,
                                                   memory_map=False, pre_buffer=False))
        if table.schema_arrow != _schema(m["dataset"]) or table.metadata.num_rows != m["table"].get("rows"):
            raise ValueError("Parquet schema or row count mismatch")
        yield table, list(_ranges(table)), reader


@contextmanager
def open_pinned(directory, *, expect):
    """Query a trusted, immutable projection ID, independently of today's installed release.

    The callable is serial and valid only inside this context. Its cached metadata
    and all payload bytes are authenticated against the same external commitment.
    """
    if not expect:
        raise ValueError("pinned queries require an independently trusted --expect projection ID")
    with policy.mount("offline"):
        root = Path(directory).resolve()
        m = _manifest(root, expect)
        with _open_table(root, m, pinned=True) as (table, groups, reader), _connection() as conn:
            lock = Lock()  # The seek cursor and the DuckDB registration belong to one call at a time.
            closed = False

            def query(chrom, start, end, limit=100):
                with lock:
                    if closed:
                        raise ValueError("closed columnar query handle")
                    try:
                        return _query(conn, table, groups, m, chrom, start, end, limit, reader)
                    finally:
                        reader.reset()

            try:
                yield query
            finally:
                with lock:
                    closed = True


@contextmanager
def open_bytes(directory, *, expect):
    """Read pinned v2 payload bytes on any OS. Every returned range is checked against its Merkle root."""
    if not expect:
        raise ValueError("byte reads require an independent projection ID")
    root = Path(directory).resolve()
    with policy.mount("offline"):
        m = _manifest(root, expect, allow_opaque=True)
        if m["format"] != FORMAT:
            raise ValueError("byte reads require v2 Merkle proofs")
        files = [safe_path(root, "records." + ext) for ext in (m.get("extension", "parquet"), "merkle")]
        with ExitStack() as stack:
            data, proof = (stack.enter_context(_regular_stream(p)) for p in files)
            reader = stack.enter_context(columnar_blocks.VerifiedFile(data, proof, m["table"]))
            stack.callback(reader.reset)
            yield reader


def _read(args):
    if getattr(args, "pinned", False):
        with open_pinned(args.directory, expect=args.expect) as query:
            return query(args.chrom, args.start, args.end, args.limit)
    root = args.directory.resolve()
    paths = sorted(root.iterdir())
    stamps = local.pointer_stamps(paths)
    m = _manifest(root, args.expect, allow_opaque=args.columnar_action == "verify")
    if m.get("profile") == "opaque":
        with open_bytes(root, expect=args.expect) as reader:
            reader.check_all(m["table"]["sha256"])
        if sorted(root.iterdir()) != paths or local.pointer_stamps(paths) != stamps:
            raise ValueError("opaque file changed during verification")
        return m
    with _open_table(root, m, pinned=False) as (table, groups, _):
        with _source(m["dataset"], m["source"]["release"], m["assembly"]) as (source, rows):
            if source != m["source"]:
                raise ValueError("projection differs from the installed source")
            if args.columnar_action == "verify":
                if any(a != b for a, b in zip_longest(rows, _replay(table, groups))):
                    raise ValueError("Parquet rows differ from the installed source")
                result = m
            else:
                with _connection() as conn:
                    result = _query(conn, table, groups, m, args.chrom, args.start, args.end, args.limit)
    if sorted(root.iterdir()) != paths or local.pointer_stamps(paths) != stamps:
        raise ValueError("Parquet file changed during operation")
    return result


def add_parser(sub):
    parser = sub.add_parser("columnar", allow_abbrev=False, help=__doc__, description=__doc__)
    _options(parser)
    return parser


def _options(parser):
    actions = parser.add_subparsers(dest="columnar_action", required=True)
    pack = actions.add_parser("pack", allow_abbrev=False, help="copy one file with byte-level Merkle proofs")
    pack.add_argument("path", type=Path)
    pack.add_argument("--out", required=True, type=Path)
    pack.add_argument("--release", required=True)
    pack.add_argument("--assembly", default="none", help="operator-supplied assembly label")
    pack.add_argument("--extension", choices=EXTENSIONS, required=True, help="label only, no content parsing")
    export = actions.add_parser("export", allow_abbrev=False, help="project one installed release into Parquet")
    export.add_argument("--dataset", required=True, help="clinvar-variants or gnomad-sites:DATASET:STRATUM")
    export.add_argument("--assembly", choices=("GRCh37", "GRCh38"), default="GRCh38")
    export.add_argument("--release", required=True)
    export.add_argument("--out", required=True, type=Path)
    for action in ("verify", "query"):
        p = actions.add_parser(action, allow_abbrev=False)
        p.add_argument("directory", type=Path)
        p.add_argument("--expect", help="independent projection ID")
        if action == "query":
            p.add_argument("--pinned", action="store_true",
                           help="verify only blocks read against an independently trusted v2 --expect ID, "
                                "without checking the installed source")
            p.add_argument("--chrom", required=True)
            p.add_argument("--start", type=int, required=True, help="first 1-based position, inclusive")
            p.add_argument("--end", type=int, required=True, help="last 1-based position, inclusive")
            p.add_argument("--limit", type=int, default=100)


def run(args):
    with policy.mount("offline"):
        try:
            if args.columnar_action == "pack":
                return pack_bytes(args.path, args.out, release=args.release,
                                  extension=args.extension, assembly=args.assembly)
            return _export(args) if args.columnar_action == "export" else _read(args)
        except sqlite3.Error as exc:
            raise ValueError("unreadable local columnar source") from exc


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount columnar", description=__doc__)
    _options(parser)
    print(json.dumps(run(parser.parse_args(argv)), indent=2, allow_nan=False))
    return 0
