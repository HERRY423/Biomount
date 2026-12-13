"""Export and query private Parquet projections of installed, verified releases."""

import argparse
from contextlib import closing, contextmanager
from itertools import islice, zip_longest
import json
from pathlib import Path
import sqlite3
import tempfile

from . import clinvar_variants, local, policy, variants
from .assemblies import DATASET_BUILDS
from .config import CONFIG
from .execution import digest
from .projects import json_bytes
from .recheck import _safe_output
from .reference import chromosome
from .snapshots import safe_path

FORMAT = "biomount.columnar.v1"
CLINVAR = "clinvar-variants"
DELTA = ("source", "key", "change", "before", "after")
BATCH = 4096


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


def _write(path, rows, schema):
    pa, pq = _arrow()
    iterator = iter(rows)
    n = 0
    with path.open("xb") as stream:
        try:
            with pq.ParquetWriter(stream, schema, compression="zstd") as writer:
                while batch := list(islice(iterator, BATCH)):
                    writer.write_table(pa.Table.from_pylist(batch, schema=schema))
                    n += len(batch)
        except BaseException:
            stream.close()
            path.unlink(missing_ok=True)
            raise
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
            table = _write(stage / "records.parquet", rows, schema)
            if not table["rows"] and args.dataset == CLINVAR:
                raise ValueError("no ClinVar rows for this assembly")
        manifest = {"format": FORMAT, "dataset": args.dataset, "assembly": args.assembly,
                    "source": source, "table": table}
        manifest["projection_id"] = digest(manifest)
        (stage / "manifest.json").write_bytes(json_bytes(manifest))
        stage.rename(dest)
    return manifest


def _query(path, args, manifest):
    try:
        import duckdb
        import pyarrow.dataset as ds
        from pyarrow.fs import LocalFileSystem
    except ImportError as exc:
        raise ValueError("query needs the optional biomount[columnar] extra") from exc
    contig = chromosome(manifest["assembly"], args.chrom)
    if not 1 <= args.start <= args.end <= contig.length or not 1 <= args.limit <= 1000:
        raise ValueError("use a valid 1-based closed interval and a limit of 1 to 1000")
    predicate = ((ds.field("chrom") == contig.chrom) & (ds.field("position") >= args.start)
                 & (ds.field("position") <= args.end))
    data = ds.dataset([str(path)], filesystem=LocalFileSystem(), format="parquet")
    scanner = data.scanner(filter=predicate, batch_size=BATCH, batch_readahead=1, use_threads=False)
    # Give DuckDB only Arrow batches, never a filename, URL, extension or SQL from the caller.
    opts = {"enable_external_access": "false", "threads": "1", "memory_limit": "128MB"}
    with closing(duckdb.connect(":memory:", config=opts)) as conn:
        conn.register("slice_rows", scanner.to_reader())
        key = "variation_id" if manifest["dataset"] == CLINVAR else "allele"
        rows = conn.execute(f"SELECT * FROM slice_rows ORDER BY position,{key} LIMIT ?", [args.limit+1]).fetchall()
    return {"projection_id": manifest["projection_id"], "dataset": manifest["dataset"],
            "assembly": manifest["assembly"], "release": manifest["source"]["release"],
            "chrom": contig.chrom, "start": args.start, "end": args.end, "truncated": len(rows) > args.limit,
            "records": [dict(zip(data.schema.names, row)) for row in rows[:args.limit]]}


def _read(args):
    _, pq = _arrow()
    root = args.directory.resolve()
    if {p.name for p in root.iterdir()} != {"manifest.json", "records.parquet"}:
        raise ValueError("unexpected columnar file inventory")
    raw = safe_path(root, "manifest.json").read_bytes()
    m = json.loads(raw)
    if (not isinstance(m, dict) or m.get("format") != FORMAT or raw != json_bytes(m)
            or not isinstance(m.get("source"), dict) or not isinstance(m.get("table"), dict)
            or m.get("projection_id") != digest({k: v for k, v in m.items() if k != "projection_id"})
            or (args.expect is not None and m["projection_id"] != args.expect)):
        raise ValueError("columnar manifest or expected digest mismatch")
    path = safe_path(root, "records.parquet")
    stamp = local._stamp(path)
    if local._hash(path) != "sha256:" + str(m["table"].get("sha256")):
        raise ValueError("Parquet digest mismatch")
    with _source(m["dataset"], m["source"]["release"], m["assembly"]) as (source, rows):
        if source != m["source"]:
            raise ValueError("projection differs from the installed source")
        with pq.ParquetFile(path) as table:
            if table.schema_arrow != _schema(m["dataset"]) or table.metadata.num_rows != m["table"].get("rows"):
                raise ValueError("Parquet schema or row count mismatch")
            if args.columnar_action == "verify":
                actual = (row for batch in table.iter_batches(batch_size=BATCH, use_threads=False)
                          for row in batch.to_pylist())
                if any(a != b for a, b in zip_longest(rows, actual)):
                    raise ValueError("Parquet rows differ from the installed source")
        result = m if args.columnar_action == "verify" else _query(path, args, m)
    if local._stamp(path) != stamp:
        raise ValueError("Parquet file changed during operation")
    return result


def add_parser(sub):
    parser = sub.add_parser("columnar", allow_abbrev=False, help=__doc__, description=__doc__)
    _options(parser)
    return parser


def _options(parser):
    actions = parser.add_subparsers(dest="columnar_action", required=True)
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
            p.add_argument("--chrom", required=True)
            p.add_argument("--start", type=int, required=True, help="first 1-based position, inclusive")
            p.add_argument("--end", type=int, required=True, help="last 1-based position, inclusive")
            p.add_argument("--limit", type=int, default=100)


def run(args):
    with policy.mount("offline"):
        try:
            return _export(args) if args.columnar_action == "export" else _read(args)
        except sqlite3.Error as exc:
            raise ValueError("unreadable local columnar source") from exc


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount columnar", description=__doc__)
    _options(parser)
    print(json.dumps(run(parser.parse_args(argv)), indent=2, allow_nan=False))
    return 0
