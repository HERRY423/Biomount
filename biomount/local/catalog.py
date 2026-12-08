"""Materialized human protein-coding gene resources, served without upstream calls."""

import csv
import gzip
import json
import re
import sqlite3
import tempfile
from contextlib import closing, contextmanager
from contextvars import ContextVar
from functools import lru_cache
from pathlib import Path

from .. import __version__
from ..config import CONFIG
from ..dossier import ResourceNotFound, dossier_markdown
from ..storage import atomic_json, locked
from . import GENE_SPANS, PROVIDERS, _hash, _stamp, _verified_index, active_versions, load, verify

SOURCES = ("hgnc", GENE_SPANS, "mane", "gnomad-constraint", "clinvar", "uniprot-human")
_UNSET = object()
_mounted = ContextVar("biomount_gene_catalog", default=_UNSET)


def _table(dataset):
    filename = next(iter(dataset.meta["files"]))
    opener = gzip.open if filename.endswith(".gz") else open
    with opener(dataset.directory / filename, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def mane_spans(dataset):
    """NCBI MANE summary positions are 1-based inclusive transcript spans on GRCh38."""
    from ..reference import chromosome
    for row in _table(dataset):
        if not all(row.get(k) for k in ("GRCh38_chr", "chr_start", "chr_end")):
            continue
        contig = chromosome("GRCh38", row["GRCh38_chr"])
        start, end = int(row["chr_start"]), int(row["chr_end"])
        if not 1 <= start <= end <= contig.length:
            raise ValueError("invalid MANE transcript span")
        yield row["symbol"].upper(), row["Ensembl_nuc"], {
            "assembly": "GRCh38", "chrom": contig.chrom, "start": start, "end": end,
            "strand": row.get("chr_strand"), "scope": "MANE transcript", "coordinates": "1-based inclusive"}


def _indexed(ds):
    with closing(ds.connect()) as db:
        for (data,) in db.execute("SELECT data FROM records ORDER BY id"):
            yield json.loads(data)


def _parts(datasets):
    mane, constraints, counts, proteins = {}, {}, {}, {}
    if "mane" in datasets:
        ds = datasets["mane"]
        spans = {tx: span for _, tx, span in mane_spans(ds)}
        with closing(ds.connect()) as db:
            for key, raw in db.execute("SELECT term,data FROM identifiers JOIN records USING(id) "
                                       "WHERE term LIKE 'HGNC:%' ORDER BY term,id"):
                tx = json.loads(raw)
                if tx["ensembl_transcript"] in spans:
                    tx["location"] = spans[tx["ensembl_transcript"]]
                mane.setdefault(key, []).append(tx)
    if "gnomad-constraint" in datasets:
        for row in _indexed(datasets["gnomad-constraint"]):
            constraints.setdefault(row["ensembl_gene_id"], []).append(row)
    if "clinvar" in datasets:
        with closing(datasets["clinvar"].connect()) as db:
            for gene, category, n in db.execute("SELECT gene,category,count(*) FROM variants GROUP BY gene,category"):
                counts.setdefault(gene, {})[category] = n
    if "uniprot-human" in datasets:
        for row in _table(datasets["uniprot-human"]):
            if row["Organism (ID)"] == "9606" and row["Reviewed"].lower() == "reviewed":
                proteins[row["Entry"]] = {"accession": row["Entry"], "protein_name": row["Protein names"],
                                          "length": int(row["Length"]), "function": row.get("Function [CC]") or None}
    locations = {}
    if GENE_SPANS in datasets:
        for row in _indexed(datasets[GENE_SPANS]):
            locations.setdefault(row["ensembl_gene_id"], []).append(row)
    return mane, constraints, counts, proteins, locations


def _status(dataset, value, datasets):
    if value:
        return {"status": "ok"}
    if dataset not in datasets:
        return {"status": "not_local", "message": f"{dataset} was not installed when the catalog was built."}
    return {"status": "not_found", "message": f"No unique match in the selected {dataset} release."}


def build():
    active = active_versions()
    datasets = {k: load(k, active[k]) for k in SOURCES if k in active}
    if "hgnc" not in datasets:
        raise ValueError("install the HGNC complete-set TSV before building the gene catalog")
    for ds in datasets.values():
        verify(ds, rebuild=False)
    coding = {}
    for row in _table(datasets["hgnc"]):
        if row.get("status", "Approved") == "Approved" and (row.get("locus_group") == "protein-coding gene"
                                                            or row.get("locus_type") == "gene with protein product"):
            coding[row["symbol"].upper()] = row.get("mane_select") or ""
    if not coding:
        raise ValueError("HGNC input contains no approved protein-coding genes")
    mane, constraints, counts, proteins, locations = _parts(datasets)
    provenance = {"artifact": "local_gene_catalog", "server": "biomount " + __version__, "backend": "local", "reference_assembly": "GRCh38",
                  "data_versions": {"reference_assembly": "GRCh38", "datasets": {k: ds.version for k, ds in datasets.items()}},
                  "sources": [{"name": PROVIDERS[k], "method": "LOCAL", "url": ds.meta["source_url"],
                               "dataset": k, **ds.version} for k, ds in datasets.items()]}
    root = CONFIG.data_dir / "gene-catalog"
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        path = Path(tmp) / "index.sqlite"
        with closing(sqlite3.connect(path)) as db:
            db.execute("CREATE TABLE genes(symbol TEXT PRIMARY KEY, record BLOB, summary BLOB) WITHOUT ROWID")
            for g in _indexed(datasets["hgnc"]):
                sym = g["symbol"].upper()
                if sym not in coding:
                    continue
                if not re.fullmatch(r"[A-Z0-9][A-Z0-9_@.-]*", sym) or sym.endswith("."):
                    raise ValueError("unsafe gene symbol in HGNC release")
                transcripts = mane.get(g["hgnc_id"], [])
                if "mane" not in datasets and coding[sym]:
                    ids = coding[sym].split("|")
                    ens = [v for v in ids if re.fullmatch(r"ENST[0-9]+\.[0-9]+", v)]
                    refseq = [v for v in ids if re.fullmatch(r"NM_[0-9]+\.[0-9]+", v)]
                    if len(ens) == len(refseq) == 1:
                        transcripts = [{"type": "MANE_Select", "ensembl_transcript": ens[0], "refseq_transcript": refseq[0],
                                        "source": "HGNC mane_select"}]
                canonical = next((t for t in transcripts if t["type"] == "MANE_Select"), {})
                spans = locations.get(g.get("ensembl_gene_id"), [])
                g = {**g, "location": spans[0] if len(spans) == 1 else None, "locations": spans, "mane": transcripts, "canonical_transcript": canonical.get("ensembl_transcript"),
                     "components": {"mane": _status("mane", transcripts, datasets),
                                    "location": _status(GENE_SPANS, spans, datasets)}}
                matches = constraints.get(g.get("ensembl_gene_id"), [])
                constraint = matches[0] if len(matches) == 1 else None
                matches = [proteins[a] for a in g["uniprot_swissprot"] if a in proteins]
                protein = matches[0] if len(matches) == 1 else None
                cv = None
                if "clinvar" in datasets:
                    cv = {key: counts.get(sym, {}).get(key, 0) for key in ("pathogenic", "likely_pathogenic", "vus")}
                d = {"gene": g, "protein": protein, "gnomad_constraint": constraint, "clinvar_counts": cv,
                     "clinvar_count_method": "variant_summary_exact_class" if cv else None,
                     "components": {"gene": {"status": "ok"}, "protein": _status("uniprot-human", protein, datasets),
                                    "gnomad_constraint": _status("gnomad-constraint", constraint, datasets),
                                    "clinvar_counts": _status("clinvar", cv, datasets)}}
                record = (json.dumps({**d, "provenance": provenance}, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode()
                db.execute("INSERT INTO genes VALUES (?,?,?)", (sym, record, dossier_markdown(d, provenance).encode()))
            db.commit()
        digest = _hash(path).split(":")[1]
        meta = {"sha256": digest, "genes": len(coding), "assembly": "GRCh38", "sources": provenance["sources"]}
        with locked(CONFIG.data_dir / ".catalog.lock"):
            target = root / (digest + ".sqlite")
            if not target.exists():
                path.chmod(0o444)
                path.rename(target)
            _verified_index(target, "sha256:" + digest, _stamp(target))
            atomic_json(root / "active.json", meta)
    return meta


@lru_cache(maxsize=4)
def _open(pointer, stamp):
    meta = json.loads(pointer.read_bytes())
    digest = meta["sha256"]
    if not re.fullmatch("[0-9a-f]{64}", digest):
        raise ValueError("invalid gene catalog identifier")
    path = pointer.parent / (digest + ".sqlite")
    _verified_index(path, "sha256:" + digest, _stamp(path))
    return path.resolve()


def current_catalog():
    pinned = _mounted.get()
    if pinned is not _UNSET:
        return pinned
    pointer = CONFIG.data_dir / "gene-catalog" / "active.json"
    try:
        stamp = _stamp(pointer)
    except FileNotFoundError:
        return None
    return _open(pointer, stamp)


@contextmanager
def pin():
    token = _mounted.set(current_catalog())
    try:
        yield
    finally:
        _mounted.reset(token)


def _connect(path):
    _verified_index(path, "sha256:" + path.stem, _stamp(path))
    return sqlite3.connect(path.as_uri() + "?immutable=1&mode=ro", uri=True)


def entries(path, after="", limit=-1):
    with closing(_connect(path)) as db:
        return db.execute("SELECT symbol,length(record),length(summary) FROM genes WHERE symbol>? ORDER BY symbol LIMIT ?",
                          (after, limit)).fetchall()


def resources(rows):
    for sym, record, summary in rows:
        for file, mime, size in (("record.json", "application/json", record), ("summary.md", "text/markdown", summary)):
            yield {"uri": f"bio://gene/{sym}/{file}", "name": f"{sym} {file}", "mimeType": mime, "size": size}


def read(path, symbol, file):
    column, mime = ("record", "application/json") if file == "record.json" else ("summary", "text/markdown")
    with closing(_connect(path)) as db:
        row = db.execute(f"SELECT {column} FROM genes WHERE symbol=?", (symbol.upper(),)).fetchone()
    if row is None:
        raise ResourceNotFound(symbol)
    return mime, row[0].decode()


def dossier(path, symbol):
    """Supply the same local projections and source digests to project snapshots."""
    from ..fetch import current
    from ..local_knowledge import observe
    row = json.loads(read(path, symbol, "record.json")[1])
    sources = row.pop("provenance")["sources"]
    for source in sources:
        name = source["dataset"]
        part = {"hgnc": row["gene"], GENE_SPANS: row["gene"].get("locations", []), "mane": row["gene"]["mane"],
                "clinvar": row["clinvar_counts"], "gnomad-constraint": row["gnomad_constraint"],
                "uniprot-human": row["protein"]}[name]
        current().data_versions.setdefault("datasets", {})[name] = {k: source[k] for k in ("release", "files", "index_sha256")}
        observe(source["name"], source["url"], "materialized local gene component", part,
                dataset=name, release=source["release"], files=source["files"])
    current().data_versions.update(reference_assembly="GRCh38", gene_catalog_sha256=path.stem)
    return row


def releases(path):
    with closing(_connect(path)) as db:
        raw, = db.execute("SELECT record FROM genes ORDER BY symbol LIMIT 1").fetchone()
    return {"scope": "local_gene_catalog", "sha256": path.stem, "sources": json.loads(raw)["provenance"]["sources"]}
