"""Gene-level counts from an explicitly selected ClinVar variant_summary release."""

import gzip
import hashlib
import json
import re
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

from .fetch import UpstreamError, current

FORMAT = "biomount.clinvar-counts.v1"
SOURCE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
LABELS = {"Pathogenic": "pathogenic", "Likely pathogenic": "likely_pathogenic",
          "Uncertain significance": "vus"}


def _open_index(path):
    return sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)


def _metadata(db):
    meta = dict(db.execute("SELECT key, value FROM metadata"))
    if meta.get("format") != FORMAT or not re.fullmatch("[0-9a-f]{64}", meta.get("tsv_sha256", "")):
        raise ValueError("invalid Biomount ClinVar index metadata")
    return meta


def build_index(source, output):
    source, output = Path(source).resolve(), Path(output).resolve()
    if source == output:
        raise ValueError("the input and output paths must differ")
    if output.exists():
        try:
            with closing(_open_index(output)) as db:
                _metadata(db)
        except sqlite3.Error as exc:
            raise ValueError("output already exists and is not a Biomount ClinVar index") from exc
    output.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    rows = 0
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        target = Path(tmp) / "index.sqlite"
        opener = gzip.open if source.suffix.lower() == ".gz" else open
        with opener(source, "rb") as stream, closing(sqlite3.connect(target)) as db:
            def lines():
                for line in stream:
                    digest.update(line)
                    yield line.decode("utf-8")

            # The format is plain TSV. Ignore large phenotype fields without
            # applying the CSV parser's per-field size limit to a whole release.
            table = lines()
            header = next(table, "").rstrip("\r\n").split("\t")
            required = {"GeneSymbol", "ClinicalSignificance", "VariationID"}
            if not required <= set(header):
                raise ValueError("expected ClinVar GeneSymbol, ClinicalSignificance and VariationID columns")
            gene_col, class_col, id_col = (header.index(k) for k in ("GeneSymbol", "ClinicalSignificance", "VariationID"))
            last_col = max(gene_col, class_col, id_col)
            db.execute("CREATE TABLE variants (gene TEXT, id INTEGER, category TEXT NOT NULL, "
                       "PRIMARY KEY(gene, id)) WITHOUT ROWID")

            def entries():
                nonlocal rows
                for line in table:
                    rows += 1
                    cols = line.rstrip("\r\n").split("\t", last_col + 1)
                    if len(cols) <= last_col or not cols[id_col].isdecimal() or int(cols[id_col]) <= 0:
                        raise ValueError(f"invalid ClinVar record on line {rows + 1}")
                    identifier = int(cols[id_col])
                    category = LABELS.get(cols[class_col].strip(), "")
                    for token in re.split(r"[;,|]", cols[gene_col]):
                        gene = token.strip().upper()
                        if gene and gene != "-":
                            yield gene, identifier, category

            # Count a VariationID once per gene across assemblies. Conflicting or
            # composite classifications cannot contribute to a single exact class.
            db.executemany("INSERT INTO variants VALUES (?, ?, ?) ON CONFLICT(gene,id) DO UPDATE "
                           "SET category = '' WHERE variants.category != excluded.category", entries())
            if rows == 0:
                raise ValueError("empty ClinVar release")
            db.execute("DELETE FROM variants WHERE category = ''")
            meta = {"format": FORMAT, "tsv_sha256": digest.hexdigest(), "source_rows": str(rows)}
            db.execute("CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
            db.executemany("INSERT INTO metadata VALUES (?, ?)", meta.items())
            db.commit()
        target.replace(output)
    return meta


def source_digest(path):
    with closing(_open_index(path)) as db:
        return _metadata(db)["tsv_sha256"]


def gene_counts(path, gene):
    try:
        with closing(_open_index(path)) as db:
            meta = _metadata(db)
            ids = {label: [] for label in LABELS.values()}
            for identifier, label in db.execute("SELECT id, category FROM variants WHERE gene=? ORDER BY id", (gene,)):
                ids[label].append(identifier)
    except (OSError, ValueError, sqlite3.Error, KeyError) as exc:
        raise UpstreamError("ClinVar local index is unavailable or invalid") from exc
    extract = {"format": FORMAT, "tsv_sha256": meta["tsv_sha256"], "gene": gene, "variation_ids": ids}
    body = json.dumps(extract, sort_keys=True, separators=(",", ":")).encode()
    sha = hashlib.sha256(body).hexdigest()
    ctx = current()
    ctx.data_versions["clinvar_variant_summary_tsv_sha256"] = meta["tsv_sha256"]
    if ctx.capture is not None:
        ctx.capture(sha, body)
    ctx.sources.append({"name": "NCBI ClinVar", "url": SOURCE, "method": "LOCAL",
                        "artifact": "gene-specific index extract", "response_sha256": sha,
                        "source_tsv_sha256": meta["tsv_sha256"]})
    return {label: len(values) for label, values in ids.items()}
