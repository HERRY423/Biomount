"""Versioned ClinVar germline classifications and evidence of release-wide ID membership."""

import csv
import gzip
import hashlib
import json
import re
import sqlite3
import struct
import zlib
from contextlib import closing
from functools import lru_cache
from importlib import resources

from .fetch import current

FORMAT = "biomount.clinvar-variants.v1"
STAR_TABLE = "clinvar-review-stars.v1.tsv"
COLUMNS = ("VariationID", "AlleleID", "Assembly", "Chromosome", "PositionVCF", "ReferenceAlleleVCF",
           "AlternateAlleleVCF", "ClinicalSignificance", "ReviewStatus", "NumberSubmitters", "LastEvaluated", "GeneSymbol")
CLASSES = {"benign": "B", "likely benign": "LB", "uncertain significance": "VUS",
           "likely pathogenic": "LP", "pathogenic": "P", "benign/likely benign": "B/LB",
           "pathogenic/likely pathogenic": "P/LP"}
FIELDS = ("variation_id", "allele_id", "assembly", "chrom", "pos_vcf", "ref_vcf", "alt_vcf",
          "clnsig_raw", "review_status", "submitters", "last_evaluated", "clnsig_class", "stars", "vrs_id")


def classification(raw):
    text = (raw or "").casefold()
    if text.startswith(("conflicting classifications of pathogenicity", "conflicting interpretations of pathogenicity")):
        return "conflicting"
    return CLASSES.get(text)


def _integer(text):
    return int(text) if text is not None and text.isdecimal() else None


def _merge_rows(rows):
    # Keep original provider rows in alternatives. These fields describe only
    # values common to the repeated record, except the aggregate classification.
    merged = [col[0] if all(x == col[0] for x in col) else None for col in zip(*rows)]
    classes = {r[11] for r in rows}
    if len(classes) > 1:
        if classes <= {"P", "LP", "P/LP"}:
            merged[11] = "P/LP"
        elif classes <= {"B", "LB", "B/LB"}:
            merged[11] = "B/LB"
        elif None not in classes or "conflicting" in classes:
            merged[11] = "conflicting"
    return merged


def build(source, output, *, complete_release=False):
    with (resources.files("biomount") / "data" / STAR_TABLE).open(encoding="utf-8") as stream:
        stars = {row["review_status"]: int(row["stars"]) for row in csv.DictReader(stream, delimiter="\t")}
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8-sig") as stream, closing(sqlite3.connect(output)) as db:
        header = next(stream, "").rstrip("\r\n").lstrip("#").split("\t")
        missing = sorted(set(COLUMNS) - set(header))
        if missing or len(set(header)) != len(header):
            raise ValueError("invalid ClinVar variant_summary header; missing or duplicate columns: " + ", ".join(missing))
        cols = [header.index(name) for name in COLUMNS]
        vrs_col = header.index("VRS_ID") if "VRS_ID" in header else None
        vcv_col = header.index("VCV") if "VCV" in header else None
        if vcv_col is not None:
            db.execute("CREATE TABLE accessions (variation_id INTEGER PRIMARY KEY, accession TEXT NOT NULL)")
        db.executescript("""
            CREATE TABLE variants (variation_id INTEGER, allele_id INTEGER, assembly TEXT, chrom TEXT,
                pos_vcf INTEGER, ref_vcf TEXT, alt_vcf TEXT, clnsig_raw TEXT, review_status TEXT,
                submitters INTEGER, last_evaluated TEXT, clnsig_class TEXT, stars INTEGER, vrs_id TEXT,
                PRIMARY KEY (variation_id,assembly)) WITHOUT ROWID;
            CREATE TABLE genes (gene TEXT, assembly TEXT, variation_id INTEGER,
                PRIMARY KEY (gene,assembly,variation_id)) WITHOUT ROWID;
            CREATE TABLE membership (sha256 TEXT, packed BLOB);
            CREATE TABLE metadata (format TEXT, review_table TEXT, complete_release INTEGER);
            CREATE TABLE alternatives (variation_id INTEGER, assembly TEXT, chrom TEXT, pos_vcf INTEGER,
                ref_vcf TEXT, alt_vcf TEXT, vrs_id TEXT, raw TEXT, PRIMARY KEY(variation_id,assembly,raw)) WITHOUT ROWID;
        """)
        rows = 0
        for rows, line in enumerate(stream, 1):
            cells = line.rstrip("\r\n").split("\t")
            if len(cells) != len(header):
                raise ValueError(f"ClinVar line {rows + 1} has the wrong number of fields")
            values = [None if cells[i].strip() in ("", "-", "na") else cells[i].strip() for i in cols]
            vid, allele, assembly, chrom, pos, ref, alt, raw, review, n, date, symbols = values
            if not _integer(vid) or int(vid) > 2**63-1:
                raise ValueError(f"invalid VariationID on ClinVar line {rows + 1}")
            if vcv_col is not None:
                acc = cells[vcv_col].strip()
                if not re.fullmatch(rf"VCV{int(vid):09d}\.[1-9][0-9]{{0,8}}", acc):
                    raise ValueError(f"VCV does not match VariationID on ClinVar line {rows + 1}")
                try:
                    db.execute("INSERT INTO accessions VALUES (?,?)", (int(vid), acc))
                except sqlite3.IntegrityError:
                    if db.execute("SELECT accession FROM accessions WHERE variation_id=?", (int(vid),)).fetchone() != (acc,):
                        raise ValueError("conflicting ClinVar revisions for the same VariationID") from None
            assembly = assembly or "unspecified"
            vrs = cells[vrs_col].strip() if vrs_col is not None else ""
            if vrs and vrs != "-" and not re.fullmatch(r"ga4gh:VA\.[A-Za-z0-9_-]{32}", vrs):
                raise ValueError(f"invalid VRS_ID on ClinVar line {rows + 1}")
            pos = _integer(pos)
            # Unknown VCF locations are not usable allele identifiers.
            if not pos or pos >= 2**31-1:
                pos = None
            if date and date.casefold() in ("not provided", "not evaluated"):
                date = None
            row = (int(vid), _integer(allele), assembly, chrom, pos, ref, alt, raw, review, _integer(n), date,
                   classification(raw), stars.get((review or "").casefold()), vrs if vrs and vrs != "-" else None)
            try:
                db.execute("INSERT INTO variants VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
            except sqlite3.IntegrityError:
                key = (int(vid), assembly)
                old = db.execute("SELECT * FROM variants WHERE variation_id=? AND assembly=?", key).fetchone()
                if old != row:
                    originals = [tuple(json.loads(r[0])) for r in db.execute(
                        "SELECT raw FROM alternatives WHERE variation_id=? AND assembly=? ORDER BY raw", key)] or [old]
                    if row not in originals:
                        originals.append(row)
                        db.executemany("INSERT OR IGNORE INTO alternatives VALUES (?,?,?,?,?,?,?,?)",
                                       ((*key, *r[3:7], r[-1], json.dumps(r, separators=(",", ":"))) for r in originals))
                        db.execute("REPLACE INTO variants VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", _merge_rows(originals))
            db.executemany("INSERT OR IGNORE INTO genes VALUES (?,?,?)",
                           ((gene.strip().upper(), assembly, int(vid)) for gene in re.split(r"[;,|]", symbols or "") if gene.strip()))
        if not rows:
            raise ValueError("empty ClinVar variant_summary")
        db.executescript("CREATE INDEX by_location ON variants(assembly,chrom,pos_vcf,ref_vcf,alt_vcf);"
                         "CREATE INDEX by_vrs ON variants(assembly,vrs_id) WHERE vrs_id IS NOT NULL;")
        db.execute("CREATE INDEX alternatives_location ON alternatives(assembly,chrom,pos_vcf)")
        db.execute("CREATE INDEX alternatives_vrs ON alternatives(assembly,vrs_id) WHERE vrs_id IS NOT NULL")
        db.execute("CREATE INDEX genes_by_id ON genes(variation_id,assembly,gene)")
        if complete_release:
            compressor = zlib.compressobj()
            packed = bytearray()
            ids = db.execute("SELECT DISTINCT variation_id FROM variants ORDER BY variation_id")
            while chunk := ids.fetchmany(8192):
                packed.extend(compressor.compress(b"".join(struct.pack(">Q", vid) for vid, in chunk)))
            packed.extend(compressor.flush())
            db.execute("INSERT INTO membership VALUES (?,?)", (hashlib.sha256(packed).hexdigest(), packed))
        db.execute("INSERT INTO metadata VALUES (?,?,?)", (FORMAT, STAR_TABLE, int(complete_release)))
        db.commit()


@lru_cache(maxsize=2)
def _membership(index, digest):
    with closing(sqlite3.connect(index.as_uri() + "?mode=ro", uri=True)) as db:
        return db.execute("SELECT sha256,packed FROM membership").fetchone()


def _local_vrs(row, assembly, sequence=None):
    from . import variants
    from .assemblies import ToolInputError
    from .reference import Sequence, chromosome, WINDOWS
    chrom, pos, ref, alt = (row[k] for k in ("chrom", "pos_vcf", "ref_vcf", "alt_vcf"))
    if not chrom or not pos or not all(re.fullmatch("[ACGT]+", x or "") for x in (ref, alt)):
        return None
    if max(len(ref), len(alt)) > variants.MAX_EDIT:
        return None
    try:
        contig = chromosome(assembly, chrom)
        if pos - 1 + len(ref) > contig.length:
            return None
        edit = variants.Edit(contig, pos-1, ref, alt)
        window = any(w["assembly"] == assembly and w["chrom"] == chrom and int(w["start"]) <= pos-1
                     and pos-1+len(ref) <= int(w["start"])+len(w["sequence"]) for w in WINDOWS)
        reference = sequence(contig) if sequence else Sequence(contig, online=False, capture=window)
        identity = variants.identify(edit, reference)
        if identity.get("vrs_id"):
            row["reference_accession"], row["refget"] = contig.accession, contig.refget
        return identity.get("vrs_id")
    except ToolInputError:
        return None


def _placement_query(assembly, vcf, vrs, spdi):
    # A top-level OR across coordinates and VRS makes SQLite scan the entire
    # assembly. Each UNION arm can seek its own index, including alternatives.
    clauses, values = [], []
    for table in ("variants", "alternatives"):
        base = f"SELECT variation_id FROM {table} WHERE assembly=? AND "
        if vcf:
            chrom, pos, ref, alt = vcf
            if spdi and len(ref) != len(alt):
                # Any equivalent placement in a repeat must still pass the VRS check.
                _, start, deleted, _ = spdi.split(":")
                low, high = max(1, int(start)), int(start) + len(deleted) + 1
                clauses.append(base + "chrom=? AND pos_vcf BETWEEN ? AND ?")
                values.extend((assembly, chrom, min(low, pos), max(high, pos)))
            else:
                clauses.append(base + "chrom=? AND pos_vcf=? AND ref_vcf=? AND alt_vcf=?")
                values.extend((assembly, *vcf))
        if vrs:
            clauses.append(base + "vrs_id=?")
            values.extend((assembly, vrs))
    return " UNION ".join(clauses) or "SELECT NULL", values


def _rows(db, assembly, *, gene=None, vcf=None, vrs=None, spdi=None, sequence=None):
    """Share identity and ambiguity checks between full records and VCF scans."""
    columns = "v.*" if sequence else ("v.*, (SELECT group_concat(gene, ',') FROM genes AS symbols "
               "WHERE symbols.variation_id=v.variation_id AND symbols.assembly=v.assembly)")
    has_vcv = not sequence and db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='accessions'").fetchone()
    if has_vcv:
        columns += ", (SELECT accession FROM accessions WHERE variation_id=v.variation_id)"
    if gene is not None:
        result = db.execute(f"SELECT {columns} FROM genes g JOIN variants v USING(variation_id,assembly) "
                            "WHERE g.gene=? AND g.assembly=? ORDER BY v.variation_id", (gene, assembly))
    else:
        selection, params = _placement_query(assembly, vcf, vrs, spdi)
        result = db.execute(f"SELECT {columns} FROM variants v WHERE assembly=? AND variation_id IN "
                            f"({selection}) ORDER BY variation_id", (assembly, *params))
    rows = []
    for entry in result:
        item = dict(zip(FIELDS, entry))
        if not sequence:
            symbols = entry[len(FIELDS)]
            item["genes"] = sorted(symbols.split(",")) if symbols else []
        if has_vcv:
            item["vcv"] = entry[-1]
        alternatives = [dict(zip(FIELDS, json.loads(r[0]))) for r in db.execute(
            "SELECT raw FROM alternatives WHERE variation_id=? AND assembly=? ORDER BY raw", (item["variation_id"], assembly))]
        if alternatives:
            item["source_rows"] = alternatives
        placements = alternatives or [item]
        for placement in placements:
            if not placement["vrs_id"]:
                coords = tuple(placement[k] for k in ("chrom", "pos_vcf", "ref_vcf", "alt_vcf"))
                placement["vrs_id"] = vrs if vrs and coords == vcf else _local_vrs(placement, assembly, sequence)
        identities = {placement["vrs_id"] for placement in placements}
        if gene is None and vrs not in identities:
            continue
        item["vrs_id"] = vrs if gene is None else next(iter(identities)) if len(identities) == 1 else None
        rows.append(item)
    return rows


def extract(dataset, assembly, *, gene=None, vcf=None, vrs=None, spdi=None):
    """The ID bitmap is shared by all records and is only proof of absence for a declared full release."""
    with closing(dataset.connect()) as db:
        rows = _rows(db, assembly, gene=gene, vcf=vcf, vrs=vrs, spdi=spdi)
        complete = _complete(db, dataset, assembly)
    data = {"format": FORMAT, "rows": rows, "assembly": assembly, "complete_release": complete,
            "scope": "gene" if gene is not None else "allele", "release": dataset.meta["release"]}
    data["references"] = {r["reference_accession"]: r["refget"] for row in rows for r in row.get("source_rows", [row])
                          if r.get("refget")}
    ctx = current()
    if complete and ctx.capture:
        sha, packed = _membership(dataset.index.resolve(), dataset.meta["index"]["sha256"])
        ctx.capture(sha, packed)
        ctx.sources.append({"name": "NCBI ClinVar", "method": "LOCAL", "url": dataset.meta["source_url"],
                            "artifact": "release-wide VariationID membership", "response_sha256": sha})
        data["membership_sha256"] = sha
    dataset.record(data)
    return data


def _complete(db, dataset, assembly):
    declared, = db.execute("SELECT complete_release FROM metadata").fetchone()
    if bool(declared) != dataset.meta.get("complete_release"):
        raise ValueError("ClinVar coverage declaration disagrees with the verified index")
    return bool(declared and db.execute("SELECT 1 FROM variants WHERE assembly=? LIMIT 1", (assembly,)).fetchone())


def gene_counts(dataset, gene, assembly):
    return gene_counts_with_coverage(dataset, gene, assembly)[0]


def gene_counts_with_coverage(dataset, gene, assembly):
    with closing(dataset.connect()) as db:
        complete = _complete(db, dataset, assembly)
        counts = dict(db.execute("SELECT clnsig_class,count(*) FROM variants JOIN genes USING(variation_id,assembly) "
                                 "WHERE gene=? AND assembly=? GROUP BY clnsig_class", (gene, assembly)))
    result = {label: counts.get(tag, 0) for label, tag in (("pathogenic", "P"), ("likely_pathogenic", "LP"), ("vus", "VUS"))}
    dataset.record({"gene": gene, "assembly": assembly, "counts": result, "complete_release": complete})
    return result, complete
