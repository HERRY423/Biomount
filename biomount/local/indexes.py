"""Build queryable projections from the providers' human bulk releases."""

import csv
import gzip
import json
import math
import re
import sqlite3
from contextlib import closing

from ..clinvar_index import build_index
from ..sources import UNIPROT_ACC


def _list(value, pattern=r"\|"):
    return [s.strip() for s in re.split(pattern, value or "") if s.strip() not in ("", "-", "na")]


def hgnc_row(row):
    ensembl = _list(row["ensembl_gene_id"])
    return {"symbol": row["symbol"], "name": row["name"], "hgnc_id": row["hgnc_id"],
            "entrez_id": int(row["entrez_id"]) if row["entrez_id"].isdigit() else None,
            "ensembl_gene_ids": ensembl, "ensembl_gene_id": ensembl[0] if len(ensembl) == 1 else None,
            "aliases": sorted(set(_list(row.get("alias_symbol")) + _list(row.get("prev_symbol")))),
            "cytoband": row.get("location") or None, "uniprot_swissprot": _list(row.get("uniprot_ids")),
            "omim_id": row.get("omim_id") or None, "type": row.get("locus_type") or None,
            "scope": "local_gene_identity"}


def _hgnc(row):
    if row.get("status", "Approved") == "Approved":
        d = hgnc_row(row)
        yield d["symbol"].upper(), [d["symbol"], d["hgnc_id"], row["entrez_id"], *d["ensembl_gene_ids"], *d["aliases"]], d


def _mane(row):
    transcript = row["Ensembl_nuc"]
    status = row["MANE_status"].replace(" ", "_")
    if status not in ("MANE_Select", "MANE_Plus_Clinical"):
        raise ValueError("unrecognized MANE status")
    item = {"type": status, "ensembl_transcript": transcript, "refseq_transcript": row["RefSeq_nuc"]}
    yield transcript, [row["HGNC_ID"], row["symbol"]], item


def _number(row, key):
    s = row[key]
    if s in ("", ".", "NA", "NaN"):
        return None
    n = float(s)
    if not math.isfinite(n):
        raise ValueError(f"invalid constraint metric {key}")
    return n


def _constraint(row):
    canonical = row["canonical"].lower() in ("true", "1", "yes")
    if canonical:
        lower, upper = _number(row, "lof.oe_ci.lower"), _number(row, "lof.oe_ci.upper")
        d = {"gene": row["gene"], "ensembl_gene_id": row["gene_id"], "transcript": row["transcript"],
             "reference_genome": "GRCh38", "found": True, "pLI": _number(row, "lof.pLI"),
             "LOEUF": upper, "oe_lof": _number(row, "lof.oe"), "oe_lof_ci90": [lower, upper],
             "obs_lof": _number(row, "lof.obs"), "exp_lof": _number(row, "lof.exp"),
             "oe_mis": _number(row, "mis.oe"), "mis_z": _number(row, "mis.z_score"),
             "syn_z": _number(row, "syn.z_score"),
             "note": "Canonical transcript in the selected gnomAD constraint release."}
        yield row["transcript"], [row["gene"], row["gene_id"]], d


def _uniprot(row):
    if row["Organism (ID)"] != "9606" or row["Reviewed"].lower() != "reviewed":
        return
    acc, gene, seq = row["Entry"], row["Gene Names (primary)"], row["Sequence"]
    if not UNIPROT_ACC.fullmatch(acc):
        raise ValueError("invalid UniProt accession")
    if not re.fullmatch(r"[A-Z]+", seq) or len(seq) != int(row["Length"]):
        raise ValueError("invalid UniProt sequence length")
    item = {"accession": acc, "gene": gene, "protein_name": row["Protein names"],
            "entry_name": row["Entry Name"], "organism": "Homo sapiens", "length": len(seq), "sequence": seq}
    yield acc, [acc, gene], item


def _reactome(row):
    if row["species"] == "Homo sapiens" and re.fullmatch(r"R-HSA-[0-9]+", row["pathway"]):
        acc, pid = row["accession"], row["pathway"]
        yield acc + ":" + pid, [acc], {"st_id": pid, "name": row["name"], "in_disease": None,
                                     "inferred": None, "url": "https://reactome.org/content/detail/" + pid}


def _clinvar(row):
    vid = int(row["VariationID"])
    genes = _list(row["GeneSymbol"], r"[,;|]")
    rs = row.get("RS# (dbSNP)", "")
    rsid = "rs" + rs if rs.isdecimal() and int(rs) else None
    vcv = f"VCV{vid:09d}"
    loc = None
    if row.get("Assembly") == "GRCh38" and (row.get("Start") or "").isdecimal() and (row.get("Stop") or "").isdecimal():
        loc = f"{row['Chromosome']}:{row['Start']}-{row['Stop']}"
    d = {"accession": vcv, "title": row.get("Name"), "genes": genes, "variant_type": row.get("Type"),
         "germline_classification": row["ClinicalSignificance"] or None, "review_status": row.get("ReviewStatus"),
         "conditions": _list(row.get("PhenotypeList")), "last_evaluated": row.get("LastEvaluated"),
         "oncogenicity": row.get("Oncogenicity") or None, "somatic_clinical_impact": row.get("SomaticClinicalImpact") or None,
         "molecular_consequence": None, "protein_change": None, "grch38_location": loc, "spdi": None, "dbsnp": rsid,
         "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/"}
    yield vcv, [vcv, str(vid), rsid, *genes], d


ADAPTERS = {
    "hgnc": (_hgnc, "symbol name hgnc_id entrez_id ensembl_gene_id".split()),
    "mane": (_mane, "symbol HGNC_ID Ensembl_nuc RefSeq_nuc MANE_status".split()),
    "gnomad-constraint": (_constraint, "gene gene_id transcript canonical lof.pLI lof.oe lof.oe_ci.lower lof.oe_ci.upper lof.obs lof.exp mis.oe mis.z_score syn.z_score".split()),
    "clinvar": (_clinvar, "VariationID GeneSymbol ClinicalSignificance".split()),
    "uniprot-human": (_uniprot, ["Entry", "Reviewed", "Entry Name", "Protein names", "Gene Names (primary)",
                                 "Organism (ID)", "Length", "Sequence"]),
    "reactome": (_reactome, "accession pathway url name evidence species".split()),
}


def build_gene_spans(source, target):
    """Primary human gene features from an Ensembl or GENCODE GRCh38 GTF."""
    from ..assemblies import ToolInputError
    from ..reference import chromosome
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8-sig") as stream, closing(sqlite3.connect(target)) as db:
        db.execute("CREATE TABLE records(id TEXT PRIMARY KEY, data TEXT, rank INTEGER) WITHOUT ROWID")
        db.execute("CREATE TABLE identifiers(term TEXT, id TEXT, PRIMARY KEY(term,id)) WITHOUT ROWID")
        for line in stream:
            if line.startswith("#"):
                if ("genome-build" in line or "genome-version" in line) and re.search(r"GRCh37|hg19", line):
                    raise ValueError("GTF header conflicts with GRCh38")
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9:
                raise ValueError("invalid GTF row")
            if cols[2] != "gene":
                continue
            try:
                c = chromosome("GRCh38", cols[0])
            except ToolInputError:
                continue
            start, end = int(cols[3]), int(cols[4])
            if not 1 <= start <= end <= c.length or cols[6] not in ("+", "-"):
                raise ValueError("invalid GTF gene interval")
            attrs = dict(re.findall(r'(?:^|;)[ \t]*(\w+) "([^"]*)"', cols[8]))
            ensg, sym = attrs.get("gene_id", "").split(".")[0], attrs.get("gene_name", "")
            if not re.fullmatch(r"ENSG[0-9]{11}", ensg) or not sym:
                continue
            rid = f"{ensg}:{c.chrom}:{start}:{end}"
            row = {"ensembl_gene_id": ensg, "symbol": sym, "assembly": "GRCh38", "chrom": c.chrom,
                   "start": start, "end": end, "strand": cols[6], "coordinates": "1-based inclusive", "scope": "gene"}
            db.execute("INSERT OR IGNORE INTO records VALUES (?,?,0)", (rid, json.dumps(row, sort_keys=True)))
            db.executemany("INSERT OR IGNORE INTO identifiers VALUES (?,?)", [(ensg, rid), (sym.upper(), rid)])
        if not db.execute("SELECT 1 FROM records LIMIT 1").fetchone():
            raise ValueError("no primary human Ensembl genes in GTF")
        db.commit()


def build(name, source, target):
    if name == "clinvar":
        build_index(source, target)
    adapter, columns = ADAPTERS[name]
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8-sig", newline="") as stream, closing(sqlite3.connect(target)) as db:
        if name == "clinvar":
            # Phenotype and citation fields in the full export can exceed csv's field size limit.
            lines = (line.rstrip("\r\n").split("\t") for line in stream)
            header = next(lines, [])
            table = (dict(zip(header, fields)) for fields in lines)
        else:
            table = csv.DictReader(stream, delimiter="\t", fieldnames=columns if name == "reactome" else None)
            header = table.fieldnames or []
        if set(columns) - set(header):
            raise ValueError(f"{name}: missing columns {', '.join(sorted(set(columns) - set(header)))}")
        db.execute("CREATE TABLE records (id TEXT PRIMARY KEY, data TEXT NOT NULL, rank INTEGER) WITHOUT ROWID")
        db.execute("CREATE TABLE identifiers (term TEXT, id TEXT, PRIMARY KEY(term,id)) WITHOUT ROWID")
        if name == "hgnc":
            db.execute("CREATE TABLE names (id TEXT PRIMARY KEY, name TEXT) WITHOUT ROWID")
        count = 0
        for line, row in enumerate(table, 2):
            try:
                for rid, keys, data in adapter(row):
                    doc = json.dumps(data, sort_keys=True, ensure_ascii=True, allow_nan=False)
                    rank = int(name == "clinvar" and data.get("grch38_location") is not None)
                    db.execute("INSERT INTO records VALUES (?,?,?) ON CONFLICT(id) DO UPDATE SET "
                               "data=excluded.data, rank=excluded.rank WHERE excluded.rank > records.rank",
                               (rid, doc, rank))
                    db.executemany("INSERT OR IGNORE INTO identifiers VALUES (?,?)",
                                   ((key.upper(), rid) for key in keys if key))
                    if name == "hgnc":
                        db.execute("INSERT INTO names VALUES (?,?)", (rid, data["name"]))
                    count += 1
            except (TypeError, ValueError, KeyError, AttributeError) as exc:
                raise ValueError(f"invalid {name} row {line}: {exc}") from exc
        if not count:
            raise ValueError(f"{name}: no eligible human records")
        db.commit()
