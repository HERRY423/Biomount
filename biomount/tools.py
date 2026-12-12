"""Tool registry and implementations.

Every tool returns either a JSON-serialisable dict (exposed to mcpfs as
``structuredContent`` and printed as one JSON document) or a :class:`Text`
(printed verbatim, used for FASTA and TSV output).
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from typing import Callable

from .config import CONFIG
from . import local_knowledge, policy
from .local import literature, selected
from .sources import UNIPROT_ACC
from . import tool_views, variants
from .reference import Sequence, chromosome
from .variants import parse_vcflike
from .assemblies import ToolInputError, assembly_name, gnomad_selection
from .fetch import (
    LocalMiss,
    NotFound,
    Request,
    UpstreamError,
    current,
    fetch,
    fetch_many,
    ncbi,
    path_quote,
    q,
    try_fetch,
)


@dataclass
class Text:
    text: str
    mime_type: str = "text/tab-separated-values"


@dataclass
class Tool:
    name: str
    description: str
    properties: dict
    required: list
    fn: Callable
    title: str = ""
    local_only: bool = False

    def schema(self) -> dict:
        return {
            "name": self.name,
            **({"title": self.title} if self.title else {}),
            "description": self.description,
            "inputSchema": {
                "type": "object",
                "properties": {
                    **self.properties,
                    **({"view": {"type": "string", "enum": ["full", "compact"]}}
                       if self.name not in tool_views.TEXT_ONLY else {}),
                    "with_provenance": {"type": "boolean"},
                },
                "required": self.required,
                "additionalProperties": False,
            },
            "outputSchema": tool_views.output_schema(self.name, self.properties.get("format") == FORMAT),
            "annotations": {"readOnlyHint": True, "openWorldHint": not self.local_only and (
                policy.current().mode == "open" or (policy.current().mode == "private" and policy.current().public_ids))},
        }


TOOLS: dict[str, Tool] = {}

FORMAT = {
    "type": "string",
    "enum": ["json", "tsv"],
    "default": "json",
}
BUILD = {
    "type": "string",
    "enum": ["GRCh38", "GRCh37"],
    "default": "GRCh38",
}


def tool(name, description, properties, required=(), title="", *, local_only=False):
    def wrap(fn):
        TOOLS[name] = Tool(name, description, properties, list(required), fn, title, local_only)
        return fn

    return wrap


# ------------------------------------------------------------------ helpers


def to_tsv(rows: list[dict], columns: list[str] | None = None) -> Text:
    if columns is None:
        columns = []
        for r in rows:
            for k in r:
                if k not in columns:
                    columns.append(k)

    def cell(v):
        if v is None:
            return ""
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, (list, tuple)):
            return ";".join(cell(x) for x in v)
        if isinstance(v, dict):
            return json.dumps(v, separators=(",", ":"))
        return str(v).replace("\t", " ").replace("\n", " ")

    lines = ["\t".join(columns)]
    lines += ["\t".join(cell(r.get(c)) for c in columns) for r in rows]
    return Text("\n".join(lines) + "\n")


def table(rows: list[dict], fmt: str | None, columns=None, **meta) -> dict | Text:
    if (fmt or "json") == "tsv":
        return to_tsv(rows, columns)
    return {**meta, "count": len(rows), "results": rows}


def need(args: dict, *names) -> str:
    for n in names:
        v = args.get(n)
        if v not in (None, ""):
            return str(v).strip()
    raise ToolInputError(f"missing required argument: --{names[0]}")


def int_arg(args, name, default, lo, hi) -> int:
    v = args.get(name, default)
    try:
        v = int(v)
    except (TypeError, ValueError):
        raise ToolInputError(f"--{name} must be an integer") from None
    if not lo <= v <= hi:
        raise ToolInputError(f"--{name} must be between {lo} and {hi}")
    return v


def _private_mirror(build):
    from urllib.parse import urlsplit
    return policy.current().mode == "private" and policy.local_host(urlsplit(ensembl(build)).hostname)


def ensembl(build: str | None) -> str:
    assembly = assembly_name(build)
    current().data_versions["reference_assembly"] = assembly
    return CONFIG.ensembl_grch37_url if assembly == "GRCh37" else CONFIG.ensembl_url



def gene_class(value):
    if re.fullmatch(r"(?:[0-9]{1,9}|HGNC:[0-9]{1,8}|ENSG[0-9]{11}(?:\.[0-9]{1,3})?)", value, re.I | re.ASCII):
        return "S0"
    if not re.fullmatch(r"[A-Z][A-Z0-9-]{0,19}", value, re.I | re.ASCII):
        return "S3"
    if CONFIG.restricted:
        # A syntactically plausible string is not necessarily a published gene symbol.
        try:
            record = local_knowledge.lookup(value)
        except LocalMiss:
            return "S3"
        if record["symbol"].upper() != value.upper():
            return "S3"
    return "S0"


def _local_protein(value):
    ds = selected("uniprot-human")
    if ds:
        count, rows = ds.lookup(value, 2)
        if count == 1:
            if not UNIPROT_ACC.fullmatch(rows[0]["accession"]):
                raise ValueError("invalid accession in the selected UniProt dataset")
            return rows[0]
        if count > 1:
            raise ToolInputError("multiple reviewed entries for this gene; supply a UniProt accession")
    return None


def resolve_uniprot(value: str) -> str:
    """UniProt accession for an accession or a human gene symbol (reviewed entry)."""
    v = value.strip()
    if UNIPROT_ACC.fullmatch(v.upper()):
        return v.upper()
    protein = _local_protein(v)
    if protein:
        return protein["accession"]
    if selected("hgnc"):
        try:
            accessions = local_knowledge.lookup(v)["uniprot_swissprot"]
        except LocalMiss:
            accessions = []
        if len(accessions) == 1 and UNIPROT_ACC.fullmatch(accessions[0]):
            return accessions[0]
    url = q(
        "https://rest.uniprot.org/uniprotkb/search",
        query=f"gene_exact:{v} AND organism_id:9606 AND reviewed:true",
        fields="accession",
        format="json",
        size=1,
    )
    hits = fetch(Request(url, "UniProt REST", input_class=gene_class(v), ttl=30 * 86400)).get("results", [])
    if not hits:
        raise NotFound(f"no reviewed human UniProt entry for gene {v!r}")
    accession = hits[0].get("primaryAccession")
    if not isinstance(accession, str) or not UNIPROT_ACC.fullmatch(accession):
        raise UpstreamError("UniProt returned an invalid accession")
    return accession


# ------------------------------------------------------------------- genes

MYGENE_FIELDS = (
    "symbol,name,alias,type_of_gene,entrezgene,HGNC,MIM,ensembl.gene,"
    "uniprot.Swiss-Prot,summary,genomic_pos,map_location"
)


def _mygene_query(term: str) -> str:
    t = term.strip()
    if re.fullmatch(r"ENSG\d+(\.\d+)?", t, re.I):
        return f"ensembl.gene:{t.split('.')[0].upper()}"
    if t.isdigit():
        return f"entrezgene:{t}"
    if re.fullmatch(r"HGNC:\d+", t, re.I):
        return f"HGNC:{t.split(':')[1]}"
    return f"symbol:{t}"


def gene_record(gene: str, build: str | None = None) -> dict:
    if local_knowledge.has_local_genes():
        assembly = assembly_name(build)
        frozen = local_knowledge.frozen_record("gene", gene.upper(), assembly)
        if frozen:
            return frozen["gene"]
        try:
            identity = local_knowledge.lookup(gene)
        except LocalMiss:
            if CONFIG.restricted and not (policy.current().public_ids and policy.current().mode == "private"):
                raise
        else:
            if identity["symbol"] != gene.upper():
                frozen = local_knowledge.frozen_record("gene", identity["symbol"], assembly)
            if frozen:
                return frozen["gene"]
            dataset = selected("mane") if assembly == "GRCh38" else None
            mane = dataset.lookup(identity["hgnc_id"])[1] if dataset else []
            spans = selected("gene-spans:GRCh38") if assembly == "GRCh38" else None
            ensg = identity.get("ensembl_gene_id")
            locations = spans.lookup(ensg)[1] if spans and ensg else []
            location = locations[0] if len(locations) == 1 else {
                "assembly": assembly, "chrom": None, "start": None, "end": None, "strand": None}
            current().data_versions["reference_assembly"] = assembly
            summary = None
            summary_state = "not_local"
            symbol = identity["symbol"]
            if policy.current().public_ids and gene_class(symbol) == "S0":
                req = Request(q("https://mygene.info/v3/query", q=_mygene_query(symbol), species="human",
                                fields="symbol,summary", size=1), "MyGene.info", input_class="S0")
                try:
                    hits = fetch(req).get("hits") or []
                    if hits and hits[0].get("symbol") == symbol:
                        summary = hits[0].get("summary")
                    summary_state = "ok" if summary else "not_found"
                except UpstreamError:
                    summary_state = "upstream_error"
            return {**identity, "location": location, "locations": locations,
                    "biotype": None, "canonical_transcript": None, "transcript_count": None,
                    "summary": summary, "mane": mane, "components": {"refseq_summary": {"status": summary_state},
                    "mane": {"status": ("ok" if mane else "not_found") if dataset else "not_local"}}}
    base = ensembl(build)
    hits = fetch(
        Request(
            q(
                "https://mygene.info/v3/query",
                q=_mygene_query(gene),
                species="human",
                fields=MYGENE_FIELDS,
                size=1,
            ),
            "MyGene.info", input_class=gene_class(gene),
        )
    ).get("hits", [])
    if not hits:
        raise NotFound(f"no human gene matches {gene!r}")
    h = hits[0]
    ens = h.get("ensembl")
    if isinstance(ens, list):
        ens = ens[0]
    ensg = (ens or {}).get("gene")
    lookup = None
    if ensg:
        lookup = try_fetch(
            Request(
                q(f"{base}/lookup/id/{ensg}", expand=1, mane=1),
                "Ensembl REST", input_class=gene_class(ensg),
                headers={"Content-Type": "application/json"},
            )
        )
    if lookup and lookup.get("assembly_name") not in (None, assembly_name(build)):
        raise UpstreamError("Ensembl gene record belongs to a different reference assembly")
    canonical, mane = None, []
    if lookup:
        for t in lookup.get("Transcript", []):
            if t.get("is_canonical"):
                canonical = f"{t['id']}.{t.get('version')}" if t.get("version") else t["id"]
            for m in t.get("MANE") or []:
                mane.append(
                    {
                        "type": m.get("type"),
                        "ensembl_transcript": f"{m['id']}.{m.get('version')}",
                        "refseq_transcript": m.get("refseq_match"),
                    }
                )
    sp = (h.get("uniprot") or {}).get("Swiss-Prot")
    alias = h.get("alias") or []
    return {
        "symbol": h.get("symbol"),
        "name": h.get("name"),
        "aliases": alias if isinstance(alias, list) else [alias],
        "type": h.get("type_of_gene"),
        "entrez_id": h.get("entrezgene"),
        "hgnc_id": f"HGNC:{h['HGNC']}" if h.get("HGNC") else None,
        "omim_id": h.get("MIM"),
        "ensembl_gene_id": ensg,
        "uniprot_swissprot": sp if isinstance(sp, list) else ([sp] if sp else []),
        "cytoband": h.get("map_location"),
        "location": {
            "assembly": "GRCh37" if (build or "").upper() == "GRCH37" else "GRCh38",
            "chrom": lookup.get("seq_region_name") if lookup else None,
            "start": lookup.get("start") if lookup else None,
            "end": lookup.get("end") if lookup else None,
            "strand": lookup.get("strand") if lookup else None,
        },
        "biotype": lookup.get("biotype") if lookup else None,
        "canonical_transcript": canonical,
        "mane": mane,
        "transcript_count": len(lookup.get("Transcript", [])) if lookup else None,
        "summary": h.get("summary"),
    }


@tool(
    "gene_lookup",
    "Human gene identifiers, genomic location, MANE transcripts and summary.",
    {
        "gene": {"type": "string", "description": "Gene symbol (TP53), Ensembl gene ID (ENSG...), Entrez ID (7157) or HGNC:ID."},
        "build": BUILD,
    },
    ["gene"],
    "Gene lookup",
)
def gene_lookup(args):
    return gene_record(need(args, "gene"), args.get("build"))


GENE_SEARCH_COLS = ["symbol", "name", "entrez_id", "ensembl_gene_id", "type", "cytoband", "score"]


@tool(
    "gene_search",
    "Find human genes by symbol, alias, name or keyword.",
    {
        "query": {"type": "string", "description": "Search text, e.g. 'mismatch repair' or 'CD274'."},
        "size": {"type": "integer", "description": "Maximum hits (1-100, default 10)."},
        "format": FORMAT,
    },
    ["query"],
    "Gene search",
)
def gene_search(args):
    term = need(args, "query")
    size = int_arg(args, "size", 10, 1, 100)
    if local_knowledge.has_local_genes():
        try:
            hits = local_knowledge.search(term, size)
        except LocalMiss:
            if CONFIG.restricted:
                raise
        else:
            return table(hits, args.get("format"), GENE_SEARCH_COLS, query=term, scope="local_gene_identity")
    hits = fetch(
        Request(
            q(
                "https://mygene.info/v3/query",
                q=term,
                species="human",
                fields="symbol,name,entrezgene,ensembl.gene,type_of_gene,map_location",
                size=size,
            ),
            "MyGene.info", input_class="S3",
        )
    ).get("hits", [])
    rows = []
    for h in hits:
        ens = h.get("ensembl")
        if isinstance(ens, list):
            ens = ens[0]
        rows.append(
            {
                "symbol": h.get("symbol"),
                "name": h.get("name"),
                "entrez_id": h.get("entrezgene"),
                "ensembl_gene_id": (ens or {}).get("gene"),
                "type": h.get("type_of_gene"),
                "cytoband": h.get("map_location"),
                "score": round(h.get("_score", 0), 3),
            }
        )
    return table(rows, args.get("format"), GENE_SEARCH_COLS, query=term)


# ---------------------------------------------------------------- proteins


def _texts(comment) -> list[str]:
    return [t.get("value", "") for t in comment.get("texts", []) if t.get("value")]


@tool(
    "protein_lookup",
    "Reviewed UniProt protein identity, function, domains and cross-references.",
    {"protein": {"type": "string", "description": "UniProt accession or gene symbol."}},
    ["protein"],
    "Protein lookup",
)
def protein_lookup(args):
    value = need(args, "protein", "accession", "gene")
    protein = _local_protein(value)
    if protein:
        summary = {k: v for k, v in protein.items() if k != "sequence"}
        missing = ("mass_da", "annotation_score", "function", "subcellular_location", "diseases",
                   "domains_regions", "keywords", "pdb_count", "pdb_ids", "alphafold")
        return {**summary, **dict.fromkeys(missing), "url": f"https://www.uniprot.org/uniprotkb/{protein['accession']}/entry",
                "components": {"extended_annotation": {"status": "not_local"}}}
    acc = resolve_uniprot(value)
    base = f"https://rest.uniprot.org/uniprotkb/{path_quote(acc)}"
    core, extra, feats = fetch_many(
        [
            Request(
                q(base, format="json", fields="accession,id,protein_name,gene_names,organism_name,length,mass,cc_function,annotation_score"),
                "UniProt REST", input_class="S0",
            ),
            Request(
                q(base, format="json", fields="accession,cc_subcellular_location,cc_disease,keyword,xref_pdb,xref_alphafolddb"),
                "UniProt REST", input_class="S0",
            ),
            Request(q(base, format="json", fields="accession,ft_domain,ft_region,ft_dna_bind,ft_zn_fing,ft_motif"), "UniProt REST", input_class="S0"),
        ]
    )
    desc = core.get("proteinDescription", {})
    rec = (desc.get("recommendedName") or {}).get("fullName", {}).get("value")
    if not rec and desc.get("submissionNames"):
        rec = desc["submissionNames"][0]["fullName"]["value"]
    function, locations, diseases = [], [], []
    for c in core.get("comments", []) + extra.get("comments", []):
        kind = c.get("commentType")
        if kind == "FUNCTION":
            function += _texts(c)
        elif kind == "SUBCELLULAR LOCATION":
            for loc in c.get("subcellularLocations", []):
                v = loc.get("location", {}).get("value")
                if v and v not in locations:
                    locations.append(v)
        elif kind == "DISEASE" and c.get("disease"):
            d = c["disease"]
            diseases.append(
                {"name": d.get("diseaseId"), "acronym": d.get("acronym"),
                 "omim": (d.get("diseaseCrossReference") or {}).get("id")}
            )
    xrefs = extra.get("uniProtKBCrossReferences", [])
    pdb = [x["id"] for x in xrefs if x.get("database") == "PDB"]
    afdb = [x["id"] for x in xrefs if x.get("database") == "AlphaFoldDB"]
    regions = [
        {
            "type": f.get("type"),
            "description": f.get("description"),
            "start": f.get("location", {}).get("start", {}).get("value"),
            "end": f.get("location", {}).get("end", {}).get("value"),
        }
        for f in feats.get("features", [])
    ]
    genes = core.get("genes") or [{}]
    return {
        "accession": core.get("primaryAccession", acc),
        "entry_name": core.get("uniProtkbId"),
        "protein_name": rec,
        "gene": (genes[0].get("geneName") or {}).get("value"),
        "organism": (core.get("organism") or {}).get("scientificName"),
        "length": (core.get("sequence") or {}).get("length"),
        "mass_da": (core.get("sequence") or {}).get("molWeight"),
        "annotation_score": core.get("annotationScore"),
        "function": " ".join(function) or None,
        "subcellular_location": locations,
        "diseases": diseases,
        "domains_regions": regions,
        "keywords": [k.get("name") for k in extra.get("keywords", [])],
        "pdb_count": len(pdb),
        "pdb_ids": pdb[:50],
        "alphafold": [f"https://alphafold.ebi.ac.uk/entry/{a}" for a in afdb],
        "url": f"https://www.uniprot.org/uniprotkb/{acc}/entry",
    }


@tool(
    "protein_sequence",
    "UniProt FASTA by accession, isoform or human gene symbol.",
    {"protein": {"type": "string", "description": "UniProt accession or gene symbol."}},
    ["protein"],
    "Protein sequence",
)
def protein_sequence(args):
    value = need(args, "protein", "accession", "gene").upper()
    protein = _local_protein(value)
    if protein:
        seq = protein["sequence"]
        header = f">sp|{protein['accession']}|{protein['entry_name']} {protein['protein_name']}"
        return Text(header + "\n" + "".join(seq[i:i+60] + "\n" for i in range(0, len(seq), 60)), "text/x-fasta")
    if local_knowledge.prefer_snapshot():
        if not UNIPROT_ACC.fullmatch(value):
            gene = local_knowledge.frozen_record("gene", value)
            accessions = (gene or {}).get("gene", {}).get("uniprot_swissprot", [])
            if len(accessions) == 1:
                value = accessions[0]
        frozen = local_knowledge.frozen_record("protein", value)
        if frozen is not None:
            return Text(frozen, "text/x-fasta")
    if CONFIG.restricted:
        raise LocalMiss("Install uniprot-human or select a snapshot containing this protein sequence.")
    acc = resolve_uniprot(need(args, "protein", "accession", "gene"))
    text = fetch(
        Request(
            f"https://rest.uniprot.org/uniprotkb/{path_quote(acc)}.fasta",
            "UniProt REST", input_class="S0",
            headers={"Accept": "text/plain"},
            parse="text",
        )
    )
    return Text(text if text.endswith("\n") else text + "\n", "text/x-fasta")


# ------------------------------------------------------------------ genome

REGION = re.compile(
    r"^(?:chr)?([0-9]{1,2}|X|Y|MT|M)[:\s]+([\d,]+)\s*[-_.]{1,2}\s*([\d,]+)(?::(-?1))?$", re.I
)


@tool(
    "region_sequence",
    "Human reference FASTA, 1-based inclusive, up to 1 Mb.",
    {
        "region": {"type": "string", "description": "chrom:start-end, e.g. chr17:7674200-7674240."},
        "build": BUILD,
        "strand": {"type": "integer", "enum": [1, -1], "description": "1 (forward, default) or -1 (reverse complement)."},
        "expand": {"type": "integer", "description": "Flanking bases added on both sides (default 0)."},
        "soft_mask": {"type": "boolean", "description": "Lower-case repeat-masked bases (default false)."},
    },
    ["region"],
    "Genomic region sequence",
)
def region_sequence(args):
    m = REGION.match(need(args, "region").replace(" ", ""))
    if not m:
        raise ToolInputError("--region must look like chr17:7674200-7674240")
    chrom, start, end = m.group(1).upper(), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
    chrom = "MT" if chrom == "M" else chrom
    if end < start:
        raise ToolInputError("region end must be >= start")
    flank = int_arg(args, "expand", 0, 0, 100_000)
    if end - start + 1 + 2 * flank > CONFIG.max_region_bp:
        raise ToolInputError(f"region longer than {CONFIG.max_region_bp:,} bp; split it or set BIOMOUNT_MAX_REGION_BP")
    strand = int(args.get("strand") or m.group(4) or 1)
    if start < 1 or strand not in (-1, 1):
        raise ToolInputError("region start must be positive and strand must be 1 or -1")
    assembly = assembly_name(args.get("build"))
    current().data_versions["reference_assembly"] = assembly
    if CONFIG.restricted or (CONFIG.reference_dir and CONFIG.prefer != "remote") or selected("reference:" + assembly):
        if args.get("soft_mask") and CONFIG.restricted:
            raise LocalMiss("Local references contain uppercase bases only.")
        c = chromosome(assembly, chrom)
        lo, hi = max(0, start-1-flank), min(c.length, end+flank)
        if end > c.length:
            raise ToolInputError("region exceeds chromosome length")
        if not args.get("soft_mask"):
            try:
                bases = Sequence(c).read(lo, hi)
            except LocalMiss:
                if CONFIG.restricted and not _private_mirror(args.get("build")):
                    raise
            else:
                if strand == -1:
                    bases = _complement(bases)
                return Text(f">{c.accession}:{lo+1}-{hi}:{strand}\n{bases}\n", "text/x-fasta")
    url = q(
        f"{ensembl(args.get('build'))}/sequence/region/human/{chrom}:{start}..{end}:{strand}",
        expand_5prime=flank or None,
        expand_3prime=flank or None,
        mask="soft" if args.get("soft_mask") else None,
    )
    text = fetch(Request(url, "Ensembl REST", input_class="S1", headers={"Accept": "text/x-fasta"}, parse="text"))
    return Text(text if text.endswith("\n") else text + "\n", "text/x-fasta")


# --------------------------------------------------------------- variants

RSID = re.compile(r"^rs\d+$", re.I)


def _split_variants(raw) -> list[str]:
    if raw is None:
        raise ToolInputError("missing required argument: --variant")
    if isinstance(raw, list):
        items = [str(x) for x in raw]
    else:
        items = re.split(r"[,;\n]+", str(raw))
    items = [x.strip() for x in items if x.strip()]
    if not items:
        raise ToolInputError("missing required argument: --variant")
    if len(items) > 200:
        raise ToolInputError("at most 200 variants per call (VEP REST limit)")
    return items


def _complement(a: str) -> str:
    return a.translate(str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn"))[::-1]


def _allele_identity(record: dict, ref: str, alt: str):
    """Compare explicit alleles in forward-strand coordinates, trimming shared bases."""
    chrom, start = record.get("seq_region_name"), record.get("start")
    strand = record.get("strand", 1)
    if not chrom or not isinstance(start, int) or strand not in (1, -1):
        return None
    ref, alt = ref.upper(), alt.upper()
    if ref == alt or not all(re.fullmatch(r"[ACGT]+|-", allele) for allele in (ref, alt)):
        return None
    ref, alt = ref.replace("-", ""), alt.replace("-", "")
    if strand == -1:
        ref, alt = _complement(ref), _complement(alt)
    prefix = 0
    while prefix < min(len(ref), len(alt)) and ref[prefix] == alt[prefix]:
        prefix += 1
    ref, alt = ref[prefix:], alt[prefix:]
    suffix = 0
    while suffix < min(len(ref), len(alt)) and ref[-1 - suffix] == alt[-1 - suffix]:
        suffix += 1
    if suffix:
        ref, alt = ref[:-suffix], alt[:-suffix]
    chrom = chrom.upper().removeprefix("CHR")
    return ("MT" if chrom == "M" else chrom, start + prefix, ref, alt)


def _vep_evidence(rec: dict, identity, sequence=None, normalized=None) -> dict:
    ids, clinical, frequencies, conflicts = set(), set(), {}, set()
    if identity is not None:
        for colocated in rec.get("colocated_variants") or []:
            if colocated.get("assembly_name") not in (None, rec.get("assembly_name")):
                continue
            ref, *alts = (colocated.get("allele_string") or "").split("/")
            for alt in alts:
                observed = _allele_identity(colocated, ref, alt)
                if observed != identity:
                    if not (observed and sequence and normalized and normalized.get("vrs_id")
                            and observed[0] == identity[0] and len(observed[2]) != len(observed[3])):
                        continue
                    location = normalized["vrs"]["location"]
                    start = observed[1]-1
                    if start < location["start"] or start + len(observed[2]) > location["end"]:
                        continue
                    candidate = variants.Edit(sequence.contig, start, observed[2], observed[3])
                    if variants.identify(candidate, sequence).get("vrs_id") != normalized["vrs_id"]:
                        continue
                if colocated.get("id"):
                    ids.add(colocated["id"])
                # A record-wide ClinVar label on multiple ALTs is ambiguous.
                if len(alts) == 1:
                    clinical.update(colocated.get("clin_sig") or [])
                for key, value in ((colocated.get("frequencies") or {}).get(alt) or {}).items():
                    if not key.startswith("gnomad") or value is None:
                        continue
                    if key in frequencies and frequencies[key] != value:
                        conflicts.add(key)
                    frequencies[key] = value
    for key in conflicts:
        frequencies.pop(key)
    return {
        "existing_ids": sorted(ids),
        "clinvar_significance": sorted(clinical),
        "gnomad_exomes_af": frequencies.pop("gnomade", None),
        "gnomad_genomes_af": frequencies.pop("gnomadg", None),
        "gnomad_population_af": frequencies or None,
        "frequency_conflicts": sorted(conflicts),
    }


def _vep_row(rec: dict, all_tx: bool, ref: str, alt: str | None, multiallelic: bool,
             sequence=None, normalized=None) -> dict:
    tcs = rec.get("transcript_consequences") or []
    if multiallelic:
        tcs = [t for t in tcs if t.get("variant_allele") == alt]
    chosen = tcs if all_tx else (
        [t for t in tcs if tool_views.vep_flag(t.get("mane_select"))]
        or [t for t in tcs if tool_views.vep_flag(t.get("canonical"))]
        or sorted(tcs, key=tool_views.transcript_rank)[:1]
    )
    tx = [
        {
            "allele": t.get("variant_allele"),
            "gene_symbol": t.get("gene_symbol"),
            "gene_id": t.get("gene_id"),
            "transcript_id": t.get("transcript_id"),
            "mane_select": t.get("mane_select"),
            "canonical": tool_views.vep_flag(t.get("canonical")),
            "consequence": t.get("consequence_terms"),
            "impact": t.get("impact"),
            "hgvsc": t.get("hgvsc"),
            "hgvsp": t.get("hgvsp"),
            "exon": t.get("exon"),
            "intron": t.get("intron"),
            "protein_position": t.get("protein_start"),
            "amino_acids": t.get("amino_acids"),
            "sift": f"{t['sift_prediction']}({t.get('sift_score')})" if t.get("sift_prediction") else None,
            "polyphen": f"{t['polyphen_prediction']}({t.get('polyphen_score')})" if t.get("polyphen_prediction") else None,
        }
        for t in chosen
    ]
    identity = _allele_identity(rec, ref, alt) if alt is not None else None
    return {
        "location": f"{rec.get('seq_region_name')}:{rec.get('start')}-{rec.get('end')}",
        "assembly": rec.get("assembly_name"),
        "allele_string": f"{ref}/{alt}" if multiallelic else rec.get("allele_string"),
        "allele": alt,
        "variant_class": None if multiallelic else rec.get("variant_class"),
        "most_severe_consequence": None if multiallelic else rec.get("most_severe_consequence"),
        **_vep_evidence(rec, identity, sequence, normalized),
        "transcripts": tx,
    }


VEP_COLUMNS = [
    "input", "ref_check", "location", "allele_string", "variant_class", "most_severe_consequence",
    "allele", "gene_symbol", "transcript_id", "mane_select", "consequence", "impact", "hgvsc", "hgvsp",
    "sift", "polyphen", "existing_ids", "clinvar_significance", "gnomad_exomes_af", "gnomad_genomes_af",
    "assembly", "annotation_status", "frequency_conflicts", "reference_assembly", "gnomad_dataset",
    "normalization_status", "spdi", "vrs_id",
]


@tool("variant_normalize", "Reference-verified human small alleles as contextual SPDI and GA4GH VRS 2.0.",
      {"variant": {"type": "string", "description": "One or more comma-separated alleles."}, "build": BUILD}, ["variant"])
def variant_normalize(args):
    assembly = assembly_name(args.get("build"))
    current().data_versions.update(reference_assembly=assembly, vrs_version="2.0")
    rows, alleles = [], {}
    for item in _split_variants(args.get("variant")):
        result = variants.identify(variants.parse_edit(item, assembly))
        rows.append({"input": item, **result})
        if result["status"] == "normalized":
            entry = alleles.setdefault(result["vrs_id"], {"spdi": result["spdi"], "inputs": []})
            if item not in entry["inputs"]:
                entry["inputs"].append(item)
    return {"assembly": assembly, "count": len(rows), "results": rows, "alleles": alleles}


def _variant_result(rows, fmt):
    if fmt == "tsv":
        flat = [{**row, **tx} for row in rows for tx in (row["transcripts"] or [{}])]
        return to_tsv(flat, VEP_COLUMNS)
    return {"count": len(rows), "results": rows}


def _identity_fields(result):
    refget = result.get("vrs", {}).get("location", {}).get("sequenceReference", {}).get("refgetAccession")
    return {"normalization_status": result["status"], "spdi": result.get("spdi"), "vrs_id": result.get("vrs_id"),
            **({"refget": refget} if refget else {})}


@tool(
    "variant_annotate",
    "Human Ensembl VEP consequences, HGVS and population evidence. Accepts up to 200 rsIDs, HGVS or chrom-pos-ref-alt alleles. Check annotation_status per allele.",
    {
        "variant": {"type": "string", "description": "One or more variants, comma-separated."},
        "build": BUILD,
        "all_transcripts": {"type": "boolean", "description": "Keep all overlapping transcripts."},
        "format": FORMAT,
    },
    ["variant"],
    "Variant annotation (VEP)",
)
def variant_annotate(args):
    items = _split_variants(args.get("variant") or args.get("variants"))
    build = args.get("build")
    base = ensembl(build)
    assembly = assembly_name(build)
    current().data_versions["vrs_version"] = "2.0"
    use_mirror = _private_mirror(build)
    from .local.vep import configured
    worker = configured(assembly)
    local_only = CONFIG.restricted and not (use_mirror or worker)
    if local_only or local_knowledge.prefer_snapshot():
        rows_by_input = {it: [] for it in items}
        missing = []
        for it, rows in rows_by_input.items():
            if variants.SPDI.fullmatch(it) or parse_vcflike(it):
                edit = variants.parse_edit(it, assembly)
                result = variants.identify(edit, Sequence(edit.contig, online=not (worker or use_mirror or local_only)))
            elif RSID.fullmatch(it) or re.search(r":[cgnmpr]\.", it):
                result = {"status": "local_miss"}
            else:
                raise ToolInputError("expected an rsID, HGVS, SPDI or chrom-pos-ref-alt")
            if not args.get("all_transcripts"):
                frozen = local_knowledge.frozen_record("variant", result.get("vrs_id") or it, assembly)
                if frozen is None and result.get("vrs_id"):
                    frozen = local_knowledge.frozen_record("variant", it, assembly)
                if frozen:
                    for row in frozen["results"]:
                        status = row.get("annotation_status")
                        identity = {"status": status} if status in ("ref_mismatch", "ref_unavailable") else result
                        rows.append({**_identity_fields(identity), **row, "input": it})
                    continue
            status = result["status"]
            if not local_only and status != "ref_mismatch":
                missing.append(it)
                continue
            rows.append({"input": it, "assembly": assembly, "reference_assembly": assembly,
                         "annotation_status": "ref_mismatch" if status == "ref_mismatch" else "local_miss",
                         "ref_check": "ok" if status == "normalized" else status,
                         "transcripts": [], **_identity_fields(result)})
        if missing:
            for row in _vep_rows(missing, assembly, base, use_mirror, bool(args.get("all_transcripts")), worker):
                rows_by_input[row["input"]].append(row)
        rows = [row for it in items for row in rows_by_input[it]]
    else:
        rows = _vep_rows(items, assembly, base, use_mirror, bool(args.get("all_transcripts")), worker)
    return _variant_result(rows, args.get("format"))


def _vep_rows(items, assembly, base, use_mirror, all_tx, worker=None):
    current().data_versions.update(frequency_source="Ensembl VEP", gnomad_dataset=None)
    opts = {"mane": 1, "canonical": 1, "hgvs": 1, "variant_class": 1, "numbers": 1,
            "af_gnomade": 1, "af_gnomadg": 1, "symbol": 1}
    if assembly == "GRCh37":
        opts.pop("mane")
    groups: dict[str, list] = {"region": [], "hgvs": [], "id": []}
    region_inputs = {}
    rows_by_input: dict[str, list] = {it: [] for it in items}
    ref_checks = {}
    edits, identities, sequences = {}, {}, {}
    resolutions = {}
    for it in rows_by_input:
        coordinate = it
        if worker and RSID.fullmatch(it):
            from .local import sites
            _, ds = gnomad_selection(assembly)
            matches = sites.resolve_rs(sites.installed(ds), it)
            if len(matches) == 1:
                coordinate = matches[0]
                resolutions[it] = {"source": "local gnomAD sites", "coordinate": coordinate}
            elif len(matches) > 1 and CONFIG.restricted:
                rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": None,
                                          "annotation_status": "ambiguous_rsid", "transcripts": []})
                continue
        if worker:
            genomic = re.fullmatch(r"(NC_[0-9]+\.[0-9]+):g\.([1-9][0-9]*)([ACGT])>([ACGT])", it, re.I)
            if genomic:
                coordinate = f"{genomic[1].upper()}:{int(genomic[2])-1}:{genomic[3].upper()}:{genomic[4].upper()}"
                resolutions[it] = {"source": "genomic HGVS substitution", "spdi_input": coordinate}
        if RSID.match(coordinate):
            groups["id"].append(it)
        elif parse_vcflike(coordinate) or variants.SPDI.fullmatch(coordinate):
            edit = edits[it] = variants.parse_edit(coordinate, assembly)
            sequence = sequences.setdefault(edit.contig, Sequence(edit.contig, online=not (use_mirror or worker)))
            try:
                chrom, pos, ref, alt = variants.as_vcf(edit, sequence)
            except (LocalMiss, variants.UncertainReference):
                identities[it] = {"status": "local_miss"}
                rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": "UNAVAILABLE",
                                          "annotation_status": "ref_unavailable", "transcripts": []})
                continue
            token = f"biomount_{len(region_inputs)}"
            region = f"{chrom}:{pos}..{pos + len(ref) - 1}:1"
            line = f"{chrom} {pos} {token} {ref} {alt} . . ."
            region_inputs[token] = (it, region, ref, line)
        elif ":" in it and re.search(r":[cgnmpr]\.", it):
            groups["hgvs"].append(it)
        else:
            raise ToolInputError(f"unrecognised variant {it!r}: use rsID, HGVS, SPDI or chrom-pos-ref-alt")
    # Validate coordinate inputs first, so an invalid record never reaches VEP.
    regions = sorted({region for _, region, _, _ in region_inputs.values()})
    if use_mirror or worker:
        # The coordinate and REF must be checked against the selected local assembly before VEP.
        genome = {}
        for it, region, ref, line in region_inputs.values():
            pos = int(line.split()[1]) - 1
            try:
                genome[region] = sequences[edits[it].contig].read(pos, pos + len(ref))
            except LocalMiss:
                pass
    else:
        ref_reqs = [Request(f"{base}/sequence/region/human", "Ensembl REST", input_class="S2",
                            body=json.dumps({"regions": regions[i:i + 50]}).encode())
                    for i in range(0, len(regions), 50)]
        genome = {rec.get("query"): (rec.get("seq") or "").upper()
                  for chunk in fetch_many(ref_reqs) for rec in chunk}
    for it, region, ref, line in region_inputs.values():
        sequence = genome.get(region, "")
        if len(sequence) != len(ref) or not re.fullmatch(r"[ACGT]+", sequence):
            ref_checks[it] = "UNAVAILABLE"
            status = "ref_unavailable"
        elif sequence != ref:
            ref_checks[it] = f"MISMATCH: genome has {sequence} at {region.rsplit(':', 1)[0]}"
            status = "ref_mismatch"
        else:
            ref_checks[it] = "ok"
            edit = edits[it]
            seq = sequences[edit.contig]
            pos = int(line.split()[1]) - 1
            seq.spans.append((pos, sequence))
            identities[it] = variants.identify(edit, seq)
            status = identities[it]["status"]
            if status not in ("no_change", "ambiguous_sequence", "ref_mismatch"):
                if worker:
                    from .local.vep import covers
                    if not covers(worker, edit.contig.chrom, pos+1, len(ref)):
                        rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": "ok",
                                                  "annotation_status": "local_miss", "transcripts": []})
                        continue
                groups["region"].append(line)
                continue
        identities[it] = {"status": status}
        rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": ref_checks[it],
                                  "annotation_status": status, "transcripts": []})

    batches = []
    reqs, kinds = [], []
    key = {"region": "variants", "hgvs": "hgvs_notations", "id": "ids"}
    for kind, vals in groups.items():
        if not vals:
            continue
        if worker and kind == "region":
            from .local.vep import annotate
            batches.append((kind, annotate(worker, vals)))
            continue
        if worker and CONFIG.restricted:
            for it in vals:
                rows_by_input[it].append({"input": it, "assembly": assembly, "ref_check": None,
                                          "annotation_status": "local_miss", "transcripts": []})
            continue
        body = json.dumps({key[kind]: vals, **opts}, sort_keys=True).encode()
        inputs = tuple(region_inputs[line.split()[2]][0] for line in vals) if kind == "region" else tuple(vals)
        reqs.append(Request(f"{base}/vep/homo_sapiens/{kind}", "Ensembl VEP", body=body,
                            input_class="S2", audit_inputs=inputs))
        kinds.append(kind)
    if reqs:
        batches.extend(zip(kinds, fetch_many(reqs)))
    for kind, recs in batches:
        for rec in recs:
            if rec.get("assembly_name") not in (None, assembly):
                continue
            it = rec.get("input") or rec.get("id")
            if kind == "region":
                parts = str(it).split()
                token = parts[2] if len(parts) > 2 else rec.get("id")
                entry = region_inputs.get(token)
                if entry is None or ref_checks[entry[0]] != "ok":
                    continue
                it = entry[0]
            elif it not in groups[kind]:
                continue
            ref, *alts = (rec.get("allele_string") or "").split("/")
            for alt in alts or [None]:
                observed = _allele_identity(rec, ref, alt) if alt is not None else None
                if kind == "region" and observed:
                    fields = entry[3].split()
                    expected = _allele_identity({"seq_region_name": fields[0], "start": int(fields[1])},
                                                fields[3], fields[4])
                    if observed != expected:
                        # VEP can shift an indel. Match it only after full justification.
                        if len(observed[2]) == len(observed[3]) or not identities[it].get("vrs_id"):
                            continue
                        c = edits[it].contig
                        if observed[0] != c.chrom:
                            continue
                        other = variants.Edit(c, observed[1]-1, observed[2], observed[3])
                        if variants.identify(other, sequences[c]).get("vrs_id") != identities[it]["vrs_id"]:
                            continue
                if kind == "region" and not observed:
                    continue
                row = _vep_row(rec, all_tx, ref, alt, len(alts) > 1,
                               sequences[edits[it].contig] if kind == "region" else None, identities.get(it))
                if kind != "region" and observed and rec.get("assembly_name") == assembly:
                    try:
                        c = chromosome(assembly, observed[0])
                        edit = variants.Edit(c, observed[1]-1, observed[2], observed[3])
                        if 0 <= edit.start <= edit.end <= c.length:
                            row.update(_identity_fields(variants.identify(edit, Sequence(c))))
                    except ToolInputError:
                        pass
                row.update(input=it, assembly=assembly, ref_check=ref_checks.get(it), annotation_status="annotated")
                rows_by_input[it].append(row)
    rows = [row for it in items for row in (rows_by_input[it] or [{
        "input": it, "assembly": assembly, "ref_check": ref_checks.get(it),
        "annotation_status": "local_miss" if worker and it in edits else "no_annotation", "transcripts": [],
    }])]
    for row in rows:
        # VEP does not identify its embedded gnomAD dataset in this response.
        row.update(reference_assembly=assembly, gnomad_dataset=None)
        if row["input"] in resolutions:
            row["input_resolution"] = resolutions[row["input"]]
        if "normalization_status" not in row:
            row.update(_identity_fields(identities.get(row["input"], {"status": "reference_unavailable"})))
    return rows


def _clinvar_term(query: str) -> str:
    s = query.strip()
    if RSID.match(s) or re.search(r":[cgnp]\.", s):
        return f'"{s}"'
    return s


CLINVAR_COLS = ["accession", "title", "genes", "variant_type", "germline_classification", "review_status",
                "conditions", "last_evaluated", "oncogenicity", "somatic_clinical_impact", "molecular_consequence",
                "protein_change", "grch38_location", "spdi", "dbsnp", "url"]
PUBMED_COLS = ["pmid", "title", "journal", "year", "first_author", "last_author", "n_authors", "doi", "url"]


def _clinvar_row(d: dict) -> dict:
    germ = d.get("germline_classification") or {}
    onc = d.get("oncogenicity_classification") or {}
    som = d.get("clinical_impact_classification") or {}
    vs = (d.get("variation_set") or [{}])[0]
    loc38 = next((l for l in vs.get("variation_loc", []) if l.get("assembly_name") == "GRCh38"), {})
    rs = next((f"rs{x['db_id']}" for x in vs.get("variation_xrefs", []) if x.get("db_source") == "dbSNP"), None)
    return {
        "accession": d.get("accession_version") or d.get("accession"),
        "title": d.get("title"),
        "genes": [g.get("symbol") for g in d.get("genes", [])],
        "variant_type": d.get("obj_type"),
        "germline_classification": germ.get("description") or None,
        "review_status": germ.get("review_status") or None,
        "conditions": [t.get("trait_name") for t in germ.get("trait_set", [])],
        "last_evaluated": (germ.get("last_evaluated") or "").split(" ")[0] or None,
        "oncogenicity": onc.get("description") or None,
        "somatic_clinical_impact": som.get("description") or None,
        "molecular_consequence": d.get("molecular_consequence_list"),
        "protein_change": d.get("protein_change") or None,
        "grch38_location": f"{loc38['chr']}:{loc38['start']}-{loc38['stop']}" if loc38 else None,
        "spdi": vs.get("canonical_spdi"),
        "dbsnp": rs,
        "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{d.get('uid')}/",
    }


@tool(
    "clinvar_search",
    "Search ClinVar with Entrez syntax for classifications, conditions and review status.",
    {
        "query": {"type": "string", "description": "rsID, HGVS, or Entrez ClinVar query."},
        "max": {"type": "integer", "description": "Maximum records (1-200, default 20)."},
        "format": FORMAT,
    },
    ["query"],
    "ClinVar search",
)
def clinvar_search(args):
    query = need(args, "query")
    n = int_arg(args, "max", 20, 1, 200)
    ds = selected("clinvar")
    term = re.fullmatch(r"([A-Z0-9][A-Z0-9.-]{0,30})(?:\[gene\])?", query, re.I | re.ASCII)
    if ds and term:
        count, rows = ds.lookup(term[1], n)
        return table(rows, args.get("format"), CLINVAR_COLS, query=query, total_matches=count)
    es = fetch(Request(ncbi("esearch.fcgi", db="clinvar", term=_clinvar_term(query), retmode="json", retmax=n),
                       "NCBI ClinVar", input_class="S3", ttl=86400))["esearchresult"]
    ids = es.get("idlist", [])
    rows = []
    if ids:
        summ = fetch(Request(ncbi("esummary.fcgi", db="clinvar", id=",".join(ids), retmode="json"), "NCBI ClinVar", input_class="S3"))
        res = summ.get("result", {})
        rows = [_clinvar_row(res[i]) for i in res.get("uids", []) if i in res]
    return table(rows, args.get("format"), CLINVAR_COLS, query=query, total_matches=int(es.get("count", 0)))


GNOMAD = "https://gnomad.broadinstitute.org/api"


def _gnomad_id(v: str) -> tuple[str | None, str | None]:
    if RSID.match(v.strip()):
        return None, v.strip().lower()
    p = parse_vcflike(v)
    if not p:
        raise ToolInputError("--variant must be chrom-pos-ref-alt (17-7674220-C-T) or an rsID")
    return f"{p[0]}-{p[1]}-{p[2]}-{p[3]}", None


@tool(
    "gnomad_variant",
    "gnomAD exome and genome allele counts, frequencies, coverage and filters.",
    {
        "variant": {"type": "string", "description": "chrom-pos-ref-alt or rsID."},
        "build": BUILD,
        "dataset": {"type": "string", "description": "Dataset alone selects its native assembly."},
    },
    ["variant"],
    "gnomAD variant frequency",
)
def gnomad_variant(args):
    assembly, ds = gnomad_selection(args.get("build"), args.get("dataset"))
    item = need(args, "variant")
    from .local import sites
    slices = sites.installed(ds)
    normalization = {}
    explicit_spdi = variants.SPDI.fullmatch(item)
    if explicit_spdi or parse_vcflike(item):
        edit = variants.parse_edit(item, assembly)
        reference = Sequence(edit.contig, online=bool(explicit_spdi) and not slices)
        identity = variants.identify(edit, reference)
        if explicit_spdi and slices and not CONFIG.restricted and identity["status"] in ("local_miss", "reference_unavailable"):
            reference = Sequence(edit.contig, online=True)
            identity = variants.identify(edit, reference)
        if identity["status"] in ("ref_mismatch", "no_change", "ambiguous_sequence"):
            raise ToolInputError("invalid allele for the selected reference: " + identity["status"])
        if identity.get("vrs_id"):
            item = variants.representative(identity, reference)
        elif explicit_spdi:
            if identity["status"] == "local_miss":
                raise LocalMiss()
            raise UpstreamError("reference context unavailable for the requested SPDI")
        normalization = _identity_fields(identity)
    vid, rsid = _gnomad_id(item)
    current().data_versions.update(reference_assembly=assembly, gnomad_dataset=ds)
    selection = {"dataset": ds, "reference_assembly": assembly, "gnomad_dataset": ds, **normalization}
    if slices:
        value = sites.lookup(slices, selection, vid, rsid, partial=CONFIG.restricted, with_sources=True)
        if value is not None:
            if value["found"] is None and set(value["coverage"].values()) == {"local_miss"}:
                raise LocalMiss("The selected gnomAD slices cannot establish this allele's frequency.",
                                coverage=value.get("coverage_details"))
            if rsid and value.get("found"):
                edit = variants.parse_edit(value["variant"], assembly)
                value.update(_identity_fields(variants.identify(edit, Sequence(edit.contig))))
            return value
        if CONFIG.restricted:
            raise LocalMiss("The selected gnomAD slices do not cover this allele or identifier.")
    sel = 'variantId: "%s"' % vid if vid else 'rsid: "%s"' % rsid
    pop = "ac an af homozygote_count filters faf95 { popmax popmax_population }"
    joint = "joint { ac an }" if ds.startswith("gnomad_r4") else ""
    query = "{ variant(%s, dataset: %s) { variant_id reference_genome rsids exome { %s } genome { %s } %s } }" % (sel, ds, pop, pop, joint)
    data = fetch(Request(GNOMAD, "gnomAD GraphQL", input_class="S2", audit_inputs=(need(args, "variant"),), body=json.dumps({"query": query}).encode()))
    if data.get("errors"):
        msg = "; ".join(e.get("message", "") for e in data["errors"])
        if all(e.get("message", "").lower().strip(" .") in ("variant not found", "variant not found in selected subset",
                                                            f"variant {vid or rsid} not found".lower())
               for e in data["errors"]):
            return {"variant": vid or rsid, **selection, "found": False, "message": msg}
        raise UpstreamError(f"gnomAD: {msg}")
    payload = data.get("data")
    if not isinstance(payload, dict) or "variant" not in payload:
        raise UpstreamError("gnomAD response omitted the requested variant field")
    v = payload["variant"]
    if v is None:
        return {"variant": vid or rsid, **selection, "found": False}
    if not isinstance(v, dict):
        raise UpstreamError("gnomAD returned an invalid variant record")
    if v.get("reference_genome") != assembly:
        raise UpstreamError(f"gnomAD returned an unconfirmed or different reference genome (expected {assembly})")
    if vid and v.get("variant_id") != vid:
        raise UpstreamError("gnomAD returned a different variant from the requested coordinates/alleles")
    if rsid and isinstance(v.get("variant_id"), str) and parse_vcflike(v["variant_id"]):
        returned = variants.parse_edit(v["variant_id"], assembly)
        selection.update(_identity_fields(variants.identify(returned, Sequence(returned.contig))))
    if joint:
        counts = v.get("joint") or {}
        ac, an = counts.get("ac"), counts.get("an")
        method = "gnomad_joint"
    else:
        groups = [v[k] for k in ("exome", "genome") if v.get(k)]
        ac = sum(g["ac"] for g in groups) if groups and all(g.get("ac") is not None for g in groups) else None
        an = sum(g["an"] for g in groups) if groups and all(g.get("an") is not None for g in groups) else None
        method = "sum_of_reported_strata"
    return {
        "variant": v.get("variant_id"),
        **selection,
        "found": True,
        "reference_genome": v.get("reference_genome"),
        "rsids": v.get("rsids"),
        "exome": v.get("exome"),
        "genome": v.get("genome"),
        "combined": {"ac": ac, "an": an, "af": (ac / an) if ac is not None and an else None, "method": method},
        "url": f"https://gnomad.broadinstitute.org/variant/{v.get('variant_id')}?dataset={ds}",
    }


@tool(
    "gnomad_constraint",
    "gnomAD gene constraint including pLI, LOEUF and missense Z.",
    {"gene": {"type": "string", "description": "Human gene symbol, e.g. TP53."}, "build": BUILD},
    ["gene"],
    "gnomAD gene constraint",
)
def gnomad_constraint(args):
    gene = need(args, "gene").upper()
    if not re.fullmatch(r"[A-Z0-9\-\.]+", gene):
        raise ToolInputError("invalid gene symbol")
    ref = assembly_name(args.get("build"))
    current().data_versions.update(reference_assembly=ref, gnomad_constraint_release=None)
    ds = selected("gnomad-constraint") if ref == "GRCh38" else None
    if ds:
        count, rows = ds.lookup(gene, 2)
        if count > 1:
            raise LocalMiss("Multiple canonical transcripts for this symbol in the selected constraint release.")
        current().data_versions["gnomad_constraint_release"] = ds.meta["release"]
        if rows:
            return {**rows[0], "gnomad_constraint_release": ds.meta["release"]}
        return {"gene": gene, "found": False, "reference_genome": ref, "gnomad_constraint_release": ds.meta["release"]}
    fields = "pli oe_lof oe_lof_lower oe_lof_upper oe_mis mis_z syn_z exp_lof obs_lof exp_mis obs_mis"
    query = '{ gene(gene_symbol: "%s", reference_genome: %s) { gene_id symbol reference_genome gnomad_constraint { %s } } }' % (gene, ref, fields)
    data = fetch(Request(GNOMAD, "gnomAD GraphQL", input_class=gene_class(gene), body=json.dumps({"query": query}).encode()))
    if data.get("errors"):
        messages = [e.get("message", "") for e in data["errors"]]
        if all(message.lower().strip(" .") in {"gene not found", f"gene {gene.lower()} not found"}
               for message in messages):
            raise NotFound(f"gnomAD: no gene matches {gene}")
        raise UpstreamError("gnomAD: " + "; ".join(messages))
    g = (data.get("data") or {}).get("gene") or {}
    c = g.get("gnomad_constraint") or {}
    if c and g.get("reference_genome") != ref:
        raise UpstreamError(f"gnomAD constraint record has an unconfirmed or different assembly (expected {ref})")
    return {
        "gene": g.get("symbol", gene),
        "found": bool(c),
        "ensembl_gene_id": g.get("gene_id"),
        "reference_genome": ref,
        "gnomad_constraint_release": None,
        "pLI": c.get("pli"),
        "LOEUF": c.get("oe_lof_upper"),
        "oe_lof": c.get("oe_lof"),
        "oe_lof_ci90": [c.get("oe_lof_lower"), c.get("oe_lof_upper")],
        "obs_lof": c.get("obs_lof"),
        "exp_lof": c.get("exp_lof"),
        "oe_mis": c.get("oe_mis"),
        "mis_z": c.get("mis_z"),
        "syn_z": c.get("syn_z"),
        "note": "Interpret constraint with its release, confidence interval and gene context.",
    }


# --------------------------------------------------------------- structure


@tool(
    "structure_search",
    "Experimental PDB structures by resolution and the AlphaFold model.",
    {
        "protein": {"type": "string", "description": "UniProt accession or gene symbol."},
        "max": {"type": "integer", "description": "Maximum PDB entries (1-50, default 10)."},
        "format": FORMAT,
    },
    ["protein"],
    "Structure search",
)
def structure_search(args):
    acc = resolve_uniprot(need(args, "protein", "accession", "gene"))
    n = int_arg(args, "max", 10, 1, 50)
    search = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": acc}},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": n},
                            "results_content_type": ["experimental"],
                            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]},
    }
    hits, af = fetch_many([
        Request("https://search.rcsb.org/rcsbsearch/v2/query", "RCSB PDB Search", input_class="S0", body=json.dumps(search).encode()),
        Request(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", "AlphaFold DB", input_class="S0"),
    ])
    ids = [h["identifier"] for h in (hits or {}).get("result_set", [])]
    rows = []
    if ids:
        if not all(isinstance(i, str) and re.fullmatch(r"(?:[0-9][A-Za-z0-9]{3}|pdb_[A-Za-z0-9]{8})", i) for i in ids):
            raise UpstreamError("RCSB returned an invalid entry identifier")
        gq = ("{ entries(entry_ids: %s) { rcsb_id struct { title } exptl { method } "
              "rcsb_entry_info { resolution_combined } rcsb_accession_info { initial_release_date } } }") % json.dumps(ids)
        det = fetch(Request("https://data.rcsb.org/graphql", "RCSB PDB Data", input_class="S0", body=json.dumps({"query": gq}).encode()))
        by_id = {e["rcsb_id"]: e for e in (det.get("data") or {}).get("entries") or []}
        for i in ids:
            e = by_id.get(i, {})
            res = (e.get("rcsb_entry_info") or {}).get("resolution_combined")
            rows.append({
                "pdb_id": i,
                "title": (e.get("struct") or {}).get("title"),
                "method": ";".join(x.get("method", "") for x in e.get("exptl") or []),
                "resolution_A": res[0] if res else None,
                "released": ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10] or None,
                "mmcif_url": f"https://files.rcsb.org/download/{i}.cif",
            })
    model = None
    if isinstance(af, list) and af:
        a = af[0]
        model = {"model_id": a.get("modelEntityId") or a.get("entryId"),
                 "mean_plddt": a.get("globalMetricValue"),
                 "version": a.get("latestVersion"),
                 "pdb_url": a.get("pdbUrl"), "cif_url": a.get("cifUrl"), "pae_url": a.get("paeDocUrl")}
    if (args.get("format") or "json") == "tsv":
        return to_tsv(rows, ["pdb_id", "method", "resolution_A", "released", "title", "mmcif_url"])
    return {"accession": acc, "pdb_total": (hits or {}).get("total_count", 0), "pdb": rows, "alphafold": model}


# ---------------------------------------------------------------- pathways


@tool(
    "pathways",
    "Reactome pathways for a human protein, with stable IDs.",
    {"protein": {"type": "string", "description": "UniProt accession or gene symbol."}, "format": FORMAT},
    ["protein"],
    "Reactome pathways",
)
def pathways(args):
    acc = resolve_uniprot(need(args, "protein", "accession", "gene"))
    ds = selected("reactome")
    if ds:
        _, rows = ds.lookup(acc, -1)
        rows.sort(key=lambda row: (row["name"], row["st_id"]))
        return table(rows, args.get("format"), ["st_id", "name", "in_disease", "inferred", "url"], accession=acc)
    data = try_fetch(Request(
        f"https://reactome.org/ContentService/data/mapping/UniProt/{acc}/pathways?species=9606", "Reactome", input_class="S0"), [])
    rows = sorted(
        ({"st_id": p.get("stId"), "name": p.get("displayName"), "in_disease": p.get("isInDisease"),
          "inferred": p.get("isInferred"), "url": f"https://reactome.org/content/detail/{p.get('stId')}"}
         for p in data),
        key=lambda r: r["name"] or "",
    )
    return table(rows, args.get("format"), ["st_id", "name", "in_disease", "inferred", "url"], accession=acc)


# ---------------------------------------------------------------- chemistry

PUBCHEM_PROPS = ("MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,InChIKey,IUPACName,"
                 "XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount")


@tool(
    "compound_lookup",
    "PubChem identity and molecular properties by name, CID, InChIKey or SMILES.",
    {
        "name": {"type": "string", "description": "Compound or drug name."},
        "cid": {"type": "integer", "description": "PubChem CID."},
        "inchikey": {"type": "string", "description": "Standard InChIKey."},
        "smiles": {"type": "string", "description": "SMILES string."},
    },
    [],
    "Compound lookup",
)
def compound_lookup(args):
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
    input_class = "S3"
    if args.get("cid"):
        cid = str(args["cid"]).strip()
        if not re.fullmatch(r"[1-9][0-9]{0,11}", cid):
            raise ToolInputError("--cid must be a positive integer of at most 12 digits")
        input_class = "S0"
        url = f"{base}/cid/{cid}/property/{PUBCHEM_PROPS}/JSON"
        body = None
    elif args.get("inchikey"):
        if re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", str(args["inchikey"]).strip()):
            input_class = "S0"
        url = f"{base}/inchikey/{path_quote(str(args['inchikey']).strip())}/property/{PUBCHEM_PROPS}/JSON"
        body = None
    elif args.get("smiles"):
        url = f"{base}/smiles/property/{PUBCHEM_PROPS}/JSON"
        body = None
        url = q(url, smiles=str(args["smiles"]).strip())
    elif args.get("name"):
        url = f"{base}/name/{path_quote(str(args['name']).strip())}/property/{PUBCHEM_PROPS}/JSON"
        body = None
    else:
        raise ToolInputError("give one of --name, --cid, --inchikey or --smiles")
    props = fetch(Request(url, "PubChem PUG REST", input_class=input_class, body=body)).get("PropertyTable", {}).get("Properties", [])
    if not props:
        raise NotFound("PubChem: no compound found")
    p = props[0]
    return {
        "cid": p.get("CID"),
        "iupac_name": p.get("IUPACName"),
        "formula": p.get("MolecularFormula"),
        "molecular_weight": float(p["MolecularWeight"]) if p.get("MolecularWeight") else None,
        "smiles": p.get("SMILES"),
        "connectivity_smiles": p.get("ConnectivitySMILES"),
        "inchikey": p.get("InChIKey"),
        "xlogp": p.get("XLogP"),
        "tpsa": p.get("TPSA"),
        "hbond_donors": p.get("HBondDonorCount"),
        "hbond_acceptors": p.get("HBondAcceptorCount"),
        "rotatable_bonds": p.get("RotatableBondCount"),
        "other_matches": [x.get("CID") for x in props[1:10]],
        "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{p.get('CID')}",
    }


# -------------------------------------------------------------- literature


@tool(
    "pubmed_search",
    "PubMed articles, authors and DOI using Entrez query syntax.",
    {
        "query": {"type": "string", "description": "PubMed query."},
        "max": {"type": "integer", "description": "Maximum records (1-200, default 10)."},
        "sort": {"type": "string", "enum": ["relevance", "pub_date"], "description": "Sort order (default relevance)."},
        "format": FORMAT,
    },
    ["query"],
    "PubMed search",
)
def pubmed_search(args):
    query = need(args, "query")
    n = int_arg(args, "max", 10, 1, 200)
    sort = args.get("sort") or "relevance"
    es = fetch(Request(ncbi("esearch.fcgi", db="pubmed", term=query, retmode="json", retmax=n, sort=sort),
                       "NCBI PubMed", input_class="S3", ttl=86400))["esearchresult"]
    ids = es.get("idlist", [])
    rows = []
    if ids:
        res = fetch(Request(ncbi("esummary.fcgi", db="pubmed", id=",".join(ids), retmode="json"), "NCBI PubMed", input_class="S3"))["result"]
        for i in ids:
            d = res.get(i)
            if not d:
                continue
            authors = [a.get("name") for a in d.get("authors", []) if a.get("authtype") == "Author"]
            doi = next((a.get("value") for a in d.get("articleids", []) if a.get("idtype") == "doi"), None)
            rows.append({
                "pmid": i,
                "title": d.get("title"),
                "journal": d.get("source"),
                "year": (d.get("pubdate") or "")[:4] or None,
                "first_author": authors[0] if authors else None,
                "last_author": authors[-1] if len(authors) > 1 else None,
                "n_authors": len(authors),
                "doi": doi,
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{i}/",
            })
    return table(rows, args.get("format"), PUBMED_COLS, query=query, total_matches=int(es.get("count", 0)))


NETWORK = {"type": "string", "description": "Installed Inciteful network."}
PAPER_ID = {"type": "string", "description": "OpenAlex ID, DOI, PMID or PMCID."}


def _network_arg(args):
    try:
        return literature.network_name(need(args, "network"))
    except ValueError as exc:
        raise ToolInputError(str(exc)) from exc


def _paper_arg(value):
    try:
        return literature.paper_key(value)
    except ValueError as exc:
        raise ToolInputError(str(exc)) from exc


@tool("literature_network", "Captured Inciteful rankings with method, filters and coverage.",
      {"network": NETWORK, "analysis": {"type": "string", "enum": list(literature.VIEWS),
       "description": "Default important (local PageRank). similar is the fast graph; network_similar uses the depth-2 graph."},
       "limit": {"type": "integer", "description": "Returned rows (1–100, default 10)."}},
      ["network"], "Inciteful network rankings", local_only=True)
def literature_network(args):
    analysis = args.get("analysis", "important")
    if analysis not in literature.VIEWS:
        raise ToolInputError("unsupported Inciteful analysis")
    return literature.ranking(_network_arg(args), analysis, int_arg(args, "limit", 10, 1, 100))


@tool("literature_paper", "Captured paper identifiers, version, retraction and citation count.",
      {"network": NETWORK, "paper": PAPER_ID}, ["network", "paper"], "Inciteful paper", local_only=True)
def literature_paper(args):
    return literature.paper(_network_arg(args), _paper_arg(need(args, "paper")))


@tool("literature_path", "Captured citation paths with directed citing and cited edges.",
      {"network": NETWORK, "from_paper": PAPER_ID, "to_paper": PAPER_ID},
      ["network", "from_paper", "to_paper"], "Inciteful citation paths", local_only=True)
def literature_path(args):
    return literature.connection(_network_arg(args), _paper_arg(need(args, "from_paper")), _paper_arg(need(args, "to_paper")))


@tool("literature_export", "Captured BibTeX or RIS entries in input order.",
      {"network": NETWORK, "papers": {"type": "string", "description": "One paper ID or a newline-separated list of IDs."},
       "format": {"type": "string", "enum": list(literature.MIME)}}, ["network", "papers"], "Export citations", local_only=True)
def literature_export(args):
    fmt = args.get("format", "bibtex")
    if fmt not in literature.MIME:
        raise ToolInputError("format must be bibtex or ris")
    ids = [_paper_arg(value) for value in need(args, "papers").splitlines() if value.strip()]
    if not 1 <= len(ids) <= 100:
        raise ToolInputError("supply 1–100 paper IDs")
    return Text(literature.citations(_network_arg(args), ids, fmt), literature.MIME[fmt])


# ---------------------------------------------------------------- spatial transcriptomics

SECTION = {"section": {"type": "string", "description": "Local Visium section ID."}, "build": BUILD}
GENE_FILTER = {"gene": {"type": "string", "description": "Panel feature ID or unique symbol."},
               "region": {"type": "string", "description": "Exact region ID."}}
PAGE = {"format": FORMAT, "limit": {"type": "integer", "minimum": 1, "maximum": 1000, "default": 100},
        "offset": {"type": "integer", "minimum": 0, "maximum": 10000000, "default": 0}}
POINTS = {**SECTION, **GENE_FILTER, **PAGE, "barcode": {"type": "string"},
          "coordinates": {"type": "string", "enum": ["native", "registered"], "default": "native"},
          "tissue": {"type": "string", "enum": ["in", "out", "all"], "default": "in"}}


def validate_local(tool, args):
    if args.keys() - tool.properties.keys() or not set(tool.required) <= args.keys():
        raise ToolInputError("expected the declared arguments for " + tool.name)
    for name, value in args.items():
        spec = tool.properties[name]
        if spec["type"] == "integer":
            if type(value) is not int or not spec["minimum"] <= value <= spec["maximum"]:
                raise ToolInputError(f"invalid --{name} range")
        elif spec["type"] == "array":
            if (not isinstance(value, list) or not spec["minItems"] <= len(value) <= spec["maxItems"]
                    or not all(isinstance(v, str) and v.strip() and v.isprintable() for v in value)
                    or len(set(value)) != len(value)):
                raise ToolInputError(f"invalid --{name} list")
        elif not isinstance(value, str) or not value.strip() or not value.isprintable():
            raise ToolInputError(f"invalid --{name} value")
        if "enum" in spec and value not in spec["enum"]:
            raise ToolInputError(f"unsupported --{name}")


def _spatial(name, desc, props, *extra):
    def query(args):
        from .spatial_tools import query as run
        return run(TOOLS[name], args)
    tool(name, desc, props, ["section", *extra], local_only=True)(query)


_spatial("spatial_qc", "Section geometry, mask, annotations, measured coverage, RNA QC and expression panel.", SECTION)
_spatial("spatial_spots", "Visium positions, per-spot QC and optional gene UMI and CP10K. Defaults to tissue.",
         {**POINTS, "bbox": {"type": "string", "description": "Inclusive xmin,ymin,xmax,ymax in the selected coordinate frame."}})
_spatial("spatial_neighbors", "First-ring Visium neighbors of a barcode. No bridging of missing positions.",
         POINTS, "barcode")
_spatial("spatial_expression", "Tissue or region RNA counts, coverage, detection and pooled CP10K for selected genes.",
         {**SECTION, **GENE_FILTER, **PAGE, "group": {"type": "string", "enum": ["tissue", "region"], "default": "tissue"}})
_spatial("spatial_autocorrelation", "Descriptive global Moran's I on log1p(CP10K) with binary Visium first-ring weights.",
         {**SECTION, **GENE_FILTER}, "gene")


# ---------------------------------------------------------------- bulk and single-cell RNA

STUDY = {"study": {"type": "string", "description": "Local RNA study ID."}, "build": BUILD}
RNA_ROWS = {**STUDY, **PAGE, "cell_type": {"type": "string"}, "offset": {**PAGE["offset"], "maximum": 2**53 - 1}}
DONOR = {"donor_id": {"type": "string"}, "condition": {"type": "string"}}
RNA_GENE = {"gene": {"type": "string", "description": "Feature ID or unique symbol."},
            "genes": {"type": "array", "items": {"type": "string"}, "minItems": 1, "maxItems": 256,
                      "uniqueItems": True, "description": "Feature IDs or unique symbols, returned in table order."}}


def _rna(name, desc, props):
    def query(args):
        from .rna_tools import query as run
        return run(TOOLS[name], args)
    tool(name, desc, props, ["study"], local_only=True)(query)


_rna("rna_qc", "Study QC, donor coverage, assay, comparison design and pathway background.", STUDY)
_rna("rna_expression", "Raw counts and CPM by donor, condition and cell type. Includes pseudobulk.",
     {**RNA_ROWS, **DONOR, **RNA_GENE})
_rna("scrna_cells", "Annotated barcodes, counts, detected genes, mitochondrial fraction and QC flags.",
     {**RNA_ROWS, **DONOR, "barcode": {"type": "string"}, "sample_id": {"type": "string"}})
_rna("scrna_composition", "Cell fractions and pseudobulk coverage per donor and condition, including missing types.",
     {**RNA_ROWS, **DONOR})
_rna("rna_differential", "Donor models, method sensitivity, donor omissions and cell-type interactions. Includes untested rows.",
     {**RNA_ROWS, **RNA_GENE, "comparison": {"type": "string"}, "omitted_donor": {"type": "string"},
      "analysis": {"type": "string", "enum": ["primary", "methods", "leave-one-out", "stability", "interactions"]},
      "engine": {"type": "string", "enum": ["permutation", "DESeq2", "edgeR"]}})
_rna("pathway_enrichment", "Directional ORA or preranked GSEA within cell types, or GSEA ranked by interaction effects.",
     {**RNA_ROWS, "method": {"type": "string", "enum": ["ora", "gsea", "interaction-gsea"]},
      "comparison": {"type": "string"},
      "pathway": {"type": "string"}, "direction": {"type": "string", "enum": ["up", "down"]}})
