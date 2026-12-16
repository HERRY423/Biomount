"""MCP schemas, shared request helpers and lazy entry points for query handlers.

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


# The registry owns the public entry points. Import implementations at call
# time so CLI help and tools/list need neither the adapters nor their state.
# Queries use this module's live fetch functions, including offline overrides.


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


def resolve_uniprot(value: str) -> str:
    """UniProt accession for an accession or a human gene symbol (reviewed entry)."""
    from .molecule_queries import resolve_uniprot as run
    return run(value)


# ------------------------------------------------------------------- genes

MYGENE_FIELDS = (
    "symbol,name,alias,type_of_gene,entrezgene,HGNC,MIM,ensembl.gene,"
    "uniprot.Swiss-Prot,summary,genomic_pos,map_location"
)


def gene_record(gene: str, build: str | None = None) -> dict:
    from .gene_queries import gene_record as run
    return run(gene, build)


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
    from .gene_queries import gene_search as run
    return run(args)


# ---------------------------------------------------------------- proteins


@tool(
    "protein_lookup",
    "Reviewed UniProt protein identity, function, domains and cross-references.",
    {"protein": {"type": "string", "description": "UniProt accession or gene symbol."}},
    ["protein"],
    "Protein lookup",
)
def protein_lookup(args):
    from .molecule_queries import protein_lookup as run
    return run(args)


@tool(
    "protein_sequence",
    "UniProt FASTA by accession, isoform or human gene symbol.",
    {"protein": {"type": "string", "description": "UniProt accession or gene symbol."}},
    ["protein"],
    "Protein sequence",
)
def protein_sequence(args):
    from .molecule_queries import protein_sequence as run
    return run(args)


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
    from .variant_queries import region_sequence as run
    return run(args)


# --------------------------------------------------------------- variants

RSID = re.compile(r"^rs\d+$", re.I)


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
    from .variant_queries import variant_normalize as run
    return run(args)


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
    from .variant_queries import variant_annotate as run
    return run(args)


CLINVAR_COLS = ["accession", "title", "genes", "variant_type", "germline_classification", "review_status",
                "conditions", "last_evaluated", "oncogenicity", "somatic_clinical_impact", "molecular_consequence",
                "protein_change", "grch38_location", "spdi", "dbsnp", "url"]
PUBMED_COLS = ["pmid", "title", "journal", "year", "first_author", "last_author", "n_authors", "doi", "url"]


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
    from .clinical_queries import clinvar_search as run
    return run(args)


GNOMAD = "https://gnomad.broadinstitute.org/api"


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
    from .clinical_queries import gnomad_variant as run
    return run(args)


@tool(
    "gnomad_constraint",
    "gnomAD gene constraint including pLI, LOEUF and missense Z.",
    {"gene": {"type": "string", "description": "Human gene symbol, e.g. TP53."}, "build": BUILD},
    ["gene"],
    "gnomAD gene constraint",
)
def gnomad_constraint(args):
    from .clinical_queries import gnomad_constraint as run
    return run(args)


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
    from .molecule_queries import structure_search as run
    return run(args)


# ---------------------------------------------------------------- pathways


@tool(
    "pathways",
    "Reactome pathways for a human protein, with stable IDs.",
    {"protein": {"type": "string", "description": "UniProt accession or gene symbol."}, "format": FORMAT},
    ["protein"],
    "Reactome pathways",
)
def pathways(args):
    from .molecule_queries import pathways as run
    return run(args)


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
    from .molecule_queries import compound_lookup as run
    return run(args)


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
    from .literature_queries import pubmed_search as run
    return run(args)


NETWORK = {"type": "string", "description": "Installed Inciteful network."}
PAPER_ID = {"type": "string", "description": "OpenAlex ID, DOI, PMID or PMCID."}


@tool("literature_network", "Captured Inciteful rankings with method, filters and coverage.",
      {"network": NETWORK, "analysis": {"type": "string", "enum": list(literature.VIEWS),
       "description": "Default important (local PageRank). similar is the fast graph; network_similar uses the depth-2 graph."},
       "limit": {"type": "integer", "description": "Returned rows (1–100, default 10)."}},
      ["network"], "Inciteful network rankings", local_only=True)
def literature_network(args):
    from .literature_queries import literature_network as run
    return run(args)


@tool("literature_paper", "Captured paper identifiers, version, retraction and citation count.",
      {"network": NETWORK, "paper": PAPER_ID}, ["network", "paper"], "Inciteful paper", local_only=True)
def literature_paper(args):
    from .literature_queries import literature_paper as run
    return run(args)


@tool("literature_path", "Captured citation paths with directed citing and cited edges.",
      {"network": NETWORK, "from_paper": PAPER_ID, "to_paper": PAPER_ID},
      ["network", "from_paper", "to_paper"], "Inciteful citation paths", local_only=True)
def literature_path(args):
    from .literature_queries import literature_path as run
    return run(args)


@tool("literature_export", "Captured BibTeX or RIS entries in input order.",
      {"network": NETWORK, "papers": {"type": "string", "description": "One paper ID or a newline-separated list of IDs."},
       "format": {"type": "string", "enum": list(literature.MIME)}}, ["network", "papers"], "Export citations", local_only=True)
def literature_export(args):
    from .literature_queries import literature_export as run
    return run(args)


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


# Compatibility for direct users of the former private helpers. Only these
# source-controlled names resolve, and listing tools loads no query handlers.
_QUERY_HELPERS = {
    "_mygene_query": "gene_queries",
    "_local_protein": "molecule_queries",
    "_texts": "molecule_queries",
    "_split_variants": "variant_queries",
    "_complement": "variant_queries",
    "_allele_identity": "variant_queries",
    "_vep_evidence": "variant_queries",
    "_vep_row": "variant_queries",
    "_variant_result": "variant_queries",
    "_vep_rows": "variant_queries",
    "_clinvar_term": "clinical_queries",
    "_clinvar_row": "clinical_queries",
    "_gnomad_id": "clinical_queries",
    "_network_arg": "literature_queries",
    "_paper_arg": "literature_queries",
}


def __getattr__(name):
    from importlib import import_module
    if name not in _QUERY_HELPERS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    return getattr(import_module("." + _QUERY_HELPERS[name], __package__), name)


def __dir__():
    return sorted(set(globals()) | _QUERY_HELPERS.keys())
