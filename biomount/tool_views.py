"""MCP result contracts and opt-in, bounded previews of the same evidence."""

from collections import Counter


def object_schema(**fields):
    return {"type": "object", "properties": fields}


def array_of(item):
    return {"type": "array", "items": item}


NULLABLE_STRING = {"type": ["string", "null"]}
NULLABLE_NUMBER = {"type": ["number", "null"]}
NULLABLE_BOOL = {"type": ["boolean", "null"]}
NULLABLE_OBJECT = {"type": ["object", "null"]}
INTEGER = {"type": "integer"}
STRING = {"type": "string"}
PROVENANCE = object_schema(
    backend=NULLABLE_STRING, server=STRING, sources=array_of({"type": "object"}), data_versions={"type": "object"}
)
TEXT = {**object_schema(text=STRING, mime_type=STRING, provenance=PROVENANCE), "required": ["text", "mime_type"]}
TEXT_ONLY = {"protein_sequence", "region_sequence", "literature_export"}

# Fields retained in previews also describe the corresponding fields in a full result.
SUMMARY_FIELDS = {
    "gene_lookup": object_schema(
        symbol=NULLABLE_STRING,
        name=NULLABLE_STRING,
        hgnc_id=NULLABLE_STRING,
        ensembl_gene_id=NULLABLE_STRING,
        canonical_transcript=NULLABLE_STRING,
        components=NULLABLE_OBJECT,
    ),
    "protein_lookup": object_schema(
        accession=NULLABLE_STRING,
        protein_name=NULLABLE_STRING,
        gene=NULLABLE_STRING,
        length=NULLABLE_NUMBER,
        components=NULLABLE_OBJECT,
    ),
    "gnomad_variant": object_schema(
        variant=NULLABLE_STRING,
        reference_assembly=NULLABLE_STRING,
        dataset=NULLABLE_STRING,
        found=NULLABLE_BOOL,
        coverage=NULLABLE_OBJECT,
        combined=NULLABLE_OBJECT,
    ),
    "gnomad_constraint": object_schema(
        gene=NULLABLE_STRING,
        found=NULLABLE_BOOL,
        reference_genome=NULLABLE_STRING,
        gnomad_constraint_release=NULLABLE_STRING,
        pLI=NULLABLE_NUMBER,
        LOEUF=NULLABLE_NUMBER,
        mis_z=NULLABLE_NUMBER,
    ),
    "compound_lookup": object_schema(
        cid=NULLABLE_NUMBER, formula=NULLABLE_STRING, molecular_weight=NULLABLE_NUMBER, inchikey=NULLABLE_STRING
    ),
    "structure_search": object_schema(accession=NULLABLE_STRING, pdb_total=INTEGER),
    "gene_search": object_schema(query=NULLABLE_STRING, count=INTEGER),
    "variant_normalize": object_schema(assembly=STRING, count=INTEGER),
    "variant_annotate": object_schema(count=INTEGER),
    "clinvar_search": object_schema(count=INTEGER, total_matches=INTEGER),
    "pathways": object_schema(accession=NULLABLE_STRING, count=INTEGER),
    "pubmed_search": object_schema(count=INTEGER, total_matches=INTEGER),
    "literature_network": object_schema(network=STRING, analysis=STRING, returned_count=INTEGER),
    "literature_paper": object_schema(network=STRING, metadata_resolved=NULLABLE_BOOL, gaps=NULLABLE_OBJECT),
    "literature_path": object_schema(network=STRING, from_paper=STRING, to_paper=STRING),
}
ROW_FIELDS = {
    "gene_search": (
        "results",
        object_schema(symbol=NULLABLE_STRING, name=NULLABLE_STRING, ensembl_gene_id=NULLABLE_STRING),
    ),
    "variant_normalize": (
        "results",
        object_schema(input=STRING, status=STRING, vrs_id=NULLABLE_STRING, spdi=NULLABLE_STRING),
    ),
    "variant_annotate": (
        "results",
        object_schema(
            input=STRING,
            annotation_status=STRING,
            ref_check=NULLABLE_STRING,
            reference_assembly=NULLABLE_STRING,
            normalization_status=NULLABLE_STRING,
            vrs_id=NULLABLE_STRING,
            most_severe_consequence=NULLABLE_STRING,
        ),
    ),
    "clinvar_search": (
        "results",
        object_schema(
            accession=NULLABLE_STRING, germline_classification=NULLABLE_STRING, review_status=NULLABLE_STRING
        ),
    ),
    "pathways": ("results", object_schema(st_id=NULLABLE_STRING, name=NULLABLE_STRING, in_disease=NULLABLE_BOOL)),
    "pubmed_search": (
        "results",
        object_schema(pmid={"type": ["string", "integer"]}, title=NULLABLE_STRING, year=NULLABLE_STRING),
    ),
    "structure_search": (
        "pdb",
        object_schema(pdb_id=NULLABLE_STRING, method=NULLABLE_STRING, resolution_A=NULLABLE_NUMBER),
    ),
    "literature_network": (
        "rows",
        object_schema(
            rank=INTEGER,
            paper_id=NULLABLE_STRING,
            title=NULLABLE_STRING,
            score=NULLABLE_NUMBER,
            similarity=NULLABLE_NUMBER,
            bibliographic_metadata=NULLABLE_OBJECT,
        ),
    ),
    "literature_path": ("paths", array_of(STRING)),
}
PAPER = object_schema(
    openalex_id=NULLABLE_STRING,
    title=NULLABLE_STRING,
    doi=NULLABLE_STRING,
    is_retracted=NULLABLE_BOOL,
    version=NULLABLE_STRING,
)
TRANSCRIPT = object_schema(
    transcript_id=NULLABLE_STRING,
    gene_symbol=NULLABLE_STRING,
    mane_select=NULLABLE_STRING,
    canonical=NULLABLE_BOOL,
    impact=NULLABLE_STRING,
    consequence={"type": ["array", "null"], "items": NULLABLE_STRING},
    hgvsc=NULLABLE_STRING,
    hgvsp=NULLABLE_STRING,
)
STRATUM = {
    "type": ["object", "null"],
    "properties": {"ac": NULLABLE_NUMBER, "an": NULLABLE_NUMBER, "af": NULLABLE_NUMBER},
}
FULL_FIELDS = {
    "gene_lookup": object_schema(
        location=NULLABLE_OBJECT,
        mane=array_of(
            object_schema(type=NULLABLE_STRING, ensembl_transcript=NULLABLE_STRING, refseq_transcript=NULLABLE_STRING)
        ),
        aliases=array_of(NULLABLE_STRING),
        uniprot_swissprot=array_of(NULLABLE_STRING),
        summary=NULLABLE_STRING,
    ),
    "protein_lookup": object_schema(function=NULLABLE_STRING, mass_da=NULLABLE_NUMBER, url=NULLABLE_STRING),
    "gnomad_variant": object_schema(
        exome=STRATUM,
        genome=STRATUM,
        normalization_status=NULLABLE_STRING,
        spdi=NULLABLE_STRING,
        vrs_id=NULLABLE_STRING,
    ),
    "variant_normalize": object_schema(alleles=NULLABLE_OBJECT),
    "structure_search": object_schema(alphafold=NULLABLE_OBJECT),
    "literature_path": object_schema(
        edges=array_of(object_schema(citing=STRING, cited=STRING)), upstream=NULLABLE_OBJECT
    ),
    "literature_network": object_schema(scope=STRING, upstream=NULLABLE_OBJECT),
    "compound_lookup": object_schema(smiles=NULLABLE_STRING, iupac_name=NULLABLE_STRING, url=NULLABLE_STRING),
}
PREVIEW_LIMIT = 3


def output_schema(name, supports_tsv):
    if name in TEXT_ONLY:
        return TEXT
    fields = dict(SUMMARY_FIELDS[name]["properties"])
    required = [next(iter(fields)), "provenance"]
    if name in FULL_FIELDS:
        fields.update(FULL_FIELDS[name]["properties"])
    if name in ROW_FIELDS:
        key, row = ROW_FIELDS[name]
        if name == "variant_annotate":
            row = object_schema(
                **row["properties"],
                transcripts=array_of(TRANSCRIPT),
                assembly=NULLABLE_STRING,
                spdi=NULLABLE_STRING,
                gnomad_exomes_af=NULLABLE_NUMBER,
                gnomad_genomes_af=NULLABLE_NUMBER,
            )
        fields[key] = array_of(row)
        required.append(key)
    if name == "literature_paper":
        fields["paper"] = PAPER
    fields["provenance"] = PROVENANCE
    full = {"properties": fields, "required": required}
    card = object_schema(
        view={"const": "compact"},
        summary={"type": "object"},
        backend=NULLABLE_STRING,
        next_steps=array_of(
            object_schema(tool=STRING, uri=STRING, reuse_arguments={"type": "boolean"}, arguments={"type": "object"})
        ),
    )
    card["required"] = ["view", "summary", "backend", "next_steps"]
    return {"type": "object", "oneOf": [full, card] + ([TEXT] if supports_tsv else [])}


def _select(value, fields):
    return {key: value[key] for key in fields["properties"] if key in value}


def compact(name, value, provenance, project):
    summary = _select(value, SUMMARY_FIELDS[name])
    steps = [{"tool": name, "reuse_arguments": True, "arguments": {"view": "full"}}]
    if name in ROW_FIELDS:
        key, fields = ROW_FIELDS[name]
        rows = value[key]
        sample = rows[:PREVIEW_LIMIT]
        summary[key] = [_select(row, fields) for row in sample] if "properties" in fields else sample
        summary["omitted"] = len(rows) - len(sample)
        if name in ("variant_annotate", "variant_normalize"):
            field = "annotation_status" if name == "variant_annotate" else "status"
            summary["status_counts"] = dict(Counter(row.get(field) or "unavailable" for row in rows))
        if name == "variant_annotate":
            for preview, row in zip(summary[key], sample):
                if row.get("transcripts"):
                    preview["transcript"] = _select(row["transcripts"][0], TRANSCRIPT)
        if name == "gene_search" and sample and sample[0].get("symbol"):
            steps.append({"tool": "gene_lookup", "arguments": {"gene": sample[0]["symbol"]}})
        if name == "literature_network" and sample:
            steps.append(
                {
                    "tool": "literature_paper",
                    "arguments": {"network": value["network"], "paper": sample[0]["paper_id"]},
                }
            )
    if name == "literature_paper":
        summary["paper"] = _select(value["paper"], PAPER)
    if name == "gnomad_variant":
        for stratum in ("exome", "genome"):
            if stratum in value:
                summary[stratum] = _select(value[stratum], STRATUM) if value[stratum] else value[stratum]
    if name == "gene_lookup":
        from .config import CONFIG
        from .local import catalog

        symbol = value.get("symbol")
        if project and symbol in project.genes:
            steps.append({"uri": project.prefix + "gene/" + symbol + "/record.json"})
        elif not project and symbol:
            path = catalog.current_catalog()
            listed = catalog.contains(path, symbol) if path else symbol in CONFIG.genes
            if listed:
                steps.append({"uri": "bio://gene/" + symbol + "/record.json"})
    return {"view": "compact", "summary": summary, "backend": provenance["backend"], "next_steps": steps}
