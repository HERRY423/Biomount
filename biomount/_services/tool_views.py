"""MCP result contracts and opt-in, bounded previews of the same evidence."""

from collections import Counter


def object_schema(**fields):
    return {"type": "object", "properties": fields}


def array_of(item):
    return {"type": "array", "items": item}


def read_only_hints(*, open_world=False, idempotent=True):
    # Hints describe the operation, not cache freshness or access permissions.
    return {"readOnlyHint": True, "destructiveHint": False,
            "idempotentHint": idempotent, "openWorldHint": open_world}


def record_schema(*, optional=(), **fields):
    """Require a stable core of fields while allowing additive metadata."""
    return {**object_schema(**fields), "required": [key for key in fields if key not in optional]}


def workspace_tool(name, description, properties, output, *, required=(), idempotent=True):
    return {
        "name": name, "description": description,
        "inputSchema": {**object_schema(**properties), "additionalProperties": False,
                        **({"required": list(required)} if required else {})},
        "outputSchema": output,
        "annotations": read_only_hints(idempotent=idempotent),
    }


NULLABLE_STRING = {"type": ["string", "null"]}
NULLABLE_NUMBER = {"type": ["number", "null"]}
NULLABLE_BOOL = {"type": ["boolean", "null"]}
NULLABLE_OBJECT = {"type": ["object", "null"]}
INTEGER = {"type": "integer"}
STRING = {"type": "string"}
TEXT = {**object_schema(text=STRING, mime_type=STRING), "required": ["text", "mime_type"]}
TEXT_ONLY = {"protein_sequence", "region_sequence", "literature_export"}

# Fields retained in previews also describe the corresponding fields in a full result.
SUMMARY_FIELDS = {
    "gene_lookup": object_schema(
        symbol=NULLABLE_STRING,
        name=NULLABLE_STRING,
        hgnc_id=NULLABLE_STRING,
        entrez_id={"type": ["integer", "string", "null"]},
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
    "rna_qc": object_schema(study=STRING, assay=STRING, qc=NULLABLE_OBJECT, design=NULLABLE_OBJECT),
    **{k: object_schema(study=STRING, count=INTEGER, total_matches=INTEGER, next_offset=NULLABLE_NUMBER)
       for k in ("rna_expression", "scrna_cells", "scrna_composition", "rna_differential", "pathway_enrichment")},
    "spatial_qc": object_schema(section=STRING, total_spots=INTEGER, tissue_spots=INTEGER, spot_table_available=NULLABLE_BOOL),
    "spatial_autocorrelation": object_schema(section=STRING, feature_id=STRING, moran_i=NULLABLE_NUMBER,
                                             status=STRING, n=INTEGER, edges=INTEGER, isolates=INTEGER),
    **{k: object_schema(section=STRING, count=INTEGER, total_matches=INTEGER, next_offset=NULLABLE_NUMBER)
       for k in ("spatial_spots", "spatial_neighbors", "spatial_expression")},
}
ROW_FIELDS = {
    "rna_expression": ("results", object_schema(feature_id=STRING, symbol=STRING, donor_id=STRING, condition=STRING,
                                                cell_type=STRING, raw_count=NULLABLE_NUMBER, cpm=NULLABLE_NUMBER, status=STRING)),
    "scrna_cells": ("results", object_schema(barcode=STRING, sample_id=STRING, cell_type=STRING, status=STRING,
                                            total_counts=INTEGER, detected_genes=INTEGER, mt_fraction=NULLABLE_NUMBER)),
    "scrna_composition": ("results", object_schema(donor_id=STRING, condition=STRING, cell_type=STRING, status=STRING,
                                                  retained_units=INTEGER, cell_fraction=NULLABLE_NUMBER)),
    "rna_differential": ("results", object_schema(feature_id=STRING, symbol=STRING, cell_type=STRING, status=STRING,
                                                 comparison=STRING, other_cell_type=STRING, engine=STRING, omitted_donor=STRING,
                                                 delta_delta_log2_cpm=NULLABLE_NUMBER, effect=NULLABLE_NUMBER,
                                                 primary_q=NULLABLE_NUMBER, passes=NULLABLE_NUMBER, tested=INTEGER,
                                                 delta_log2_cpm=NULLABLE_NUMBER, log2_fold_change=NULLABLE_NUMBER,
                                                 statistic=NULLABLE_NUMBER, p_value=NULLABLE_NUMBER, q_value=NULLABLE_NUMBER)),
    "pathway_enrichment": ("results", object_schema(pathway=STRING, cell_type=STRING, direction=NULLABLE_STRING, status=STRING,
                                                   comparison=STRING, other_cell_type=STRING,
                                                   es=NULLABLE_NUMBER, nes=NULLABLE_NUMBER, leading_edge=NULLABLE_STRING,
                                                   hits=INTEGER, universe_size=INTEGER, q_value=NULLABLE_NUMBER)),
    **{k: ("results", object_schema(barcode=STRING, region_id=NULLABLE_STRING, x={"type": "number"}, y={"type": "number"},
                                   distance_px=NULLABLE_NUMBER, distance=NULLABLE_NUMBER,
                                   umi=NULLABLE_NUMBER, feature_id=STRING, gene_umi=NULLABLE_NUMBER, cp10k=NULLABLE_NUMBER))
       for k in ("spatial_spots", "spatial_neighbors")},
    "spatial_expression": ("results", object_schema(feature_id=STRING, symbol=STRING, region_id=NULLABLE_STRING,
                                                  measured=INTEGER, missing=INTEGER, gene_umi=NULLABLE_NUMBER,
                                                  pooled_cp10k=NULLABLE_NUMBER)),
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
PREVIEW_LIMIT = 3


def output_schema(name, supports_tsv):
    if name in TEXT_ONLY:
        return TEXT
    fields = dict(SUMMARY_FIELDS[name]["properties"])
    required = [next(iter(fields)), "provenance"]
    if name in ROW_FIELDS:
        key, row = ROW_FIELDS[name]
        if name == "variant_annotate":
            row = object_schema(**row["properties"], transcripts=array_of(TRANSCRIPT))
        fields[key] = array_of(row)
        required.append(key)
    if name == "literature_paper":
        fields["paper"] = PAPER
    fields.update(provenance={"type": "object"}, view={"const": "compact"})
    alternatives = [
        {"required": required},
        {"properties": {"summary": {"type": "object"}, "next_steps": {"type": "array"}},
         "required": ["view", "summary", "backend", "next_steps"]},
    ]
    if supports_tsv:
        fields.update(TEXT["properties"])
        alternatives.append({"required": TEXT["required"]})
    return {**object_schema(**fields), "oneOf": alternatives}


def vep_flag(value):
    return value not in (None, False, "", ".", "-") and str(value).lower() not in {"0", "no", "false"}


def transcript_rank(tx):
    # A stable ID resolves ties within a clinical tier regardless of source ordering.
    impacts = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
    return (not vep_flag(tx.get("mane_select")), not vep_flag(tx.get("canonical")),
            impacts.get(str(tx.get("impact")).upper(), 4), tx.get("transcript_id") or "~",
            tx.get("hgvsc") or "", tx.get("hgvsp") or "")


def _select(value, fields):
    return {key: value[key] for key in fields["properties"] if key in value}


def compact(name, value, provenance, project):
    summary = _select(value, SUMMARY_FIELDS[name])
    steps = [{"tool": name, "reuse_arguments": True, "arguments": {"view": "full"}}]
    if name in ("rna_differential", "pathway_enrichment"):
        summary["contrast"] = {k: value["design"][k] for k in ("numerator", "denominator", "paired", "scope")}
        summary["contrast"]["engine"] = value["design"].get("engine", "permutation")
        if name == "pathway_enrichment":
            summary["method"] = value["method"]
        elif "analysis" in value:
            summary["analysis"] = value["analysis"]
    if name == "rna_qc" and project and value["study"] in project.transcriptomes:
        steps.append({"uri": project.prefix + "transcriptome/" + value["study"] + "/summary.md"})
    if name == "spatial_qc":
        expr = value.get("expression") or {}
        summary.update(tissue_qc=expr.get("tissue_qc"), panel_size=len(expr.get("features", [])))
        if project and value["section"] in project.spatial and value["spot_table_available"]:
            steps.append({"uri": project.prefix + "spatial/" + value["section"] + "/summary.md"})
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
                    preview["transcript"] = _select(min(row["transcripts"], key=transcript_rank), TRANSCRIPT)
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
        if value.get("coverage_details"):
            summary["coverage_details"] = {k: {field: row[field] for field in ("status", "min_an", "minimum_observed_an") if field in row}
                                          for k, row in value["coverage_details"].items()}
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
