"""Map comparison items to the original frozen fields for reading and workflow extraction."""

from .discovery import at
from .drift_records import stable_id
from .drift_schema import RNA_FIELDS

SPATIAL_FIELDS = {"geometry_sha256": "geometry", "pixel_bounds_xy": "geometry", "tissue_mask_sha256": "tissue_mask",
                  "barcodes_sha256": "barcodes", "pipeline_version": "pipeline", "scale": "scale", "frame": "frame",
                  "reference": "reference", "regions": "regions", "total_spots": "total_spots", "tissue_spots": "tissue_spots",
                  "expression": "expression", "regional_expression": "regional_expression",
                  **{k: k for k in ("registration", "mask_version", "region_version", "image_version", "neighborhood")}}
CLINVAR_COLUMNS = {"clinvar.review_status": "stars", "clinvar.classification": "clnsig_class",
                   "clinvar.submitters": "submitters", "clinvar.last_evaluated": "last_evaluated",
                   "clinvar.variation_id": "variation_id"}
TRANSCRIPT_COLUMNS = {"vep." + k: k for k in ("sift", "polyphen", "hgvsc", "hgvsp")}
TRANSCRIPT_COLUMNS["vep.transcript_version"] = "transcript_id"
ROW_COLUMNS = {**CLINVAR_COLUMNS, **TRANSCRIPT_COLUMNS, "literature.retraction": "is_retracted"}
ROW_PREFIXES = ("/clinvar_variants/rows/", "/results/0/transcripts/", "/papers/")


def row_selection(item, side, record):
    """Resolve the exact column of a verified row. Never carry offsets across releases."""
    ref = item[side + "_ref"]
    pointer = ref.get("pointer", "")
    evidence = item["evidence"]
    if "source_sha256" in ref or not pointer.startswith(ROW_PREFIXES):
        raise ValueError("missing inline evidence row")
    row = at(record, pointer)
    column = ROW_COLUMNS[evidence]
    if not isinstance(row, dict) or column not in row:
        raise ValueError("missing column in the referenced row")
    if evidence in CLINVAR_COLUMNS:
        vid = item.get("variation_id")
        if side == "current":
            vid = item.get("current_variation_id", vid)
        if row.get("variation_id") is None or (vid is not None and row["variation_id"] != vid):
            raise ValueError("ClinVar row identity differs from the comparison")
        identity = tuple(row.get(k) for k in ("variation_id", "assembly", "allele_id", "vrs_id"))
    elif evidence in TRANSCRIPT_COLUMNS:
        identity = stable_id(row.get("transcript_id"))
        if not identity or identity != item.get("transcript", identity):
            raise ValueError("transcript identity differs from the comparison")
    else:
        # The comparison resolves PMID, OpenAlex and DOI aliases in priority order.
        from .local.literature import paper_key
        ids = [paper_key(str(row[k])) for k in ("pmid", "openalex_id", "doi") if row.get(k)]
        if not ids or (side == "current" and item.get("paper", ids[0]) != ids[0]):
            raise ValueError("paper identity differs from the comparison")
        identity = None
    value = row[column]
    masked = ref["record"].startswith("sha256:") and evidence in ("clinvar.variation_id", "vep.transcript_version")
    if not masked and value != item["from" if side == "baseline" else "to"]:
        raise ValueError("row value differs from the comparison")
    return identity, pointer + "/" + column, value


# Only project a pointer for a field whose value is actually stored there.
# Derived values (e.g. a MANE set or a proof of absence) keep a record reference.
DIRECT = {
    **{"rna." + k: "/" + k for k in RNA_FIELDS},
    "gene.symbol": "/gene/symbol",
    "clinvar.gene_counts": "/clinvar_counts",
    "vep.consequence": "/results/0/most_severe_consequence",
    "constraint.transcript_version": "/gnomad_constraint/transcript",
    **{"constraint." + k: "/gnomad_constraint/" + k for k in ("LOEUF", "pLI", "mis_z")},
    **{"spatial." + name: "/" + key for key, name in SPATIAL_FIELDS.items() if key != "pixel_bounds_xy"},
    "spatial.region_vocabulary": "/regions/vocabulary",
}


def field_pointer(item, side, record):
    """Return a verified RFC 6901 field pointer, or None for an indirect observation."""
    ref = item[side + "_ref"]
    evidence = item["evidence"]
    value = item["from" if side == "baseline" else "to"]
    if not ref or "source_sha256" in ref or value is None:
        return None
    if evidence in ROW_COLUMNS and ref.get("pointer"):
        if item["status"] == "NOT_COMPARABLE" and evidence == "clinvar.classification":
            # Incomparable classifications may be original text, not a category.
            return None
        return row_selection(item, side, record)[1]
    pointer = DIRECT.get(evidence)
    if evidence == "gnomad.af" and item.get("stratum") in ("exome", "genome", "joint") and value != "absent":
        stratum = "combined" if item["stratum"] == "joint" else item["stratum"]
        pointer = f"/population_frequency/{stratum}/af"
    if not pointer:
        return None
    try:
        actual = at(record, pointer)
    except ValueError:
        # Older snapshots may only contain an archived extract.
        return None
    if actual == value or (evidence.startswith(("spatial.", "rna.")) and ref["record"].startswith("sha256:") and value == "recorded"):
        return pointer
    return None
