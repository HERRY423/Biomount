"""The public v1 drift rules and project-level evaluation settings."""

import math
import re

VERSION = "drift-rules@1"
RNA_FIELDS = {"assay": "identity", "reference": "identity", "pipeline_version": "version", "cell_types": "annotation",
              "mapping": "annotation", "qc": "count", "expression": "expression", "design": "identity",
              "differential": "expression", "gene_sets": "membership", "background": "membership",
              "selection": "annotation", "enrichment": "enrichment", "gsea": "enrichment",
              "derivation": "annotation", "sensitivity": "expression",
              "interactions": "expression", "interaction_gsea": "enrichment"}

# Rule ID -> evidence axis, source, and default materiality when the rule matches.
RULES = {
    **{"rna." + k: (axis, "rna-studies", True) for k, axis in RNA_FIELDS.items()},
    **{"spatial." + name: (axis, "spatial-references", True) for name, axis in (
        ("reference", "identity"), ("frame", "identity"), ("pipeline", "version"), ("barcodes", "membership"),
        ("geometry", "geometry"), ("scale", "geometry"), ("tissue_mask", "membership"),
        ("registration", "geometry"), ("neighborhood", "geometry"), ("mask_version", "version"),
        ("image_version", "version"), ("region_version", "version"),
        ("tissue_spots", "count"), ("total_spots", "count"), ("region_vocabulary", "identity"), ("regions", "annotation"),
        ("expression", "expression"), ("regional_expression", "regional_expression"))},
    "entity.coverage": ("identity", None, True),
    "hgnc.symbol": ("identity", "hgnc", True),
    "mane.select.transcript": ("identity", "mane", True),
    "mane.select.version": ("version", "mane", False),
    "uniprot.sequence": ("identity", "uniprot-human", True),
    "clinvar.classification.cross_category": ("pathogenicity", "clinvar", True),
    "clinvar.classification.conflict": ("pathogenicity", "clinvar", True),
    "clinvar.record.membership": ("membership", "clinvar", True),
    "clinvar.record.added": ("membership", "clinvar", False),
    "clinvar.review.stars": ("stars", "clinvar", True),
    "clinvar.submitters": ("submitters", "clinvar", False),
    "clinvar.last_evaluated": ("date", "clinvar", False),
    "clinvar.gene_counts": ("count", "clinvar-counts", False),
    "gnomad.af.threshold": ("frequency", "gnomad-sites", True),
    "gnomad.af.value": ("frequency", "gnomad-sites", False),
    "gnomad.af.context": ("frequency", "gnomad-sites", True),
    "constraint.transcript": ("identity", "gnomad-constraint", True),
    "constraint.transcript.version": ("version", "gnomad-constraint", False),
    "constraint.loeuf.threshold": ("constraint", "gnomad-constraint", True),
    "constraint.value": ("constraint", "gnomad-constraint", False),
    "vep.release": ("version", "vep", False),
    "vep.consequence": ("consequence", "vep", True),
    "vep.mane.transcript": ("identity", "vep", True),
    "vep.mane.version": ("version", "vep", False),
    "vep.mane.hgvs": ("annotation", "vep", True),
    "vep.prediction": ("prediction", "vep", False),
    "literature.retraction": ("retraction", "inciteful", True),
}
STATUSES = ("UNCHANGED", "VERSION_ONLY", "CHANGED", "CONTRADICTED", "IDENTITY_CHANGED",
            "WITHDRAWN_OR_MERGED", "NOT_COMPARABLE")
PROJECT_FIELDS = {"frequency_thresholds", "constraint_thresholds", "drift_rules", "claims"}


def threshold(value):
    operator = "at_or_above"
    if isinstance(value, str):
        operator, sep, number = value.partition(":")
        if not sep or operator not in ("absent_or_below", "below", "at_or_above"):
            raise ValueError("invalid drift threshold operator")
        value = float(number)
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or value < 0:
        raise ValueError("drift thresholds must be finite, nonnegative numbers")
    return operator, value


def settings(spec):
    from .projects import GENE_KEY
    options = {k: spec[k] for k in PROJECT_FIELDS if k in spec}
    for field, labels in (("frequency_thresholds", {"BA1", "BS1", "PM2"}), ("constraint_thresholds", {"LOEUF"})):
        table = options.get(field, {})
        if not isinstance(table, dict):
            raise ValueError(f"{field} must be an object")
        for gene, rules in table.items():
            if gene != "default" and not re.fullmatch(GENE_KEY, gene):
                raise ValueError(f"invalid gene in {field}")
            if not isinstance(rules, dict) or rules.keys() - labels:
                raise ValueError(f"invalid rules in {field}")
            for value in rules.values():
                if value is not None and threshold(value)[1] > 1 and field == "frequency_thresholds":
                    raise ValueError("frequency threshold must be between zero and one")
    overrides = options.get("drift_rules", {})
    if not isinstance(overrides, dict) or overrides.keys() - RULES.keys():
        raise ValueError("unknown drift rule override")
    for override in overrides.values():
        if not isinstance(override, dict) or set(override) != {"material_when"} or override["material_when"] not in ("always", "never"):
            raise ValueError("drift rule material_when must be always or never")
    ids = set()
    claims = options.get("claims", [])
    if not isinstance(claims, list):
        raise ValueError("claims must be a list")
    for claim in claims:
        if (not isinstance(claim, dict) or set(claim) - {"id", "text", "axis", "supports", "evidence"}
                or not isinstance(claim.get("id"), str) or not claim["id"] or claim["id"] in ids
                or not isinstance(claim.get("text", ""), str) or claim.get("supports") not in ("up", "down")
                or claim.get("axis") not in {r[0] for r in RULES.values()}
                or not isinstance(claim.get("evidence"), list) or not claim["evidence"]
                or not all(isinstance(p, str) and p for p in claim["evidence"])):
            raise ValueError("invalid or duplicate drift claim")
        ids.add(claim["id"])
    return options
