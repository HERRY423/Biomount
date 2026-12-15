"""Small, local scientific projections captured alongside normal frozen evidence."""

import hashlib
import re

from . import variants
from .assemblies import gnomad_selection
from .clinvar_variants import extract
from .local import selected
from .reference import Sequence


def sequence_digest(fasta):
    lines = fasta.splitlines()
    if not lines or not lines[0].startswith(">") or any(line.startswith(">") for line in lines[1:]):
        return None
    letters = "".join("".join(line.split()) for line in lines[1:]).upper()
    if not re.fullmatch("[A-Z*]+", letters):
        return None
    return hashlib.sha256(letters.encode("ascii")).hexdigest()


def enrich(kind, key, assembly, value):
    if kind not in ("gene", "variant"):
        return value
    ds = selected("clinvar-variants")
    if kind == "gene":
        if ds:
            gene = value.get("gene", {}).get("symbol") or key
            return {**value, "clinvar_variants": extract(ds, assembly, gene=gene)}
        return value
    from .local import sites
    assembly, dataset = gnomad_selection(assembly)
    strata = sites.installed(dataset)
    if not ds and not strata:
        return value
    rows = [r for r in value.get("results", []) if r.get("normalization_status") == "normalized"]
    if len(rows) != 1:
        return value
    row = rows[0]
    vcf = variants.parse_vcflike(key)
    if not vcf:
        edit = variants.parse_edit(row["spdi"], assembly)
        vcf = variants.as_vcf(edit, Sequence(edit.contig, online=False))
    result = dict(value)
    if ds:
        result["clinvar_variants"] = extract(ds, assembly, vcf=vcf, vrs=row.get("vrs_id"), spdi=row.get("spdi"))
    if strata and vcf:
        selection = {"dataset": dataset, "reference_assembly": assembly}
        vid = "-".join(map(str, vcf))
        result["population_frequency"] = sites.lookup(strata, selection, vid, None, partial=True)
    return result


def entity_identity(kind, key, value):
    if kind == "gene":
        gene = value.get("gene") or {}
        return {k: gene[k] for k in ("hgnc_id", "ensembl_gene_id", "symbol") if gene.get(k)}
    if kind == "variant":
        rows = value.get("results", [])
        if len(rows) == 1:
            r = rows[0]
            if r.get("annotation_status") == "ref_mismatch" or r.get("normalization_status") == "ref_mismatch":
                return {}
            if r.get("ref_check") in ("ok", "match") or r.get("normalization_status") == "normalized":
                return {k: r[k] for k in ("vrs_id", "spdi", "refget") if r.get(k)}
    if kind == "protein":
        return {"accession": key}
    if kind == "transcriptome":
        return {"study_id": key, **{"study_" + k: v for k, v in value.get("study_identity", {}).items()}}
    if kind == "spatial":
        return {"section_id": key, **{"section_" + k: v for k, v in value.get("section_identity", {}).items()}}
    if kind == "paper":
        return {"pmid": key}
    if kind == "literature":
        return {"network": key}
    return {}
