"""Versioned comparison of the scientific observations in a verified project."""

import hashlib
import json
import zlib
from pathlib import PurePosixPath

from .drift_capture import sequence_digest
from .drift_schema import PROJECT_FIELDS


FORMAT = "biomount.scientific-content.v1"
EVIDENCE_FORMAT = "biomount.evidence.v1"


def _numbers(value):
    if isinstance(value, float) and value.is_integer():
        return int(value)
    if isinstance(value, list):
        return [_numbers(item) for item in value]
    if isinstance(value, dict):
        return {k: _numbers(v) for k, v in value.items()}
    return value


def _encode(value):
    # This serialization belongs to scientific-content.v1, independent of archive formatting.
    return json.dumps(_numbers(value), ensure_ascii=False, separators=(",", ":"),
                      sort_keys=True, allow_nan=False).encode("utf-8")


def _sort_fields(value, names):
    for name in names:
        if isinstance(value.get(name), list):
            value[name].sort(key=_encode)


def content_ids(spec, index, read):
    """Compute the historical content digest and the observation-only evidence digest in one pass."""
    if spec.get("format") == "biomount.redacted-project.v1":
        return None, None
    members, records, observations = {}, [], []
    for entry in index["records"]:
        kind, path = entry["kind"], entry["path"]
        if kind == "releases":
            continue
        key = entry["identifier"]
        value = json.loads(read(path))
        value.pop("provenance", None)
        if kind == "transcriptome" and "study_identity" in value:
            key = "study:" + _encode(value["study_identity"]).decode("utf-8")
            for k in ("id", "input_sha256", "input_adapter", "tables_sha256"):
                value.pop(k, None)  # Canonical study observations are independent of packing and presentation.
        if kind == "spatial" and "section_identity" in value:
            ident = value["section_identity"]
            key = "section:" + _encode([ident["namespace"], ident["accession"]]).decode("utf-8")
            value.pop("id", None)  # project path aliases are independent of physical sections
            value.pop("input_sha256", None)  # normalized observations bind the geometry, mask and references
            value.pop("input_adapter", None)  # container, decoding versions and instance linkage are provenance
            value.pop("tables_sha256", None)  # presentation files are bound separately to the frozen record
        if kind == "variant":
            key = entry.get("vrs_id") or key
            for row in value.get("results", []):
                if row.get("vrs_id") and row.get("normalization_status") == "normalized":
                    row.pop("input", None)
                _sort_fields(row, ("transcripts", "existing_ids", "clinvar_significance"))
        if kind == "gene":
            gene = value.get("gene") or {}
            _sort_fields(gene, ("aliases", "mane", "locations", "ensembl_gene_ids", "uniprot_swissprot"))
            if isinstance(value.get("gnomad_constraint"), dict):
                value["gnomad_constraint"].pop("gnomad_constraint_release", None)
        if kind == "literature":
            value.pop("bibtex_key_changes", None)
            for graph in [*value.get("rankings", {}).values(), *value.get("connections", [])]:
                graph.pop("inciteful_url", None)
                if isinstance(graph.get("upstream"), dict):
                    graph["upstream"].pop("retrieved_at", None)
        if kind == "protein" and "file" in value:
            fasta = read(str(PurePosixPath(path).with_name(value["file"])))
            if value.get("size") != len(fasta) or value.get("sha256") != hashlib.sha256(fasta).hexdigest():
                raise ValueError("protein record differs from its archived FASTA")
            seq = sequence_digest(fasta.decode("ascii"))
            if seq is None:
                raise ValueError("invalid FASTA in frozen protein evidence")
            for field in ("size", "file", "sha256"):
                del value[field]
            value["sequence_sha256"] = seq
        clinical = value.get("clinvar_variants")
        if isinstance(clinical, dict):
            clinical.pop("release", None)
            for row in clinical.get("rows", []):
                _sort_fields(row, ("genes",))
            _sort_fields(clinical, ("rows",))
            sha = clinical.pop("membership_sha256", None)
            if sha:
                if sha not in members:
                    members[sha] = hashlib.sha256(zlib.decompress(read(f"sources/{sha}.bin"))).hexdigest()
                clinical["membership_content_sha256"] = members[sha]
        freq = value.get("population_frequency")
        if isinstance(freq, dict):
            freq.pop("gnomad_sites_release", None)
            _sort_fields(freq, ("rsids",))
        record_digest = hashlib.sha256(_encode(value)).hexdigest()
        records.append((kind, key, record_digest))
        if isinstance(freq, dict) and "coverage_details" in freq:
            measured = False
            for detail in freq["coverage_details"].values():
                detail.pop("source_sha256", None)
                detail.pop("min_an", None)
                if detail.get("status") in ("callable", "insufficient_callability"):
                    detail["status"] = "measured_callability"
                    measured = True
            if measured:
                # The observed AN interval survives a threshold change. Qualification
                # under a particular cutoff belongs to the frozen record and rule lock.
                freq.pop("absence_basis", None)
                if freq.get("found") is not True:
                    freq.pop("found", None)
            record_digest = hashlib.sha256(_encode(value)).hexdigest()
        observations.append((kind, key, record_digest))
    projection = {"format": FORMAT, "assembly": spec["assembly"], "records": sorted(records),
                  "interpretation": {k: spec[k] for k in PROJECT_FIELDS if k in spec}}
    evidence = {"format": EVIDENCE_FORMAT, "assembly": spec["assembly"], "observations": sorted(observations)}
    return hashlib.sha256(_encode(projection)).hexdigest(), hashlib.sha256(_encode(evidence)).hexdigest()


def content_id(spec, index, read):
    return content_ids(spec, index, read)[0]
