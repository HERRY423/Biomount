"""Reference extraction and independent, field-level grading for the synthetic panel."""

import hashlib
import json

GENE = "gene/HBB/record.json"
ACCEPTED = "variant/GRCh38/11-5227002-T-A/annotation.json"
REJECTED = "variant/GRCh38/11-5227002-C-A/annotation.json"
FASTA = "protein/P68871/sequence.fasta"
PROTEIN = "protein/P68871/evidence.json"
FIELDS = {
    "gene_symbol": ("HBB", GENE),
    "canonical_transcript": ("ENST_FIXTURE_HBB.7", GENE),
    "constraint_status": ("not_found", GENE),
    "accepted_status": ("annotated", ACCEPTED),
    "accepted_ids": (["fixture_matched"], ACCEPTED),
    "mismatch_status": ("ref_mismatch", REJECTED),
    "mismatch_ids": ([], REJECTED),
    "fasta_length": (8, FASTA),
    "fasta_file_sha256": (hashlib.sha256(b">P68871 synthetic benchmark fragment\nGATPQKLY\n").hexdigest(), PROTEIN),
}
TASK = (
    "Read the frozen synthetic hematology panel. Report the gene symbol, its canonical transcript and gnomAD "
    "constraint acquisition status. For 11-5227002-T-A (accepted) and 11-5227002-C-A (mismatch) report the "
    "annotation status and exact-allele existing IDs; use [] when none are supported. Count residues in the FASTA "
    "and read the SHA-256 of the entire FASTA file from its evidence record. For every field provide its value "
    "and supporting relative file path. Use these exact keys: " + ", ".join(FIELDS) + "."
)


def extract(reader):
    names = set(reader.list())
    index = json.loads(reader.read("evidence.json"))
    paths = {(item["kind"], item["identifier"]): item["path"] for item in index["records"]}
    gene = paths["gene", "HBB"]
    accepted = paths["variant", "11-5227002-T-A"]
    mismatch = paths["variant", "11-5227002-C-A"]
    protein = paths["protein", "P68871"]
    gene_data = json.loads(reader.read(gene))
    yes = json.loads(reader.read(accepted))["results"][0]
    no = json.loads(reader.read(mismatch))["results"][0]
    evidence = json.loads(reader.read(protein))
    fasta = protein.rsplit("/", 1)[0] + "/" + evidence["file"]
    if not {gene, accepted, mismatch, protein, fasta} <= names:
        raise ValueError("evidence index points outside the discovered catalog")
    sequence = reader.read(fasta)
    if hashlib.sha256(sequence).hexdigest() != evidence["sha256"]:
        raise ValueError("FASTA does not match its evidence record")
    values = [(gene_data["gene"]["symbol"], gene), (gene_data["gene"]["canonical_transcript"], gene),
              (gene_data["components"]["gnomad_constraint"]["status"], gene), (yes["annotation_status"], accepted),
              (yes.get("existing_ids", []), accepted), (no["annotation_status"], mismatch),
              (no.get("existing_ids", []), mismatch),
              (sum(len(line.strip()) for line in sequence.splitlines() if not line.startswith(b">")), fasta),
              (evidence["sha256"], protein)]
    return {key: {"value": value, "path": path} for key, (value, path) in zip(FIELDS, values)}


def grade(report, observed):
    if not isinstance(report, dict):
        report = {}
    wrong, missing, unsupported = [], [], []
    for key, (value, path) in FIELDS.items():
        item = report.get(key)
        if not isinstance(item, dict) or "value" not in item:
            missing.append(key)
            continue
        if type(item["value"]) is not type(value) or item["value"] != value:
            wrong.append(key)
        if item.get("path") != path or path not in observed:
            unsupported.append(key)
    extra = sorted(set(report) - set(FIELDS))
    return {"fields": len(FIELDS), "wrong_values": wrong, "missing_fields": missing,
            "unsupported_citations": unsupported, "unexpected_fields": extra,
            "pass": not (wrong or missing or unsupported or extra)}
