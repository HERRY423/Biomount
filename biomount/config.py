"""Runtime configuration, read once from environment variables."""

from __future__ import annotations

import os
from pathlib import Path

# A curated default gene panel projected as files under resources/bio/gene/<SYMBOL>/.
# Clinically and experimentally common genes (hereditary cancer, oncology drivers,
# cardiogenetics, lipid genes, classic Mendelian loci). Override with BIOMOUNT_GENES.
DEFAULT_GENES = (
    "TP53 BRCA1 BRCA2 PALB2 ATM CHEK2 PTEN CDH1 STK11 APC MLH1 MSH2 MSH6 PMS2 "
    "RB1 VHL NF1 EGFR KRAS NRAS BRAF PIK3CA ERBB2 ALK RET MET MYC IDH1 IDH2 "
    "CFTR LDLR APOB PCSK9 MYBPC3 MYH7 SCN5A KCNQ1 HBB DMD SMN1"
).split()


def _float(name: str, default: float) -> float:
    try:
        return float(os.environ.get(name, default))
    except ValueError:
        return default


def _genes() -> list[str]:
    path = os.environ.get("BIOMOUNT_GENES_FILE")
    raw = ""
    if path and Path(path).is_file():
        raw = Path(path).read_text()
    elif os.environ.get("BIOMOUNT_GENES"):
        raw = os.environ["BIOMOUNT_GENES"]
    if not raw:
        return list(DEFAULT_GENES)
    out: list[str] = []
    for token in raw.replace(",", " ").split():
        token = token.strip().upper()
        if token and not token.startswith("#") and token not in out:
            out.append(token)
    return out


def privacy_mode(value):
    mode = value.strip().lower()
    if mode in ("local", "offline", "strict", "true", "1"):
        return True
    if mode in ("online", "false", "0"):
        return False
    raise ValueError("BIOMOUNT_PRIVACY must be local or online")


class Config:
    private = privacy_mode(os.environ.get("BIOMOUNT_PRIVACY", "online"))
    mode = os.environ.get("BIOMOUNT_MODE", "open")
    local_hosts = {h.strip().lower() for h in os.environ.get("BIOMOUNT_LOCAL_HOSTS", "").split(",") if h.strip()}
    data_dir = Path(os.environ.get("BIOMOUNT_DATA_DIR", Path.home() / ".local" / "share" / "biomount"))
    prefer = os.environ.get("BIOMOUNT_PREFER", "local")
    ledger_path = os.environ.get("BIOMOUNT_EGRESS_LEDGER")

    @property
    def restricted(self):
        from .policy import current
        return current().mode != "open"

    hgnc_tsv = os.environ.get("BIOMOUNT_HGNC_TSV")
    reference_dir = os.environ.get("BIOMOUNT_REFERENCE_DIR")
    l0_snapshot = os.environ.get("BIOMOUNT_L0_SNAPSHOT")
    l0_snapshot_id = os.environ.get("BIOMOUNT_L0_ID")
    # Wall-clock budget per tool call / resource read. mcpfs aborts any request after
    # a fixed 5 s, so we answer (with data or a PENDING notice) before that.
    deadline_s = _float("BIOMOUNT_DEADLINE", 4.0)
    http_timeout_s = _float("BIOMOUNT_HTTP_TIMEOUT", 60.0)  # background fetches may run longer
    cache_dir = Path(os.environ.get("BIOMOUNT_CACHE_DIR", Path.home() / ".cache" / "biomount"))
    cache_ttl_s = _float("BIOMOUNT_CACHE_TTL_DAYS", 7.0) * 86400
    clinvar_counts_ttl_s = _float("BIOMOUNT_CLINVAR_COUNTS_TTL_DAYS", 7.0) * 86400
    clinvar_index = os.environ.get("BIOMOUNT_CLINVAR_INDEX")
    genes = _genes()
    ncbi_api_key = os.environ.get("NCBI_API_KEY", "")
    contact_email = os.environ.get("BIOMOUNT_EMAIL", "")
    ensembl_url = os.environ.get("BIOMOUNT_ENSEMBL_URL", "https://rest.ensembl.org").rstrip("/")
    ensembl_grch37_url = os.environ.get(
        "BIOMOUNT_ENSEMBL_GRCH37_URL", "https://grch37.rest.ensembl.org"
    ).rstrip("/")
    gnomad_dataset = os.environ.get("BIOMOUNT_GNOMAD_DATASET", "gnomad_r4")
    max_region_bp = int(_float("BIOMOUNT_MAX_REGION_BP", 1_000_000))
    workers = int(_float("BIOMOUNT_WORKERS", 16))


CONFIG = Config()
