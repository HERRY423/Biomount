"""Live MCP resource catalog and URI routing."""

import json
import re

from . import __version__
from .config import CONFIG
from .dossier import ResourceNotFound, dossier_markdown, gene_dossier
from .fetch import cache, public_url, redact_credentials
from .mount_docs import ABOUT
from .releases import _releases
from .skill_catalog import SKILLS, list_skills as list_skills
from .tools import TOOLS
from .upstreams import UPSTREAMS

GENE_URI = re.compile(r"^bio://gene/([A-Za-z0-9\-\.]+)/(summary\.md|record\.json)$")


def _panel_tsv() -> str:
    return "symbol\tsummary_path\trecord_path\n" + "".join(
        f"{g}\tresources/bio/gene/{g}/summary.md\tresources/bio/gene/{g}/record.json\n" for g in CONFIG.genes
    )


def _status() -> dict:
    layer0 = {}
    if CONFIG.private:
        from .local_knowledge import catalog
        rows, _, sha, _, _ = catalog()
        layer0 = {"gene_count": len(rows), "gene_catalog_sha256": sha,
                  "snapshot_selected": bool(CONFIG.l0_snapshot), "reference_store_selected": bool(CONFIG.reference_dir)}
    return {
        "server": f"biomount {__version__}",
        "deadline_s": CONFIG.deadline_s,
        "cache_dir": str(CONFIG.cache_dir),
        "cache_ttl_days": CONFIG.cache_ttl_s / 86400,
        "privacy_mode": "local" if CONFIG.private else "online",
        "layer0": layer0,
        "cache": None if CONFIG.private else cache().stats(),
        "upstreams": {} if CONFIG.private else UPSTREAMS.status(),
        "ensembl_url": redact_credentials(public_url(CONFIG.ensembl_url)),
        "gnomad_dataset": CONFIG.gnomad_dataset,
        "ncbi_api_key": bool(CONFIG.ncbi_api_key),
        "panel_genes": len(CONFIG.genes),
        "tools": sorted(TOOLS),
    }


def list_resources(project=None) -> list[dict]:
    if project is not None:
        return project.list_resources()
    out = [
        {"uri": "bio://about/README.md", "name": "About this mount", "mimeType": "text/markdown",
         "description": "How to use the biomount filesystem (tools, resources, skills, PENDING retries).",
         "size": len(ABOUT.encode())},
        {"uri": "bio://about/status.json", "name": "Server status", "mimeType": "application/json",
         "description": "biomount configuration and on-disk cache statistics."},
        {"uri": "bio://about/releases.json", "name": "Upstream releases", "mimeType": "application/json",
         "description": "Live Ensembl release, ClinVar/PubMed last-update dates, Reactome version, gnomAD dataset."},
        {"uri": "bio://panel/genes.tsv", "name": "Gene panel", "mimeType": "text/tab-separated-values",
         "description": "Genes projected under resources/bio/gene/.", "size": len(_panel_tsv().encode())},
    ]
    for g in CONFIG.genes:
        out.append({"uri": f"bio://gene/{g}/summary.md", "name": f"{g} gene dossier", "mimeType": "text/markdown",
                    "description": f"{g}: identity, MANE transcript, protein function, gnomAD constraint, ClinVar counts."})
        out.append({"uri": f"bio://gene/{g}/record.json", "name": f"{g} gene record", "mimeType": "application/json",
                    "description": f"{g} dossier as JSON (gene, protein, constraint, ClinVar counts, provenance)."})
    return out


TEMPLATES = [
    {"uriTemplate": "bio://gene/{symbol}/summary.md", "name": "Gene dossier (markdown)", "mimeType": "text/markdown",
     "description": "Any human gene symbol; mount extra genes with mcpfs --resource bio://gene/GENE/summary.md"},
    {"uriTemplate": "bio://gene/{symbol}/record.json", "name": "Gene dossier (JSON)", "mimeType": "application/json",
     "description": "Any human gene symbol."},
]


def read_resource(uri: str, ctx, project=None) -> tuple[str, str]:
    """Return (mimeType, text) for a resource URI."""
    if project is not None and not uri.startswith("skill://"):
        return project.read(uri, ctx)
    if uri == "bio://about/README.md":
        return "text/markdown", ABOUT
    if uri == "bio://about/status.json":
        return "application/json", json.dumps(_status(), indent=2) + "\n"
    if uri == "bio://about/releases.json":
        data = _releases()
        data["provenance"] = ctx.provenance()
        return "application/json", json.dumps(data, indent=2) + "\n"
    if uri == "bio://panel/genes.tsv":
        return "text/tab-separated-values", _panel_tsv()
    m = GENE_URI.match(uri)
    if m:
        d = gene_dossier(m.group(1))
        prov = ctx.provenance()
        if m.group(2) == "record.json":
            return "application/json", json.dumps({**d, "provenance": prov}, indent=2) + "\n"
        return "text/markdown", dossier_markdown(d, prov)
    if uri.startswith("skill://"):
        for s in SKILLS:
            for f in s["files"]:
                if f["uri"] == uri:
                    return f["mimeType"], f["text"]
    raise ResourceNotFound(uri)
