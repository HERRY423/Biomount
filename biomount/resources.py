"""Live MCP resource catalog and URI routing."""

import json
import re

from . import __version__, ledger, policy
from .config import CONFIG
from .dossier import ResourceNotFound, dossier_markdown, gene_dossier
from .fetch import cache, public_url, redact_credentials
from .mount_docs import ABOUT
from .releases import _releases
from .skill_catalog import SKILLS, list_skills as list_skills
from .tools import TOOLS
from .upstreams import UPSTREAMS

GENE_URI = re.compile(r"^bio://gene/([A-Za-z0-9_@.\-]+)/(summary\.md|record\.json)$")


def _panel_tsv() -> str:
    return "symbol\tsummary_path\trecord_path\n" + "".join(
        f"{g}\tresources/bio/gene/{g}/summary.md\tresources/bio/gene/{g}/record.json\n" for g in CONFIG.genes
    )


def _status() -> dict:
    from .local import active_versions
    mounted = policy.current()
    datasets = active_versions()
    layer0 = {}
    if CONFIG.restricted or datasets:
        from .local_knowledge import gene_catalog_info
        count, sha = gene_catalog_info()
        layer0 = {"datasets": datasets, "gene_count": count, "gene_catalog_sha256": sha,
                  "snapshot_selected": bool(CONFIG.l0_snapshot), "reference_store_selected": bool(CONFIG.reference_dir)}
    return {
        "server": f"biomount {__version__}",
        "deadline_s": CONFIG.deadline_s,
        "cache_dir": str(CONFIG.cache_dir),
        "cache_ttl_days": CONFIG.cache_ttl_s / 86400,
        "privacy_mode": "local" if mounted.legacy_local else ("online" if mounted.mode == "open" else mounted.mode),
        "layer0": layer0,
        "egress": {"mode": mounted.mode, "allow_public_ids": mounted.public_ids,
                   **ledger.report()},
        "cache": None if CONFIG.restricted else cache().stats(),
        "upstreams": {} if CONFIG.restricted else UPSTREAMS.status(),
        "ensembl_url": redact_credentials(public_url(CONFIG.ensembl_url)),
        "gnomad_dataset": CONFIG.gnomad_dataset,
        "ncbi_api_key": bool(CONFIG.ncbi_api_key),
        "panel_genes": len(CONFIG.genes),
        "tools": sorted(TOOLS),
    }


def list_resources(project=None) -> list[dict]:
    if project is not None:
        return project.list_resources()
    out = _base_resources()
    from .local import catalog
    path = catalog.current_catalog()
    if path:
        return out + list(catalog.resources(catalog.entries(path)))
    return out + _panel_resources()


def _base_resources():
    return [
        {"uri": "bio://about/README.md", "name": "About this mount", "mimeType": "text/markdown",
         "description": "How to use the biomount filesystem (tools, resources, skills, PENDING retries).",
         "size": len(ABOUT.encode())},
        {"uri": "bio://about/status.json", "name": "Server status", "mimeType": "application/json",
         "description": "biomount configuration and on-disk cache statistics."},
        {"uri": "bio://about/releases.json", "name": "Data releases", "mimeType": "application/json",
         "description": "Selected local gene catalog sources or live upstream release information."},
        {"uri": "bio://panel/genes.tsv", "name": "Gene panel", "mimeType": "text/tab-separated-values",
         "description": "Genes projected under resources/bio/gene/.", "size": len(_panel_tsv().encode())},
    ]


def _panel_resources():
    out = []
    for g in CONFIG.genes:
        out.append({"uri": f"bio://gene/{g}/summary.md", "name": f"{g} gene dossier", "mimeType": "text/markdown",
                    "description": f"{g}: identity, MANE transcript, protein function, gnomAD constraint, ClinVar counts."})
        out.append({"uri": f"bio://gene/{g}/record.json", "name": f"{g} gene record", "mimeType": "application/json",
                    "description": f"{g} dossier as JSON (gene, protein, constraint, ClinVar counts, provenance)."})
    return out



def resource_page(cursor=None):
    from .local import catalog
    path = catalog.current_catalog()
    if not path:
        if cursor is not None:
            raise ValueError("invalid resource cursor")
        return {"resources": list_resources()}
    after = ""
    if cursor is not None:
        if not isinstance(cursor, str):
            raise ValueError("invalid resource cursor")
        digest, sep, after = cursor.partition("/")
        if not sep or digest != path.stem or not re.fullmatch(r"[A-Z0-9][A-Z0-9_@.-]*", after):
            raise ValueError("invalid or expired gene catalog cursor")
    rows = catalog.entries(path, after, 513)
    out = [] if after else _base_resources()
    out.extend(catalog.resources(rows[:512]))
    page = {"resources": out}
    if len(rows) > 512:
        page["nextCursor"] = path.stem + "/" + rows[511][0]
    return page


TEMPLATES = [
    {"uriTemplate": "bio://gene/{symbol}/summary.md", "name": "Gene dossier (markdown)", "mimeType": "text/markdown",
     "description": "Any human gene symbol; mount extra genes with mcpfs --resource bio://gene/GENE/summary.md"},
    {"uriTemplate": "bio://gene/{symbol}/record.json", "name": "Gene dossier (JSON)", "mimeType": "application/json",
     "description": "Any human gene symbol."},
]


def read_resource(uri: str, ctx, project=None) -> tuple[str, str]:
    """Return (mimeType, text) for a resource URI."""
    if project is not None and not uri.startswith("skill://"):
        return project.read(project.prefix + "status.json" if uri == "bio://about/status.json" else uri, ctx)
    if uri == "bio://about/README.md":
        return "text/markdown", ABOUT
    if uri == "bio://about/status.json":
        return "application/json", json.dumps(_status(), indent=2) + "\n"
    if uri == "bio://about/releases.json":
        from .local import catalog
        path = catalog.current_catalog()
        if path:
            return "application/json", json.dumps(catalog.releases(path), indent=2) + "\n"
        data = _releases()
        data["provenance"] = ctx.provenance()
        return "application/json", json.dumps(data, indent=2) + "\n"
    if uri == "bio://panel/genes.tsv":
        return "text/tab-separated-values", _panel_tsv()
    m = GENE_URI.match(uri)
    if m:
        from .local import catalog
        path = catalog.current_catalog()
        if path:
            return catalog.read(path, *m.groups())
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
