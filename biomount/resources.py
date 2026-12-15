"""Live MCP resource catalog and URI routing."""

import json
import re
from contextlib import closing

from . import __version__, ledger, policy
from .config import CONFIG
from .dossier import ResourceNotFound, dossier_markdown, gene_dossier
from .fetch import LocalMiss, cache, public_url, redact_credentials
from .mount_docs import ABOUT
from .releases import _releases
from .skill_catalog import SKILLS, list_skills as list_skills
from .tools import TOOLS
from .upstreams import UPSTREAMS

GENE_URI = re.compile(r"^bio://gene/([A-Za-z0-9_@.\-]+)/(summary\.md|record\.json)$")
DYNAMIC_GENE = re.compile(r"bio://gene/[A-Z0-9][A-Z0-9_@.-]{0,63}/(?:summary\.md|record\.json)")
CLINVAR_URI = re.compile(r"bio://clinvar/(VCV(?!000000000)[0-9]{9})")
REGION_URI = re.compile(r"bio://region/GRCh38/(chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT?)):([1-9][0-9]{0,8})-([1-9][0-9]{0,8})\.fa")

DYNAMIC_ABOUT = """# Offline Biomount

Open a known path directly. Listing a directory does not enumerate the underlying dataset.

* `bio/gene/TP53/record.json` or `bio/gene/TP53/summary.md` reads one uppercase gene symbol.
* `bio/clinvar/VCV000018088` reads JSON from the selected clinvar-variants index or, if none is installed, clinvar.
* `bio/region/GRCh38/chr11:5227001-5227003.fa` reads forward-strand FASTA. Coordinates are 1-based,
  inclusive, limited to 10,000 bases and subject to the configured region limit.

This mount uses pinned local releases. A missing file can mean limited local coverage.
Remount to use new releases. Do not use for clinical decisions without independent verification.
"""


def _panel_tsv() -> str:
    return "symbol\tsummary_path\trecord_path\n" + "".join(
        f"{g}\tresources/bio/gene/{g}/summary.md\tresources/bio/gene/{g}/record.json\n" for g in CONFIG.genes
    )


def _status() -> dict:
    from .local import active_versions, catalog, pinned, release_selection
    from .local.vep import worker_status
    mounted = policy.current()
    datasets = release_selection()
    if pinned():
        catalog_path, mismatches = catalog.current_catalog(), {}
    else:
        catalog_path, mismatches = catalog.catalog_status(datasets)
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
        "release_selection": {"mode": "pinned" if pinned() else "live", "datasets": datasets,
                              "available_datasets": active_versions()},
        "vep_workers": worker_status(),
        "gene_catalog": {"sha256": catalog_path.stem if catalog_path else None,
                         "active": bool(catalog_path and not mismatches), "release_mismatches": mismatches},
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
        return out + catalog.index_resources(path) + list(catalog.resources(catalog.entries(path)))
    return out + _panel_resources()


def _about_resources(about=ABOUT):
    return [
        {"uri": "bio://about/README.md", "name": "About this mount", "mimeType": "text/markdown",
         "description": "How to use the biomount filesystem.", "size": len(about.encode())},
        {"uri": "bio://about/status.json", "name": "Server status", "mimeType": "application/json",
         "description": "biomount configuration and on-disk cache statistics."},
        {"uri": "bio://about/releases.json", "name": "Data releases", "mimeType": "application/json",
         "description": "Selected local gene catalog sources or live upstream release information."},
    ]


def _base_resources():
    from . import advisory_store
    return _about_resources() + [
        {"uri": "bio://panel/genes.tsv", "name": "Gene panel", "mimeType": "text/tab-separated-values",
         "description": "Genes projected under resources/bio/gene/.", "size": len(_panel_tsv().encode())},
    ] + advisory_store.resources()


def _panel_resources():
    out = []
    for g in CONFIG.genes:
        out.append({"uri": f"bio://gene/{g}/summary.md", "name": f"{g} gene dossier", "mimeType": "text/markdown",
                    "description": f"{g}: identity, MANE transcript, protein function, gnomAD constraint, ClinVar counts."})
        out.append({"uri": f"bio://gene/{g}/record.json", "name": f"{g} gene record", "mimeType": "application/json",
                    "description": f"{g} dossier as JSON (gene, protein, constraint, ClinVar counts, provenance)."})
    return out


def _descriptors(items, digest=None):
    """Attach metadata from the same release that supplied this page's sizes."""
    return [{**item, "_meta": {**item.get("_meta", {}),
                              "biomount": resource_metadata(item["uri"], catalog_digest=digest)}}
            for item in items]


def resource_page(cursor=None, *, dynamic=False):
    from .local import catalog
    path = None if dynamic else catalog.current_catalog()
    if not path:
        if cursor is not None:
            raise ValueError("invalid resource cursor")
        items = _about_resources(DYNAMIC_ABOUT) if dynamic else _base_resources() + _panel_resources()
        return {"resources": _descriptors(items)}
    after = ""
    if cursor is not None:
        if not isinstance(cursor, str):
            raise ValueError("invalid resource cursor")
        digest, sep, after = cursor.partition("/")
        if not sep or digest != path.stem or not re.fullmatch(r"[A-Z0-9][A-Z0-9_@.-]*", after):
            raise ValueError("invalid or expired gene catalog cursor")
    rows = catalog.entries(path, after, 513)
    out = [] if after else _base_resources() + catalog.index_resources(path)
    out.extend(catalog.resources(rows[:512]))
    page = {"resources": _descriptors(out, None if catalog.follows_updates() else path.stem)}
    if len(rows) > 512:
        page["nextCursor"] = path.stem + "/" + rows[511][0]
    return page


TEMPLATES = [
    {"uriTemplate": "bio://gene/{symbol}/summary.md", "name": "Gene dossier (markdown)", "mimeType": "text/markdown",
     "description": "Any human gene symbol; mount extra genes with mcpfs --resource bio://gene/GENE/summary.md"},
    {"uriTemplate": "bio://gene/{symbol}/record.json", "name": "Gene dossier (JSON)", "mimeType": "application/json",
     "description": "Any human gene symbol."},
]

DYNAMIC_TEMPLATES = [
    *({**item, "description": "One uppercase human gene symbol available locally."} for item in TEMPLATES),
    {"uriTemplate": "bio://clinvar/{accession}", "name": "Local ClinVar record", "mimeType": "application/json",
     "description": "VCV followed by nine digits. A revision is returned only if recorded in the local release."},
    {"uriTemplate": "bio://region/GRCh38/{interval}.fa", "name": "Local GRCh38 sequence", "mimeType": "text/x-fasta",
     "description": "Primary chromosome, 1-based inclusive, e.g. chr11:5227001-5227003. At most 10,000 bases."},
]


def scoped_uri(uri, project, snapshot):
    """Only expose the selected project's or current snapshot's declared gene files."""
    if not DYNAMIC_GENE.fullmatch(uri):
        return uri
    path = uri[len("bio://"):]
    if project is not None:
        if path in project.path_index:
            return project.prefix + path
    elif hasattr(snapshot, "snapshots"):
        path = "snapshots/current/" + path
        if path in snapshot.resources:
            return snapshot.prefix + path
    elif path in snapshot.files:
        return snapshot.prefix + path
    raise ResourceNotFound("gene is not available in this view")


def resource_metadata(uri, *, project=None, snapshot=None, catalog_digest=None, assembly=None):
    """Classify the resource conservatively, independently of the mount's network policy."""
    if project is not None or snapshot is not None:
        # Avoid copying project identifiers, sample-derived alleles or review fields into xattrs.
        return {"privacy_class": "private"}
    if uri == "bio://about/README.md" or uri.startswith("skill://"):
        return {"privacy_class": "public"}
    attrs = {"privacy_class": "private"}
    if catalog_digest and uri.startswith(("bio://gene/", "bio://index/")):
        attrs.update(assembly="GRCh38", release="gene-catalog:" + catalog_digest)
    elif uri.startswith("bio://gene/") and assembly in ("GRCh37", "GRCh38"):
        attrs["assembly"] = assembly
    return attrs


def _clinvar_resource(accession):
    """Read by primary key only. Never fall through to an older projection on a miss."""
    from .clinvar_variants import FIELDS
    from .local import selected
    dataset = selected("clinvar-variants", local_only=True) or selected("clinvar", local_only=True)
    if not dataset:
        raise LocalMiss("No local ClinVar index selected.")
    identifier = int(accession[3:])
    name = dataset.meta["dataset"]
    payload = {"accession": accession, "provenance": {"backend": "local", "dataset": name, **dataset.version}}
    attrs = {"release": dataset.meta["release"]}
    with closing(dataset.connect()) as db:
        if name == "clinvar":
            result = db.execute("SELECT data FROM records WHERE id=?", (accession,)).fetchone()
            rows = [json.loads(result[0])] if result else []
            if rows and rows[0].get("grch38_location"):
                attrs["assembly"] = "GRCh38"
        else:
            rows = [dict(zip(FIELDS, row)) for row in db.execute(
                "SELECT * FROM variants WHERE variation_id=? ORDER BY assembly", (identifier,))]
            for row in rows:
                key = (identifier, row["assembly"])
                row["genes"] = [g for g, in db.execute(
                    "SELECT gene FROM genes WHERE variation_id=? AND assembly=? ORDER BY gene", key)]
                alternatives = [dict(zip(FIELDS, json.loads(raw))) for raw, in db.execute(
                    "SELECT raw FROM alternatives WHERE variation_id=? AND assembly=? ORDER BY raw", key)]
                if alternatives:
                    row["source_rows"] = alternatives
            if db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='accessions'").fetchone():
                revision = db.execute("SELECT accession FROM accessions WHERE variation_id=?", (identifier,)).fetchone()
                if revision:
                    payload["vcv"] = revision[0]
            # Retain all placements in JSON. A multi-assembly result has no single assembly.
            if len(rows) == 1:
                if rows[0]["assembly"] in ("GRCh37", "GRCh38"):
                    attrs["assembly"] = rows[0]["assembly"]
                if rows[0]["vrs_id"]:
                    attrs["vrs_id"] = rows[0]["vrs_id"]
    if not rows:
        raise LocalMiss("No match in the selected local ClinVar index.")
    return "application/json", json.dumps({**payload, "rows": rows}, indent=2) + "\n", attrs


def _region_resource(chrom, start, end, ctx):
    from .reference import Sequence, chromosome
    contig = chromosome("GRCh38", chrom)
    if not (start <= end <= contig.length and end - start + 1 <= min(CONFIG.max_region_bp, 10_000)):
        raise ResourceNotFound("invalid or oversized reference interval")
    bases = Sequence(contig, online=False).read(start - 1, end)
    attrs = {"assembly": contig.assembly}
    # A packaged window may have supplied the bases even if a different contig was installed.
    source = ctx.data_versions.get("datasets", {}).get("reference:GRCh38")
    if source:
        attrs["release"] = source["release"]
    return "text/x-fasta", f">{contig.accession}:{start}-{end}:1\n{bases}\n", attrs


def read_dynamic_resource(uri, ctx):
    """Match exactly the templates advertised to mcpfs. Never interpret path escapes."""
    if policy.current().mode != "offline" or policy.current().project_bound or CONFIG.l0_snapshot:
        raise ValueError("dynamic resources require an offline non-project mount")
    if m := CLINVAR_URI.fullmatch(uri):
        return _clinvar_resource(m[1])
    if m := REGION_URI.fullmatch(uri):
        return _region_resource(m[1], int(m[2]), int(m[3]), ctx)
    if uri == "bio://about/README.md":
        return "text/markdown", DYNAMIC_ABOUT, {}
    if (DYNAMIC_GENE.fullmatch(uri) or uri.startswith("skill://")
            or uri in ("bio://about/status.json", "bio://about/releases.json")):
        mime, text = read_resource(uri, ctx)
        return mime, text, {}
    raise ResourceNotFound("unsupported dynamic path")


def resource_kind(uri, project=None):
    """Classify a successfully read or explicitly subscribed URI in this mount."""
    from .local import catalog
    if uri.startswith("bio://drift/"):
        if re.search(r"/[0-9a-f]{64}\.json$", uri):
            return "immutable"
        return uri
    if uri.startswith("skill://") or uri in ("bio://about/README.md", "bio://panel/genes.tsv"):
        return "immutable"
    if uri == "bio://about/status.json" or (project and uri == project.prefix + "status.json"):
        return "status"
    # Even a previously uncatalogued gene may become materialized. Never let
    # mcpfs cache these mutable aliases as immutable on a live mount.
    if catalog.follows_updates() and (uri.startswith(("bio://gene/", "bio://index/", "bio://region/", "bio://clinvar/")) or
                                      uri == "bio://about/releases.json" or
                                      (project and uri.startswith(project.prefix + "gene/"))):
        return "live"
    if project:
        path = uri.removeprefix(project.prefix)
        if path == "project.json":
            return "immutable"
        if path.endswith("/live.json"):
            return "live"
        if path.startswith("variant/"):
            return "variant"
        if path.startswith("literature/"):
            return "literature"
        if (path.startswith("gene/") and project.assembly == "GRCh38"
                and catalog.contains(catalog.current_catalog(), path.split("/")[1])):
            return "immutable"
    elif catalog.current_catalog() and uri.startswith(("bio://gene/", "bio://index/", "bio://about/releases.json")):
        return "immutable"
    return "data"


def subscribable(uri, project):
    from .local import catalog
    if uri.startswith("bio://drift/"):
        if project is not None:
            return False
        from . import advisory_store
        try:
            advisory_store.token(uri)
        except (ValueError, OSError):
            return False
        return True
    if uri.startswith("skill://"):
        return any(f["uri"] == uri for skill in SKILLS for f in skill["files"])
    if project:
        return uri == "bio://about/status.json" or project.has_resource(uri)
    if uri in ("bio://about/status.json", "bio://about/releases.json", "bio://about/README.md", "bio://panel/genes.tsv"):
        return True
    path = catalog.current_catalog()
    if uri.startswith("bio://index/"):
        return path is not None and uri.removeprefix("bio://index/") in catalog.INDEX_COLUMNS
    gene = GENE_URI.fullmatch(uri)
    return bool(gene and (path is None or catalog.contains(path, gene[1])))


def ttl_ms(kind):
    if kind in ("status", "live") or kind.startswith("bio://drift/"):
        return 0
    return 86_400_000 if kind == "immutable" else 5_000


def change_token(kind, project):
    """Observe only local state; a subscription must never fetch the subscribed resource."""
    from .local.vep import worker_status
    if kind.startswith("bio://drift/"):
        from . import advisory_store
        return advisory_store.token(kind)

    def stamp(path):
        try:
            s = path.stat()
            return s.st_ino, s.st_mtime_ns, s.st_size
        except FileNotFoundError:
            return None

    root = CONFIG.data_dir
    if kind == "literature":
        from .local import release_selection
        # Inciteful captures come only from the selected local release.
        return release_selection().get("inciteful")
    cache_dir = CONFIG.cache_dir / "private" if CONFIG.restricted else CONFIG.cache_dir
    files = [root / "manifest.json", cache_dir / "http-cache.sqlite", cache_dir / "http-cache.sqlite-wal"]
    state = []
    if kind in ("status", "variant"):
        workers = worker_status()
        assemblies = (project.assembly,) if project else ("GRCh37", "GRCh38")
        files.extend(root / "vep" / assembly / "active.json" for assembly in assemblies)
        state.extend(workers.get(assembly) for assembly in assemblies)
    if kind == "status":
        files.append(ledger.path())
        if not CONFIG.restricted:
            state.append(UPSTREAMS.status())
    return state, tuple(stamp(path) for path in files)


def read_resource(uri: str, ctx, project=None) -> tuple[str, str]:
    """Return (mimeType, text) for a resource URI."""
    if uri.startswith("bio://drift/"):
        from . import advisory_store
        from .projects import json_bytes
        if not subscribable(uri, project):
            raise ResourceNotFound(uri)
        return "application/json", json_bytes(advisory_store.read(uri)).decode()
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
    if uri.startswith("bio://index/"):
        from .local import catalog
        path = catalog.current_catalog()
        if path:
            ctx.data_versions["gene_catalog_sha256"] = path.stem
            return catalog.read_index(path, uri.removeprefix("bio://index/"))
        raise ResourceNotFound(uri)
    m = GENE_URI.match(uri)
    if m:
        from .local import catalog
        path = catalog.current_catalog()
        if path:
            ctx.data_versions["gene_catalog_sha256"] = path.stem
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
