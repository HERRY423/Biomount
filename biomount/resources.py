"""Resources (plain files under resources/) and skills (hash-verified SOPs under skills/)."""

from __future__ import annotations

import hashlib
import json
import re
from importlib import resources as pkg_resources

from . import __version__
from .config import CONFIG
from .fetch import NotFound, Request, UpstreamError, cache, fetch, ncbi, parallel, public_url, redact_credentials
from .tools import TOOLS, ensembl as ensembl_host, gene_record, gnomad_constraint, protein_lookup

GENE_URI = re.compile(r"^bio://gene/([A-Za-z0-9\-\.]+)/(summary\.md|record\.json)$")


class ResourceNotFound(KeyError):
    pass


# ------------------------------------------------------------------ static docs

ABOUT = """# biomount — biological databases as a filesystem

Mounted with openai/mcpfs this server gives you:

| Path | What it is |
| --- | --- |
| `tools/<name>` | one executable per database query; `--help` shows the schema |
| `search` | offline substring search over tool / resource / skill names and descriptions |
| `resources/bio/gene/<SYMBOL>/summary.md` | human-readable gene dossier (curated panel) |
| `resources/bio/gene/<SYMBOL>/record.json` | the same dossier as JSON |
| `resources/bio/panel/genes.tsv` | the genes projected in this mount |
| `resources/bio/about/releases.json` | live upstream release / last-update stamps |
| `resources/bio/about/status.json` | server configuration and cache statistics |
| `skills/<name>/SKILL.md` | analysis SOPs, SHA-256 verified by mcpfs on open |

## Conventions

* JSON output by default (pipe to `jq`); `--format tsv` for list-like tools.
* Structured query results carry `provenance`. Use `--with_provenance` to save TSV or FASTA and its provenance in one JSON object.
* mcpfs aborts requests after 5 s. Slow upstreams (VEP, gnomAD) answer
  `BIOMOUNT_PENDING`: the query keeps running in the background and is cached, so
  re-run the same command a few seconds later, or wrap it with `scripts/bioretry`.
* Results are cached on disk (default 7 days) in `~/.cache/biomount`.
* Human (GRCh38) by default; many tools accept `--build GRCh37`.

Not for clinical decision-making without independent verification.
"""


def _panel_tsv() -> str:
    return "symbol\tsummary_path\trecord_path\n" + "".join(
        f"{g}\tresources/bio/gene/{g}/summary.md\tresources/bio/gene/{g}/record.json\n" for g in CONFIG.genes
    )


def _status() -> dict:
    return {
        "server": f"biomount {__version__}",
        "deadline_s": CONFIG.deadline_s,
        "cache_dir": str(CONFIG.cache_dir),
        "cache_ttl_days": CONFIG.cache_ttl_s / 86400,
        "cache": cache().stats(),
        "ensembl_url": public_url(CONFIG.ensembl_url),
        "gnomad_dataset": CONFIG.gnomad_dataset,
        "ncbi_api_key": bool(CONFIG.ncbi_api_key),
        "panel_genes": len(CONFIG.genes),
        "tools": sorted(TOOLS),
    }


def _releases(build=None) -> dict:
    def ensembl():
        d = fetch(Request(f"{ensembl_host(build)}/info/data", "Ensembl REST", ttl=86400,
                          headers={"Content-Type": "application/json"}))
        return {"ensembl_release": (d.get("releases") or [None])[0]}

    def einfo(db):
        def run():
            d = fetch(Request(ncbi("einfo.fcgi", db=db, retmode="json"), f"NCBI {db}", ttl=86400))
            info = (d.get("einforesult") or {}).get("dbinfo") or [{}]
            info = info[0] if isinstance(info, list) else info
            return {f"{db}_last_update": info.get("lastupdate"), f"{db}_records": info.get("count")}
        return run

    def reactome():
        v = fetch(Request("https://reactome.org/ContentService/data/database/version", "Reactome",
                          ttl=86400, headers={"Accept": "text/plain"}, parse="text"))
        return {"reactome_version": v.strip()}

    out = {"gnomad_dataset": CONFIG.gnomad_dataset}
    if build:
        out.update(reference_assembly=build, gnomad_dataset_scope="configured default for gnomad_variant")
    for part in parallel(ensembl, einfo("clinvar"), einfo("pubmed"), reactome):
        if isinstance(part, dict):
            out.update(part)
        elif isinstance(part, Exception):
            out.setdefault("errors", []).append(redact_credentials(str(part)))
    return out


# ----------------------------------------------------------------- gene dossier


def gene_dossier(symbol: str, build=None) -> dict:
    sym = symbol.upper()

    def clinvar_counts():
        counts = {}
        for label, prop in (("pathogenic", "clinsig pathogenic"), ("likely_pathogenic", "clinsig likely pathogenic"),
                            ("vus", "clinsig vus")):
            d = fetch(Request(ncbi("esearch.fcgi", db="clinvar", term=f'{sym}[gene] AND "{prop}"[Properties]',
                                   retmode="json", retmax=0), "NCBI ClinVar", ttl=86400))
            counts[label] = int(d["esearchresult"]["count"])
        return counts

    gene, prot, constraint, clinvar = parallel(
        lambda: gene_record(sym, build),
        lambda: protein_lookup({"protein": sym}),
        lambda: gnomad_constraint({"gene": sym, "build": build}),
        clinvar_counts,
    )
    if isinstance(gene, Exception):
        if isinstance(gene, NotFound):
            raise ResourceNotFound(f"unknown gene {symbol}")
        raise gene

    statuses = {"gene": {"status": "ok"}}
    parts = {"protein": prot, "gnomad_constraint": constraint, "clinvar_counts": clinvar}
    for name, result in parts.items():
        if isinstance(result, Exception):
            if isinstance(result, NotFound):
                status = "not_found"
            elif isinstance(result, UpstreamError):
                status = "upstream_error"
            else:
                status = "error"
            statuses[name] = {"status": status, "message": redact_credentials(str(result))}
            parts[name] = None
        elif name == "gnomad_constraint" and result.get("found") is False:
            statuses[name] = {"status": "not_found", "message": "gnomAD returned no constraint record."}
            parts[name] = None
        else:
            statuses[name] = {"status": "ok"}
    if parts["protein"]:
        keys = ("accession", "protein_name", "length", "function", "subcellular_location", "diseases",
                "pdb_count", "alphafold", "url")
        parts["protein"] = {key: parts["protein"].get(key) for key in keys}
    if parts["gnomad_constraint"]:
        keys = ("pLI", "LOEUF", "oe_lof", "mis_z", "obs_lof", "exp_lof")
        parts["gnomad_constraint"] = {key: parts["gnomad_constraint"].get(key) for key in keys}
    return {"gene": gene, **parts, "components": statuses}


def _fmt(x, digits=3):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return f"{x:.{digits}g}"
    return str(x)


def dossier_markdown(d: dict, provenance: dict) -> str:
    g, p, c, cv = d["gene"], d.get("protein"), d.get("gnomad_constraint"), d.get("clinvar_counts")
    loc = g.get("location") or {}
    mane = "; ".join(f"{m['type']}: {m['ensembl_transcript']} / {m['refseq_transcript']}" for m in g.get("mane") or []) or "NA"
    lines = [
        f"# {g.get('symbol')} — {g.get('name')}",
        "",
        "| Field | Value |",
        "| --- | --- |",
        f"| Aliases | {', '.join(g.get('aliases') or []) or 'NA'} |",
        f"| Type | {g.get('type') or 'NA'} |",
        f"| Location ({loc.get('assembly')}) | chr{loc.get('chrom')}:{loc.get('start')}-{loc.get('end')} "
        f"(strand {loc.get('strand')}), {g.get('cytoband') or ''} |",
        f"| IDs | Ensembl {g.get('ensembl_gene_id')} · Entrez {g.get('entrez_id')} · {g.get('hgnc_id')} · OMIM {g.get('omim_id')} |",
        f"| Canonical transcript | {g.get('canonical_transcript')} |",
        f"| MANE | {mane} |",
        f"| UniProt | {', '.join(g.get('uniprot_swissprot') or []) or 'NA'} |",
        "",
    ]
    if g.get("summary"):
        lines += ["## RefSeq summary", "", g["summary"], ""]
    if p:
        lines += ["## Protein (UniProtKB)", "",
                  f"{p.get('protein_name')} ({p.get('accession')}), {p.get('length')} aa. "
                  f"Location: {', '.join(p.get('subcellular_location') or []) or 'NA'}. "
                  f"PDB entries: {p.get('pdb_count')}.", ""]
        if p.get("function"):
            fn = p["function"]
            lines += [fn if len(fn) < 1500 else fn[:1500] + " …", ""]
        if p.get("diseases"):
            lines += ["Disease associations (UniProt): " + "; ".join(
                f"{x['name']}" + (f" (MIM {x['omim']})" if x.get("omim") else "") for x in p["diseases"]), ""]
    if c:
        lines += ["## Constraint (gnomAD)", "",
                  f"pLI {_fmt(c.get('pLI'))} · LOEUF {_fmt(c.get('LOEUF'))} · o/e LoF {_fmt(c.get('oe_lof'))} "
                  f"({c.get('obs_lof')} observed / {_fmt(c.get('exp_lof'))} expected) · missense Z {_fmt(c.get('mis_z'))}", ""]
    if cv:
        lines += ["## ClinVar records (germline classification)", "",
                  f"Pathogenic {cv['pathogenic']} · Likely pathogenic {cv['likely_pathogenic']} · VUS {cv['vus']}", ""]
    unavailable = [(name, result) for name, result in d["components"].items() if result["status"] != "ok"]
    if unavailable:
        lines += ["## Data acquisition status", ""]
        for name, result in unavailable:
            message = " ".join(result["message"].splitlines())
            lines.append(f"- {name}: {result['status']}. {message}")
        lines.append("")
    lines += ["## Provenance", ""]
    if "generated_at" in provenance:
        lines += [f"Generated {provenance['generated_at']} by {provenance['server']}.", ""]
    else:
        lines += [f"Frozen with {provenance['server']}. See record.json for the source response digests.", ""]
    latest: dict[str, str] = {}
    for s in provenance["sources"]:
        latest[s["name"]] = max(latest.get(s["name"], ""), s.get("retrieved_at", ""))
    for name, when in sorted(latest.items()):
        lines.append(f"- {name}: retrieved {when}" if when else f"- {name}")
    lines.append("")
    return "\n".join(lines)


# ------------------------------------------------------------------- listing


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


# -------------------------------------------------------------------- skills


def _load_skills() -> list[dict]:
    root = pkg_resources.files("biomount") / "skills"
    skills = []
    for d in sorted(root.iterdir(), key=lambda p: p.name):
        if not d.is_dir() or not (d / "SKILL.md").is_file():
            continue
        files = []

        def walk(node, rel):
            for child in sorted(node.iterdir(), key=lambda p: p.name):
                r = f"{rel}/{child.name}" if rel else child.name
                if child.is_dir():
                    walk(child, r)
                elif not child.name.startswith("."):
                    text = child.read_text(encoding="utf-8")
                    data = text.encode()
                    files.append({
                        "uri": f"skill://{d.name}/{r}",
                        "text": text,
                        "mimeType": "text/markdown" if r.endswith(".md") else "text/plain",
                        "size": len(data),
                        "digest": "sha256:" + hashlib.sha256(data).hexdigest(),
                    })

        walk(d, "")
        skill_md = next(f for f in files if f["uri"].endswith(f"{d.name}/SKILL.md"))
        fm = _frontmatter(skill_md["text"])
        skills.append({"name": d.name, "uri": f"skill://{d.name}/SKILL.md", "frontmatter": fm, "files": files})
    return skills


def _frontmatter(text: str) -> dict:
    if not text.startswith("---"):
        return {}
    block = text.split("---", 2)[1]
    out = {}
    for line in block.strip().splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip().strip('"')
    return out


SKILLS = _load_skills()


def list_skills() -> list[dict]:
    return [
        {
            "uri": s["uri"],
            "frontmatter": s["frontmatter"],
            "resources": [{"uri": f["uri"], "size": f["size"], "digest": f["digest"], "mimeType": f["mimeType"]}
                          for f in s["files"]],
        }
        for s in SKILLS
    ]
