"""Gene evidence aggregation and Markdown rendering."""

from __future__ import annotations

from .config import CONFIG
from .local import selected
from .local_knowledge import prefer_snapshot
from .policy import PolicyDenied
from .clinvar_index import gene_counts
from .fetch import LocalMiss, NotFound, Request, UpstreamError, fetch, ncbi, parallel, redact_credentials
from .tools import gene_record, gnomad_constraint, protein_lookup


class ResourceNotFound(KeyError):
    pass


def gene_dossier(symbol: str, build=None) -> dict:
    sym = symbol.upper()
    if prefer_snapshot():
        from .assemblies import assembly_name
        from .local_knowledge import frozen_record
        frozen = frozen_record("gene", sym, assembly_name(build))
        if frozen is not None:
            return frozen

    clinvar_db = selected("clinvar")
    variant_db = selected("clinvar-variants")

    def clinvar_counts():
        if clinvar_db:
            counts = gene_counts(clinvar_db.index, sym)
            clinvar_db.record(counts)
            return counts
        if variant_db:
            from .assemblies import assembly_name
            from .clinvar_variants import gene_counts_with_coverage
            return gene_counts_with_coverage(variant_db, sym, assembly_name(build))
        if CONFIG.clinvar_index:
            return gene_counts(CONFIG.clinvar_index, sym)
        counts = {}
        for label, prop in (("pathogenic", "clinsig pathogenic"), ("likely_pathogenic", "clinsig likely pathogenic"),
                            ("vus", "clinsig vus")):
            d = fetch(Request(ncbi("esearch.fcgi", db="clinvar", term=f'{sym}[gene] AND "{prop}"[Properties]',
                                   retmode="json", retmax=0), "NCBI ClinVar", input_class="S3", ttl=CONFIG.clinvar_counts_ttl_s))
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
    if variant_db and not clinvar_db and not isinstance(clinvar, Exception):
        clinvar, complete = clinvar
        if not complete:
            statuses["clinvar_counts"] = {
                "status": "partial", "scope": "selection",
                "message": "Counts cover only the supplied ClinVar selection. Zero does not establish absence in the release."}
    parts = {"protein": prot, "gnomad_constraint": constraint, "clinvar_counts": clinvar}
    for name, result in parts.items():
        if isinstance(result, Exception):
            if isinstance(result, LocalMiss):
                status = "local_miss"
            elif isinstance(result, PolicyDenied):
                status = "policy_denied"
            elif isinstance(result, NotFound):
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
            statuses.setdefault(name, {"status": "ok"})
            if result.get("components"):
                statuses[name]["components"] = result["components"]
    if parts["protein"]:
        keys = ("accession", "protein_name", "length", "function", "subcellular_location", "diseases",
                "pdb_count", "alphafold", "url")
        parts["protein"] = {key: parts["protein"].get(key) for key in keys}
    if parts["gnomad_constraint"]:
        keys = ("transcript", "pLI", "LOEUF", "oe_lof", "mis_z", "obs_lof", "exp_lof", "reference_genome", "gnomad_constraint_release")
        parts["gnomad_constraint"] = {key: parts["gnomad_constraint"].get(key) for key in keys}
    return {"gene": gene, **parts, "components": statuses,
            "clinvar_count_method": ("variant_summary_exact_class" if clinvar_db else
                                    "variant_summary_assembly_exact_class" if variant_db else
                                    "variant_summary_exact_class" if CONFIG.clinvar_index else "entrez_properties")}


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
        f"(strand {loc.get('strand')}), {g.get('cytoband') or ''} |" if loc.get("chrom") else
        f"| Location | {g.get('cytoband') or 'NA'} |",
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
        scope = " in the supplied selection" if d["components"].get("clinvar_counts", {}).get("scope") == "selection" else ""
        lines += [f"## ClinVar records{scope} (germline classification)", "",
                  f"Pathogenic {cv['pathogenic']} · Likely pathogenic {cv['likely_pathogenic']} · VUS {cv['vus']}", ""]
        if d.get("clinvar_count_method") == "variant_summary_exact_class":
            lines += ["Source: local ClinVar variant_summary, unique VariationIDs per gene and exact class.", ""]
        elif d.get("clinvar_count_method") == "variant_summary_assembly_exact_class":
            lines += ["Local ClinVar variant_summary counts distinct VariationIDs for this gene, assembly and exact class.", ""]
    unavailable = [(name, result) for name, result in d["components"].items() if result["status"] != "ok"]
    if unavailable:
        lines += ["## Data acquisition status", ""]
        for name, result in unavailable:
            message = " ".join(result["message"].splitlines())
            lines.append(f"- {name}: {result['status']}. {message}")
        lines.append("")
    lines += ["## Provenance", ""]
    if provenance.get("artifact") == "local_gene_catalog":
        lines += ["Materialized from the releases listed in record.json.", ""]
    elif "generated_at" in provenance:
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
