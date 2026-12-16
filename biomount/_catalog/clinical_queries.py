"""ClinVar and gnomAD observations for explicit gene or allele queries."""

from __future__ import annotations

import json
import re

from . import tools, variants
from .assemblies import ToolInputError, assembly_name, gnomad_selection
from .fetch import LocalMiss, NotFound, Request, UpstreamError
from .tools import int_arg, need, table
from .variants import parse_vcflike


def _clinvar_term(query: str) -> str:
    s = query.strip()
    if tools.RSID.match(s) or re.search(r":[cgnp]\.", s):
        return f'"{s}"'
    return s


def _clinvar_row(d: dict) -> dict:
    germ = d.get("germline_classification") or {}
    onc = d.get("oncogenicity_classification") or {}
    som = d.get("clinical_impact_classification") or {}
    vs = (d.get("variation_set") or [{}])[0]
    loc38 = next((l for l in vs.get("variation_loc", []) if l.get("assembly_name") == "GRCh38"), {})
    rs = next((f"rs{x['db_id']}" for x in vs.get("variation_xrefs", []) if x.get("db_source") == "dbSNP"), None)
    return {
        "accession": d.get("accession_version") or d.get("accession"),
        "title": d.get("title"),
        "genes": [g.get("symbol") for g in d.get("genes", [])],
        "variant_type": d.get("obj_type"),
        "germline_classification": germ.get("description") or None,
        "review_status": germ.get("review_status") or None,
        "conditions": [t.get("trait_name") for t in germ.get("trait_set", [])],
        "last_evaluated": (germ.get("last_evaluated") or "").split(" ")[0] or None,
        "oncogenicity": onc.get("description") or None,
        "somatic_clinical_impact": som.get("description") or None,
        "molecular_consequence": d.get("molecular_consequence_list"),
        "protein_change": d.get("protein_change") or None,
        "grch38_location": f"{loc38['chr']}:{loc38['start']}-{loc38['stop']}" if loc38 else None,
        "spdi": vs.get("canonical_spdi"),
        "dbsnp": rs,
        "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{d.get('uid')}/",
    }


def clinvar_search(args):
    query = need(args, "query")
    n = int_arg(args, "max", 20, 1, 200)
    ds = tools.selected("clinvar")
    term = re.fullmatch(r"([A-Z0-9][A-Z0-9.-]{0,30})(?:\[gene\])?", query, re.I | re.ASCII)
    if ds and term:
        count, rows = ds.lookup(term[1], n)
        return table(rows, args.get("format"), tools.CLINVAR_COLS, query=query, total_matches=count)
    es = tools.fetch(Request(tools.ncbi("esearch.fcgi", db="clinvar", term=_clinvar_term(query), retmode="json", retmax=n),
                       "NCBI ClinVar", input_class="S3", ttl=86400))["esearchresult"]
    ids = es.get("idlist", [])
    rows = []
    if ids:
        summ = tools.fetch(Request(tools.ncbi("esummary.fcgi", db="clinvar", id=",".join(ids), retmode="json"), "NCBI ClinVar", input_class="S3"))
        res = summ.get("result", {})
        rows = [_clinvar_row(res[i]) for i in res.get("uids", []) if i in res]
    return table(rows, args.get("format"), tools.CLINVAR_COLS, query=query, total_matches=int(es.get("count", 0)))


def _gnomad_id(v: str) -> tuple[str | None, str | None]:
    if tools.RSID.match(v.strip()):
        return None, v.strip().lower()
    p = parse_vcflike(v)
    if not p:
        raise ToolInputError("--variant must be chrom-pos-ref-alt (17-7674220-C-T) or an rsID")
    return f"{p[0]}-{p[1]}-{p[2]}-{p[3]}", None


def gnomad_variant(args):
    assembly, ds = gnomad_selection(args.get("build"), args.get("dataset"))
    item = need(args, "variant")
    from .local import sites
    slices = sites.installed(ds)
    normalization = {}
    explicit_spdi = variants.SPDI.fullmatch(item)
    if explicit_spdi or parse_vcflike(item):
        edit = variants.parse_edit(item, assembly)
        reference = tools.Sequence(edit.contig, online=bool(explicit_spdi) and not slices)
        identity = variants.identify(edit, reference)
        if explicit_spdi and slices and not tools.CONFIG.restricted and identity["status"] in ("local_miss", "reference_unavailable"):
            reference = tools.Sequence(edit.contig, online=True)
            identity = variants.identify(edit, reference)
        if identity["status"] in ("ref_mismatch", "no_change", "ambiguous_sequence"):
            raise ToolInputError("invalid allele for the selected reference: " + identity["status"])
        if identity.get("vrs_id"):
            item = variants.representative(identity, reference)
        elif explicit_spdi:
            if identity["status"] == "local_miss":
                raise LocalMiss()
            raise UpstreamError("reference context unavailable for the requested SPDI")
        normalization = tools._identity_fields(identity)
    vid, rsid = _gnomad_id(item)
    tools.current().data_versions.update(reference_assembly=assembly, gnomad_dataset=ds)
    selection = {"dataset": ds, "reference_assembly": assembly, "gnomad_dataset": ds, **normalization}
    if slices:
        value = sites.lookup(slices, selection, vid, rsid, partial=tools.CONFIG.restricted, with_sources=True)
        if value is not None:
            if value["found"] is None and set(value["coverage"].values()) == {"local_miss"}:
                raise LocalMiss("The selected gnomAD slices cannot establish this allele's frequency.",
                                coverage=value.get("coverage_details"))
            if rsid and value.get("found"):
                edit = variants.parse_edit(value["variant"], assembly)
                value.update(tools._identity_fields(variants.identify(edit, tools.Sequence(edit.contig))))
            return value
        if tools.CONFIG.restricted:
            raise LocalMiss("The selected gnomAD slices do not cover this allele or identifier.")
    sel = 'variantId: "%s"' % vid if vid else 'rsid: "%s"' % rsid
    pop = "ac an af homozygote_count filters faf95 { popmax popmax_population }"
    joint = "joint { ac an }" if ds.startswith("gnomad_r4") else ""
    query = "{ variant(%s, dataset: %s) { variant_id reference_genome rsids exome { %s } genome { %s } %s } }" % (sel, ds, pop, pop, joint)
    data = tools.fetch(Request(tools.GNOMAD, "gnomAD GraphQL", input_class="S2", audit_inputs=(need(args, "variant"),), body=json.dumps({"query": query}).encode()))
    if data.get("errors"):
        msg = "; ".join(e.get("message", "") for e in data["errors"])
        if all(e.get("message", "").lower().strip(" .") in ("variant not found", "variant not found in selected subset",
                                                            f"variant {vid or rsid} not found".lower())
               for e in data["errors"]):
            return {"variant": vid or rsid, **selection, "found": False, "message": msg}
        raise UpstreamError(f"gnomAD: {msg}")
    payload = data.get("data")
    if not isinstance(payload, dict) or "variant" not in payload:
        raise UpstreamError("gnomAD response omitted the requested variant field")
    v = payload["variant"]
    if v is None:
        return {"variant": vid or rsid, **selection, "found": False}
    if not isinstance(v, dict):
        raise UpstreamError("gnomAD returned an invalid variant record")
    if v.get("reference_genome") != assembly:
        raise UpstreamError(f"gnomAD returned an unconfirmed or different reference genome (expected {assembly})")
    if vid and v.get("variant_id") != vid:
        raise UpstreamError("gnomAD returned a different variant from the requested coordinates/alleles")
    if rsid and isinstance(v.get("variant_id"), str) and parse_vcflike(v["variant_id"]):
        returned = variants.parse_edit(v["variant_id"], assembly)
        selection.update(tools._identity_fields(variants.identify(returned, tools.Sequence(returned.contig))))
    if joint:
        counts = v.get("joint") or {}
        ac, an = counts.get("ac"), counts.get("an")
        method = "gnomad_joint"
    else:
        groups = [v[k] for k in ("exome", "genome") if v.get(k)]
        ac = sum(g["ac"] for g in groups) if groups and all(g.get("ac") is not None for g in groups) else None
        an = sum(g["an"] for g in groups) if groups and all(g.get("an") is not None for g in groups) else None
        method = "sum_of_reported_strata"
    return {
        "variant": v.get("variant_id"),
        **selection,
        "found": True,
        "reference_genome": v.get("reference_genome"),
        "rsids": v.get("rsids"),
        "exome": v.get("exome"),
        "genome": v.get("genome"),
        "combined": {"ac": ac, "an": an, "af": (ac / an) if ac is not None and an else None, "method": method},
        "url": f"https://gnomad.broadinstitute.org/variant/{v.get('variant_id')}?dataset={ds}",
    }


def gnomad_constraint(args):
    gene = need(args, "gene").upper()
    if not re.fullmatch(r"[A-Z0-9\-\.]+", gene):
        raise ToolInputError("invalid gene symbol")
    ref = assembly_name(args.get("build"))
    tools.current().data_versions.update(reference_assembly=ref, gnomad_constraint_release=None)
    ds = tools.selected("gnomad-constraint") if ref == "GRCh38" else None
    if ds:
        count, rows = ds.lookup(gene, 2)
        if count > 1:
            raise LocalMiss("Multiple canonical transcripts for this symbol in the selected constraint release.")
        tools.current().data_versions["gnomad_constraint_release"] = ds.meta["release"]
        if rows:
            return {**rows[0], "gnomad_constraint_release": ds.meta["release"]}
        return {"gene": gene, "found": False, "reference_genome": ref, "gnomad_constraint_release": ds.meta["release"]}
    fields = "pli oe_lof oe_lof_lower oe_lof_upper oe_mis mis_z syn_z exp_lof obs_lof exp_mis obs_mis"
    query = '{ gene(gene_symbol: "%s", reference_genome: %s) { gene_id symbol reference_genome gnomad_constraint { %s } } }' % (gene, ref, fields)
    data = tools.fetch(Request(tools.GNOMAD, "gnomAD GraphQL", input_class=tools.gene_class(gene), body=json.dumps({"query": query}).encode()))
    if data.get("errors"):
        messages = [e.get("message", "") for e in data["errors"]]
        if all(message.lower().strip(" .") in {"gene not found", f"gene {gene.lower()} not found"}
               for message in messages):
            raise NotFound(f"gnomAD: no gene matches {gene}")
        raise UpstreamError("gnomAD: " + "; ".join(messages))
    g = (data.get("data") or {}).get("gene") or {}
    c = g.get("gnomad_constraint") or {}
    if c and g.get("reference_genome") != ref:
        raise UpstreamError(f"gnomAD constraint record has an unconfirmed or different assembly (expected {ref})")
    return {
        "gene": g.get("symbol", gene),
        "found": bool(c),
        "ensembl_gene_id": g.get("gene_id"),
        "reference_genome": ref,
        "gnomad_constraint_release": None,
        "pLI": c.get("pli"),
        "LOEUF": c.get("oe_lof_upper"),
        "oe_lof": c.get("oe_lof"),
        "oe_lof_ci90": [c.get("oe_lof_lower"), c.get("oe_lof_upper")],
        "obs_lof": c.get("obs_lof"),
        "exp_lof": c.get("exp_lof"),
        "oe_mis": c.get("oe_mis"),
        "mis_z": c.get("mis_z"),
        "syn_z": c.get("syn_z"),
        "note": "Interpret constraint with its release, confidence interval and gene context.",
    }
