"""Human gene records, identifier resolution and search."""

from __future__ import annotations

import re

from . import local_knowledge, policy, tools
from .assemblies import assembly_name
from .fetch import LocalMiss, NotFound, Request, UpstreamError, q
from .tools import int_arg, need, table


def _mygene_query(term: str) -> str:
    t = term.strip()
    if re.fullmatch(r"ENSG\d+(\.\d+)?", t, re.I):
        return f"ensembl.gene:{t.split('.')[0].upper()}"
    if t.isdigit():
        return f"entrezgene:{t}"
    if re.fullmatch(r"HGNC:\d+", t, re.I):
        return f"HGNC:{t.split(':')[1]}"
    return f"symbol:{t}"


def gene_record(gene: str, build: str | None = None) -> dict:
    if local_knowledge.has_local_genes():
        assembly = assembly_name(build)
        frozen = local_knowledge.frozen_record("gene", gene.upper(), assembly)
        if frozen:
            return frozen["gene"]
        try:
            identity = local_knowledge.lookup(gene)
        except LocalMiss:
            if tools.CONFIG.restricted and not (policy.current().public_ids and policy.current().mode == "private"):
                raise
        else:
            if identity["symbol"] != gene.upper():
                frozen = local_knowledge.frozen_record("gene", identity["symbol"], assembly)
            if frozen:
                return frozen["gene"]
            dataset = tools.selected("mane") if assembly == "GRCh38" else None
            mane = dataset.lookup(identity["hgnc_id"])[1] if dataset else []
            spans = tools.selected("gene-spans:GRCh38") if assembly == "GRCh38" else None
            ensg = identity.get("ensembl_gene_id")
            locations = spans.lookup(ensg)[1] if spans and ensg else []
            location = locations[0] if len(locations) == 1 else {
                "assembly": assembly, "chrom": None, "start": None, "end": None, "strand": None}
            tools.current().data_versions["reference_assembly"] = assembly
            summary = None
            summary_state = "not_local"
            symbol = identity["symbol"]
            if policy.current().public_ids and tools.gene_class(symbol) == "S0":
                req = Request(q("https://mygene.info/v3/query", q=_mygene_query(symbol), species="human",
                                fields="symbol,summary", size=1), "MyGene.info", input_class="S0")
                try:
                    hits = tools.fetch(req).get("hits") or []
                    if hits and hits[0].get("symbol") == symbol:
                        summary = hits[0].get("summary")
                    summary_state = "ok" if summary else "not_found"
                except UpstreamError:
                    summary_state = "upstream_error"
            return {**identity, "location": location, "locations": locations,
                    "biotype": None, "canonical_transcript": None, "transcript_count": None,
                    "summary": summary, "mane": mane, "components": {"refseq_summary": {"status": summary_state},
                    "mane": {"status": ("ok" if mane else "not_found") if dataset else "not_local"}}}
    base = tools.ensembl(build)
    hits = tools.fetch(
        Request(
            q(
                "https://mygene.info/v3/query",
                q=_mygene_query(gene),
                species="human",
                fields=tools.MYGENE_FIELDS,
                size=1,
            ),
            "MyGene.info", input_class=tools.gene_class(gene),
        )
    ).get("hits", [])
    if not hits:
        raise NotFound(f"no human gene matches {gene!r}")
    h = hits[0]
    ens = h.get("ensembl")
    if isinstance(ens, list):
        ens = ens[0]
    ensg = (ens or {}).get("gene")
    lookup = None
    if ensg:
        lookup = tools.try_fetch(
            Request(
                q(f"{base}/lookup/id/{ensg}", expand=1, mane=1),
                "Ensembl REST", input_class=tools.gene_class(ensg),
                headers={"Content-Type": "application/json"},
            )
        )
    if lookup and lookup.get("assembly_name") not in (None, assembly_name(build)):
        raise UpstreamError("Ensembl gene record belongs to a different reference assembly")
    canonical, mane = None, []
    if lookup:
        for t in lookup.get("Transcript", []):
            if t.get("is_canonical"):
                canonical = f"{t['id']}.{t.get('version')}" if t.get("version") else t["id"]
            for m in t.get("MANE") or []:
                mane.append(
                    {
                        "type": m.get("type"),
                        "ensembl_transcript": f"{m['id']}.{m.get('version')}",
                        "refseq_transcript": m.get("refseq_match"),
                    }
                )
    sp = (h.get("uniprot") or {}).get("Swiss-Prot")
    alias = h.get("alias") or []
    return {
        "symbol": h.get("symbol"),
        "name": h.get("name"),
        "aliases": alias if isinstance(alias, list) else [alias],
        "type": h.get("type_of_gene"),
        "entrez_id": h.get("entrezgene"),
        "hgnc_id": f"HGNC:{h['HGNC']}" if h.get("HGNC") else None,
        "omim_id": h.get("MIM"),
        "ensembl_gene_id": ensg,
        "uniprot_swissprot": sp if isinstance(sp, list) else ([sp] if sp else []),
        "cytoband": h.get("map_location"),
        "location": {
            "assembly": "GRCh37" if (build or "").upper() == "GRCH37" else "GRCh38",
            "chrom": lookup.get("seq_region_name") if lookup else None,
            "start": lookup.get("start") if lookup else None,
            "end": lookup.get("end") if lookup else None,
            "strand": lookup.get("strand") if lookup else None,
        },
        "biotype": lookup.get("biotype") if lookup else None,
        "canonical_transcript": canonical,
        "mane": mane,
        "transcript_count": len(lookup.get("Transcript", [])) if lookup else None,
        "summary": h.get("summary"),
    }


def gene_search(args):
    term = need(args, "query")
    size = int_arg(args, "size", 10, 1, 100)
    if local_knowledge.has_local_genes():
        try:
            hits = local_knowledge.search(term, size)
        except LocalMiss:
            if tools.CONFIG.restricted:
                raise
        else:
            return table(hits, args.get("format"), tools.GENE_SEARCH_COLS, query=term, scope="local_gene_identity")
    hits = tools.fetch(
        Request(
            q(
                "https://mygene.info/v3/query",
                q=term,
                species="human",
                fields="symbol,name,entrezgene,ensembl.gene,type_of_gene,map_location",
                size=size,
            ),
            "MyGene.info", input_class="S3",
        )
    ).get("hits", [])
    rows = []
    for h in hits:
        ens = h.get("ensembl")
        if isinstance(ens, list):
            ens = ens[0]
        rows.append(
            {
                "symbol": h.get("symbol"),
                "name": h.get("name"),
                "entrez_id": h.get("entrezgene"),
                "ensembl_gene_id": (ens or {}).get("gene"),
                "type": h.get("type_of_gene"),
                "cytoband": h.get("map_location"),
                "score": round(h.get("_score", 0), 3),
            }
        )
    return table(rows, args.get("format"), tools.GENE_SEARCH_COLS, query=term)
