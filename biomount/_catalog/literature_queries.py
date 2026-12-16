"""PubMed discovery and captured Inciteful literature queries."""

from __future__ import annotations

from . import tools
from .assemblies import ToolInputError
from .fetch import Request
from .local import literature
from .tools import Text, int_arg, need, table


def pubmed_search(args):
    query = need(args, "query")
    n = int_arg(args, "max", 10, 1, 200)
    sort = args.get("sort") or "relevance"
    es = tools.fetch(Request(tools.ncbi("esearch.fcgi", db="pubmed", term=query, retmode="json", retmax=n, sort=sort),
                       "NCBI PubMed", input_class="S3", ttl=86400))["esearchresult"]
    ids = es.get("idlist", [])
    rows = []
    if ids:
        res = tools.fetch(Request(tools.ncbi("esummary.fcgi", db="pubmed", id=",".join(ids), retmode="json"), "NCBI PubMed", input_class="S3"))["result"]
        for i in ids:
            d = res.get(i)
            if not d:
                continue
            authors = [a.get("name") for a in d.get("authors", []) if a.get("authtype") == "Author"]
            doi = next((a.get("value") for a in d.get("articleids", []) if a.get("idtype") == "doi"), None)
            rows.append({
                "pmid": i,
                "title": d.get("title"),
                "journal": d.get("source"),
                "year": (d.get("pubdate") or "")[:4] or None,
                "first_author": authors[0] if authors else None,
                "last_author": authors[-1] if len(authors) > 1 else None,
                "n_authors": len(authors),
                "doi": doi,
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{i}/",
            })
    return table(rows, args.get("format"), tools.PUBMED_COLS, query=query, total_matches=int(es.get("count", 0)))


def _network_arg(args):
    try:
        return literature.network_name(need(args, "network"))
    except ValueError as exc:
        raise ToolInputError(str(exc)) from exc


def _paper_arg(value):
    try:
        return literature.paper_key(value)
    except ValueError as exc:
        raise ToolInputError(str(exc)) from exc


def literature_network(args):
    analysis = args.get("analysis", "important")
    if analysis not in literature.VIEWS:
        raise ToolInputError("unsupported Inciteful analysis")
    return literature.ranking(_network_arg(args), analysis, int_arg(args, "limit", 10, 1, 100))


def literature_paper(args):
    return literature.paper(_network_arg(args), _paper_arg(need(args, "paper")))


def literature_path(args):
    return literature.connection(_network_arg(args), _paper_arg(need(args, "from_paper")), _paper_arg(need(args, "to_paper")))


def literature_export(args):
    fmt = args.get("format", "bibtex")
    if fmt not in literature.MIME:
        raise ToolInputError("format must be bibtex or ris")
    ids = [_paper_arg(value) for value in need(args, "papers").splitlines() if value.strip()]
    if not 1 <= len(ids) <= 100:
        raise ToolInputError("supply 1–100 paper IDs")
    return Text(literature.citations(_network_arg(args), ids, fmt), literature.MIME[fmt])
