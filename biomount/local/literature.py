"""Versioned projections of bounded Inciteful graph results and bibliographies."""

from __future__ import annotations

import gzip
import json
import re
import sqlite3
import tempfile
from contextlib import closing, contextmanager
from pathlib import Path

from ..fetch import LocalMiss

FORMAT = "biomount.inciteful.v1"
ENDPOINT = "https://incitefulmed.com/academic/mcp"
VIEWS = ("similar", "network_similar", "important", "reviews", "recent", "references", "citations")
MIME = {"bibtex": "application/x-bibtex", "ris": "application/x-research-info-systems"}
WORK = re.compile(r"W[1-9][0-9]{0,19}")
METADATA = ("openalex_id", "doi", "title", "year", "venue", "authors", "author_count", "type",
            "version", "is_retracted", "cited_by_count", "pmid", "pmcid", "best_oa", "inciteful_url")


def network_name(value):
    from ..projects import WINDOWS_DEVICES
    if (not isinstance(value, str) or not re.fullmatch(r"[a-z0-9][a-z0-9-]{0,79}", value)
            or value.upper() in WINDOWS_DEVICES):
        raise ValueError("network must be a lowercase ASCII slug (1–80 characters)")
    return value


def paper_key(value):
    if not isinstance(value, str):
        raise ValueError("expected a paper identifier")
    value = value.strip().lower()
    for prefix in ("https://openalex.org/", "https://doi.org/", "https://pubmed.ncbi.nlm.nih.gov/",
                   "https://pmc.ncbi.nlm.nih.gov/articles/", "doi:", "pmid:", "pmcid:"):
        if value.startswith(prefix):
            value = value[len(prefix):].strip()
            break
    if not value.startswith("10."):
        value = value.rstrip("/")
    if not re.fullmatch(r"(?:w[1-9][0-9]{0,19}|(?:pmc)?[1-9][0-9]{0,11}|10\.[0-9]{4,9}/[^\s\x00-\x1f]+)", value):
        raise ValueError("expected an OpenAlex ID, DOI, PMID or PMCID")
    return value


def work(value):
    if not isinstance(value, str) or not WORK.fullmatch(value):
        raise ValueError("expected a canonical OpenAlex work ID in the captured result")
    return value


def row_id(row):
    # OpenAlex-backed references/citations use openalex_id; graph rows use paper_id.
    key = work(row.get("paper_id", row.get("openalex_id")))
    if "openalex_id" in row and row["openalex_id"] != key:
        raise ValueError("conflicting OpenAlex identifiers in the same row")
    return key


def compact(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _read(path):
    with path.open("rb") as stream:
        zipped = stream.read(2) == b"\x1f\x8b"
    with (gzip.open if zipped else open)(path, "rt", encoding="utf-8-sig") as stream:
        bundle = json.load(stream)
    if not isinstance(bundle, dict) or bundle.get("format") != FORMAT or not isinstance(bundle.get("networks"), list) or not bundle["networks"]:
        raise ValueError(f"expected a {FORMAT} bundle containing networks")
    return bundle["networks"]


def install(files, release):
    from . import _install
    if len(files) == 1:
        return _install("inciteful", release, files[0], ENDPOINT, None, False)
    networks = [net for file in files for net in _read(file)]
    with tempfile.TemporaryDirectory() as tmp:
        merged = Path(tmp) / "source.json"
        merged.write_text(compact({"format": FORMAT, "networks": networks}) + "\n", encoding="utf-8")
        return _install("inciteful", release, merged, ENDPOINT, None, False)


def _rows(reply):
    if (not isinstance(reply, dict) or not isinstance(reply.get("rows"), list)
            or not isinstance(reply.get("truncated"), bool)):
        raise ValueError("expected Inciteful structured results with rows and truncation status")
    return reply["rows"]


def _graph_header(reply, tool):
    _rows(reply)
    prov = reply["provenance"]
    ids = list(dict.fromkeys(work(s["openalex_id"]) for s in prov["seeds"]))
    if (prov.get("tool") != tool or not isinstance(prov.get("method"), str)
            or not isinstance(prov.get("graph"), dict) or "graph_snapshot" not in prov
            or not isinstance(prov.get("retrieved_at"), str)):
        raise ValueError("invalid Inciteful graph provenance")
    header = {"upstream": prov, "provider_truncated": reply["truncated"], "inciteful_url": reply.get("inciteful_url"),
              "diagnostics": reply.get("diagnostics", {})}
    return ids, header


def _index_paths(db, name, reply, papers):
    endpoints, header = _graph_header(reply, "connect_papers")
    if len(endpoints) != 2:
        raise ValueError("a captured connection needs two distinct endpoints")
    for key in endpoints:
        papers.setdefault(key, {})
    nodes = {row_id(row): row for row in reply["rows"]}
    for key, row in nodes.items():
        if not papers.get(key):
            papers[key] = row
    paths, edges = reply["paths"], reply["edges"]
    if not isinstance(paths, list) or not isinstance(edges, list):
        raise ValueError("invalid Inciteful paths or edges")
    links = {frozenset((work(e["citing"]), work(e["cited"]))) for e in edges}
    if any(not link <= nodes.keys() for link in links):
        raise ValueError("citation edge missing paper metadata")
    for path in paths:
        if (not isinstance(path, list) or len(path) < 2 or [path[0], path[-1]] != endpoints
                or any(frozenset(pair) not in links for pair in zip(path, path[1:]))):
            raise ValueError("path lacks matching endpoints or an explicit citation edge")
    if header["upstream"].get("hops", []) != [len(path) - 1 for path in paths]:
        raise ValueError("upstream hop counts disagree with captured paths")
    a, b = sorted(endpoints)
    value = {**header, "from_paper": endpoints[0], "to_paper": endpoints[1], "paths": paths,
             "edges": edges, "rows": reply["rows"]}
    db.execute("INSERT INTO connections VALUES (?,?,?,?)", (name, a, b, compact(value)))


def _index_publications(db, name, batches, papers):
    metadata, requested, gaps = {}, set(), {}
    for batch in batches:
        ids = [work(v) for v in batch["ids"]]
        if not ids or len(ids) != len(set(ids)) or requested.intersection(ids) or not set(ids) <= papers.keys():
            raise ValueError("publication batches must contain distinct captured paper IDs")
        requested.update(ids)
        for kind in ("papers", *MIME):
            reply = batch[kind]
            rows = _rows(reply)
            if kind in MIME and reply.get("format") != kind:
                raise ValueError("mismatched citation export format")
            found = set()
            for row in rows:
                key = work(row["openalex_id"])
                if key not in ids or key in found:
                    raise ValueError("unexpected or duplicate bibliographic ID")
                found.add(key)
                if kind == "papers":
                    if row.get("is_retracted") is not None and not isinstance(row["is_retracted"], bool):
                        raise ValueError("invalid retraction status")
                    metadata[key] = {k: row.get(k) for k in METADATA}
                else:
                    if not isinstance(row["entry"], str) or not row["entry"].strip():
                        raise ValueError("empty citation entry")
                    db.execute("INSERT INTO entries VALUES (?,?,?,?)", (name, key, kind, row["entry"]))
            missing = {work(item["input"]): item["reason"] for item in reply["unresolved"]}
            if not missing.keys() <= set(ids) - found:
                raise ValueError("invalid unresolved publication ID")
            for key in ids:
                if key not in found:
                    gaps.setdefault(key, {})[kind] = missing.get(key, "truncated" if reply["truncated"] else "not_returned")
    for pos, (key, graph_row) in enumerate(papers.items()):
        row = metadata.get(key, {"openalex_id": key, "title": graph_row.get("title"), "doi": graph_row.get("doi"),
                                 "is_retracted": None, "cited_by_count": None, "type": None, "version": None})
        if key not in requested:
            gaps[key] = dict.fromkeys(("papers", *MIME), "not_requested")
        db.execute("INSERT INTO records VALUES (?,?,?,?,?)", (name, key, pos, int(key in metadata), compact(row)))
        aliases = {paper_key(v) for v in (key, graph_row.get("doi"), row.get("doi"), row.get("pmid"), row.get("pmcid")) if v}
        db.executemany("INSERT INTO aliases VALUES (?,?,?)", [(name, alias, key) for alias in sorted(aliases)])
    return gaps


def _bibtex_keys(db, name):
    # Inciteful disambiguates keys within each export request. A network may span many requests.
    entries = []
    for key, entry in db.execute("SELECT id,entry FROM entries JOIN records USING(net,id) "
                                 "WHERE net=? AND format='bibtex' ORDER BY pos", (name,)):
        match = re.match(r"@\w+\s*\{\s*([^,\s]+),", entry)
        if not match:
            raise ValueError(f"invalid BibTeX entry for {key}")
        entries.append((key, entry, match))
    reserved = {m[1].casefold() for _, _, m in entries}
    used, changes = set(), {}
    for key, entry, match in entries:
        original = match[1]
        if original.casefold() in used:
            replacement = original + "_" + key
            while replacement.casefold() in reserved:
                replacement += "_"
            reserved.add(replacement.casefold())
            value = entry[:match.start(1)] + replacement + entry[match.end(1):]
            db.execute("UPDATE entries SET entry=? WHERE net=? AND id=? AND format='bibtex'", (value, name, key))
            changes[key] = {"provider_key": original, "export_key": replacement}
        used.add(original.casefold())
    return changes


def _index_network(db, net):
    name = network_name(net["name"])
    seeds = [work(v) for v in net["seeds"]]
    rankings = net["rankings"]
    if (not seeds or len(seeds) != len(set(seeds)) or not isinstance(rankings, dict)
            or not rankings or not rankings.keys() <= set(VIEWS)):
        raise ValueError("expected distinct seed papers and supported Inciteful rankings")
    papers = dict.fromkeys(seeds, {})
    for view, reply in rankings.items():
        tool = "find_similar_papers" if view == "similar" else "explore_citation_network"
        ids, header = _graph_header(reply, tool)
        analysis = "similar" if view == "network_similar" else view
        if set(ids) != set(seeds) or (view != "similar" and reply.get("analysis") != analysis):
            raise ValueError("ranking provenance disagrees with network seeds or analysis")
        header["captured_count"] = len(reply["rows"])
        db.execute("INSERT INTO views VALUES (?,?,?)", (name, view, compact(header)))
        for rank, row in enumerate(reply["rows"], 1):
            key = row_id(row)
            papers.setdefault(key, row)
            db.execute("INSERT INTO ranked VALUES (?,?,?,?,?)", (name, view, rank, key, compact(row)))
    for reply in net["connections"]:
        _index_paths(db, name, reply, papers)
    gaps = _index_publications(db, name, net["publications"], papers)
    summary = {"network": name, "seeds": seeds, "scope": "captured_results", "captured_papers": len(papers),
               "publication_gaps": gaps, "views": sorted(rankings)}
    changed = _bibtex_keys(db, name)
    if changed:
        summary["bibtex_key_changes"] = changed
    db.execute("INSERT INTO networks VALUES (?,?)", (name, compact(summary)))


def build(source, index):
    networks = _read(source)
    with closing(sqlite3.connect(index)) as db:
        db.executescript("""
            CREATE TABLE networks(name TEXT PRIMARY KEY, data TEXT) WITHOUT ROWID;
            CREATE TABLE views(net TEXT, view TEXT, data TEXT, PRIMARY KEY(net,view)) WITHOUT ROWID;
            CREATE TABLE ranked(net TEXT, view TEXT, rank INTEGER, id TEXT, data TEXT,
                                PRIMARY KEY(net,view,rank), UNIQUE(net,view,id)) WITHOUT ROWID;
            CREATE TABLE records(net TEXT, id TEXT, pos INTEGER, resolved INTEGER, data TEXT, PRIMARY KEY(net,id)) WITHOUT ROWID;
            CREATE TABLE aliases(net TEXT, term TEXT, id TEXT, PRIMARY KEY(net,term,id)) WITHOUT ROWID;
            CREATE TABLE connections(net TEXT, a TEXT, b TEXT, data TEXT, PRIMARY KEY(net,a,b)) WITHOUT ROWID;
            CREATE TABLE entries(net TEXT, id TEXT, format TEXT, entry TEXT, PRIMARY KEY(net,id,format)) WITHOUT ROWID;
        """)
        try:
            for network in networks:
                _index_network(db, network)
        except (KeyError, TypeError, AttributeError, sqlite3.IntegrityError) as exc:
            raise ValueError(f"invalid or duplicate Inciteful capture: {exc}") from exc
        db.commit()


@contextmanager
def _network(name):
    from . import selected
    network_name(name)
    ds = selected("inciteful", local_only=True)
    if ds is None:
        raise LocalMiss("Import an Inciteful bundle with 'biomount data import-inciteful'.")
    with closing(ds.connect()) as db:
        row = db.execute("SELECT data FROM networks WHERE name=?", (name,)).fetchone()
        if row is None:
            raise LocalMiss("This network is absent from the selected Inciteful release.")
        yield ds, db, json.loads(row[0])


def available(names=None):
    from . import selected
    ds = selected("inciteful", local_only=True)
    if ds is None:
        return []
    with closing(ds.connect()) as db:
        result = []
        for name, raw in db.execute("SELECT name,data FROM networks ORDER BY name"):
            if names is None or name in names:
                summary = json.loads(raw)
                result.append({k: summary[k] for k in ("network", "seeds", "views", "captured_papers")})
        return result


def _resolve(db, name, ident):
    rows = db.execute("SELECT id FROM aliases WHERE net=? AND term=? LIMIT 2", (name, paper_key(ident))).fetchall()
    if len(rows) != 1:
        raise LocalMiss("No unique paper matches this identifier in the selected network.")
    return rows[0][0]


def _ranking(db, name, view, limit):
    row = db.execute("SELECT data FROM views WHERE net=? AND view=?", (name, view)).fetchone()
    if row is None:
        raise LocalMiss("This ranking was not captured for the selected network.")
    records = db.execute("SELECT r.rank, r.data, p.data, p.resolved FROM ranked r JOIN records p USING(net,id) "
                         "WHERE r.net=? AND r.view=? ORDER BY r.rank LIMIT ?", (name, view, limit))
    rows = []
    for rank, raw, meta, resolved in records:
        paper = json.loads(meta)
        status = {key: paper.get(key) for key in ("is_retracted", "type", "version", "cited_by_count")}
        rows.append({**json.loads(raw), "paper_id": paper["openalex_id"], "rank": rank,
                     "bibliographic_metadata": {**status, "resolved": bool(resolved)}})
    return {**json.loads(row[0]), "analysis": view, "rows": rows, "returned_count": len(rows)}


def ranking(name, view, limit):
    with _network(name) as (ds, db, summary):
        result = {"network": name, "scope": summary["scope"], "seeds": summary["seeds"], **_ranking(db, name, view, limit)}
        ds.record(result)
        return result


def paper(name, ident):
    with _network(name) as (ds, db, summary):
        key = _resolve(db, name, ident)
        resolved, raw = db.execute("SELECT resolved,data FROM records WHERE net=? AND id=?", (name, key)).fetchone()
        result = {"network": name, "metadata_resolved": bool(resolved), "paper": json.loads(raw),
                  "gaps": summary["publication_gaps"].get(key, {})}
        ds.record(result)
        return result


def connection(name, first, last):
    with _network(name) as (ds, db, _):
        a, b = (_resolve(db, name, value) for value in (first, last))
        row = db.execute("SELECT data FROM connections WHERE net=? AND a=? AND b=?", (name, *sorted((a, b)))).fetchone()
        if row is None:
            raise LocalMiss("No connection query for this pair was captured in the selected network.")
        result = json.loads(row[0])
        if a != result["from_paper"]:
            result["paths"] = [path[::-1] for path in result["paths"]]
        result.update(network=name, from_paper=a, to_paper=b)
        ds.record(result)
        return result


def _join_entries(entries):
    return "\n\n".join(entries) + "\n" if entries else ""


def citations(name, ids, fmt):
    if fmt not in MIME:
        raise ValueError("citation format must be bibtex or ris")
    with _network(name) as (ds, db, summary):
        keys = list(dict.fromkeys(_resolve(db, name, value) for value in ids))
        entries = []
        for key in keys:
            row = db.execute("SELECT entry FROM entries WHERE net=? AND id=? AND format=?", (name, key, fmt)).fetchone()
            if row is None:
                raise LocalMiss(f"{fmt} entry unavailable for {key} in this capture.")
            entries.append(row[0])
        observed = {"network": name, "format": fmt, "ids": keys, "entries": entries}
        if fmt == "bibtex" and "bibtex_key_changes" in summary:
            observed["bibtex_key_changes"] = {k: v for k, v in summary["bibtex_key_changes"].items() if k in keys}
        ds.record(observed)
        return _join_entries(entries)


def project_files(name):
    with _network(name) as (ds, db, summary):
        record = {**summary, "rankings": {v: _ranking(db, name, v, -1) for v in summary["views"]},
                  "connections": [json.loads(row[0]) for row in db.execute(
                      "SELECT data FROM connections WHERE net=? ORDER BY a,b", (name,))],
                  "papers": [json.loads(row[0]) for row in db.execute(
                      "SELECT data FROM records WHERE net=? ORDER BY pos", (name,))]}
        exports = {}
        for fmt in MIME:
            rows = db.execute("SELECT entry FROM entries JOIN records USING(net,id) WHERE net=? AND format=? ORDER BY pos",
                              (name, fmt))
            exports[fmt] = _join_entries([row[0] for row in rows])
        value = {"record": record, **exports}
        ds.record(value)
        return value
