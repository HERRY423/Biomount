"""Index the publication and correction metadata of an independently supplied PubMed release."""

import gzip
import json
import re
import sqlite3
from contextlib import closing
from xml.etree import ElementTree

from . import selected


def pmid(value):
    match = re.fullmatch(r"(?:PMID:\s*|https://pubmed\.ncbi\.nlm\.nih\.gov/)?([1-9][0-9]{0,8})/?",
                         str(value).strip(), re.IGNORECASE)
    if not match:
        raise ValueError("expected a numeric PubMed identifier (PMID)")
    return match[1]


def build(source, index):
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rb") as stream, closing(sqlite3.connect(index)) as db:
        db.execute("CREATE TABLE records (id TEXT PRIMARY KEY, data TEXT NOT NULL) WITHOUT ROWID")
        try:
            events = ElementTree.iterparse(stream, events=("start", "end"))
            _, root = next(events)
            if root.tag != "PubmedArticleSet":
                raise ValueError("expected a PubMed PubmedArticleSet")
            for event, node in events:
                if event != "end" or node.tag != "PubmedArticle":
                    continue
                citation = node.find("MedlineCitation")
                ident = pmid(citation.findtext("PMID") if citation is not None else "")
                types = [el.text for el in citation.findall("Article/PublicationTypeList/PublicationType") if el.text]
                links = [{"type": el.get("RefType"), "pmid": el.findtext("PMID")}
                         for el in citation.findall("CommentsCorrectionsList/CommentsCorrections")]
                title = citation.find("Article/ArticleTitle")
                retracted = "Retracted Publication" in types or any(link["type"] == "RetractionIn" for link in links)
                row = {"pmid": ident, "title": "".join(title.itertext()) if title is not None else None,
                       "publication_types": types, "corrections": links,
                       "is_retracted": True if retracted else False if types else None}
                db.execute("INSERT INTO records VALUES (?,?)", (ident, json.dumps(row, sort_keys=True)))
                root.clear()
        except (ElementTree.ParseError, StopIteration, sqlite3.IntegrityError) as exc:
            raise ValueError("invalid or duplicate PubMed article in release") from exc
        if not db.execute("SELECT 1 FROM records LIMIT 1").fetchone():
            raise ValueError("no PubMed articles in release")
        db.commit()


def record(ident):
    ds = selected("pubmed-records")
    row = None
    if ds:
        with closing(ds.connect()) as db:
            row = db.execute("SELECT data FROM records WHERE id=?", (ident,)).fetchone()
    value = {"papers": [json.loads(row[0])] if row else [], "status": "ok" if row else "local_miss"}
    if ds:
        ds.record({"pmid": ident, **value})
    return value
