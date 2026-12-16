"""Fetch fresh inputs for the fixed, public APP sentinel before entering the offline job."""

import argparse
import gzip
from http.client import HTTPException, IncompleteRead
import json
from pathlib import Path
import sys
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from xml.etree import ElementTree

from prepare import EUTILS, clinvar_record, gnomad_exome, mane_rows

LIMIT = 4 << 20
BACKOFF = (2, 5, 15)
INPUTS = {
    "clinvar-current.xml.gz": (f"{EUTILS}?db=clinvar&rettype=vcv&id=VCV000018088", None),
    "ensembl-app.json.gz": ("https://rest.ensembl.org/lookup/id/ENSG00000142192?expand=1;mane=1", None),
    "gnomad.json": ("https://gnomad.broadinstitute.org/api", {
        "query": '{ variant(variantId:"21-25891784-C-T",dataset:gnomad_r4){variant_id exome{ac an af} genome{ac an af}}}'}),
    "pubmed.xml": (f"{EUTILS}?db=pubmed&id=1671712&retmode=xml", None),
}


def fetch(name):
    url, body = INPUTS[name]
    accept = "application/xml, text/xml" if ".xml" in name else "application/json"
    headers = {"Accept": accept, "User-Agent": "Biomount-public-APP-monitor/1"}
    if body:
        headers["Content-Type"] = "application/json"
    for attempt in range(len(BACKOFF) + 1):
        # Ensembl also supports an explicit JSON query parameter for the same gene and expansion.
        endpoint = url + ";content-type=application/json" if attempt and name == "ensembl-app.json.gz" else url
        request = Request(endpoint, data=json.dumps(body).encode() if body else None, headers=headers)
        try:
            with urlopen(request, timeout=60) as response:
                if getattr(response, "status", 200) != 200:
                    raise ValueError(f"{name} did not return a complete response")
                size = getattr(response, "headers", {}).get("Content-Length")
                raw = response.read(LIMIT + 1)
                if size and len(raw) < int(size) <= LIMIT:
                    raise IncompleteRead(raw, int(size) - len(raw))
                if not raw or len(raw) > LIMIT or (size and len(raw) != int(size)):
                    raise ValueError(f"{name} returned an empty or oversized response")
                return raw
        except HTTPError as exc:
            if exc.fp is not None:
                exc.close()
            reason = f"HTTP {exc.code}"
            retry = exc.code in (408, 429) or 500 <= exc.code < 600
        except (URLError, TimeoutError, ConnectionError, HTTPException) as exc:
            reason, retry = type(exc).__name__, True
        if not retry or attempt == len(BACKOFF):
            raise ValueError(f"{name} failed after {attempt + 1} attempt(s) ({reason})")
        print(f"{name}: {reason}, retrying in {BACKOFF[attempt]} seconds", file=sys.stderr, flush=True)
        time.sleep(BACKOFF[attempt])


def checked(name, raw):
    if name == "clinvar-current.xml.gz":
        clinvar_record(raw, current=True)
    elif name == "ensembl-app.json.gz":
        mane_rows(raw)
    elif name == "gnomad.json":
        gnomad_exome(raw)
    elif name == "pubmed.xml":
        root = ElementTree.fromstring(raw)
        article, = list(root)
        if article.tag != "PubmedArticle" or article.findtext("MedlineCitation/PMID") != "1671712":
            raise ValueError("expected PMID 1671712")
        title = article.find("MedlineCitation/Article/ArticleTitle")
        if title is None or not "".join(title.itertext()).strip():
            raise ValueError("missing title for PMID 1671712")
        for parent, keep in ((article.find("MedlineCitation/Article"), {"ArticleTitle", "PublicationTypeList"}),
                             (article.find("MedlineCitation"), {"PMID", "Article", "CommentsCorrectionsList"}),
                             (article, {"MedlineCitation"})):
            for node in list(parent):
                if node.tag not in keep:
                    parent.remove(node)
        raw = ElementTree.tostring(root, encoding="utf-8", xml_declaration=True)
    return raw


def refresh(dest):
    if dest.exists() or dest.is_symlink():
        raise ValueError("choose a new directory for the public release capture")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "inputs"
        stage.mkdir()
        for name in INPUTS:
            print(f"Fetching {name}", file=sys.stderr, flush=True)
            raw = fetch(name)
            try:
                raw = checked(name, raw)
            except (ValueError, KeyError, TypeError, AttributeError, ElementTree.ParseError) as exc:
                raise ValueError(f"{name} did not return the expected APP evidence") from exc
            (stage / name).write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
        stage.rename(dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    refresh(p.parse_args().out.resolve())
