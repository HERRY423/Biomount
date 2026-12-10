"""Fetch fresh inputs for the fixed, public APP sentinel before entering the offline job."""

import argparse
import gzip
import json
import tempfile
import time
from pathlib import Path
from urllib.error import URLError
from urllib.request import Request, urlopen
from xml.etree import ElementTree

from prepare import EUTILS


def fetch(url, body=None):
    headers = {"Accept": "application/json", "User-Agent": "Biomount-public-APP-monitor/1"}
    if body:
        headers["Content-Type"] = "application/json"
    request = Request(url, data=json.dumps(body).encode() if body else None, headers=headers)
    for attempt in range(3):
        try:
            with urlopen(request, timeout=40) as response:
                return response.read()
        except (URLError, TimeoutError):
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def refresh(dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "inputs"
        stage.mkdir()
        outputs = {"clinvar-current.xml.gz": (f"{EUTILS}?db=clinvar&rettype=vcv&id=VCV000018088", None),
                   "ensembl-app.json.gz": ("https://rest.ensembl.org/lookup/id/ENSG00000142192?expand=1;mane=1", None),
                   "gnomad.json": ("https://gnomad.broadinstitute.org/api", {"query": '{ variant(variantId:"21-25891784-C-T",dataset:gnomad_r4){variant_id exome{ac an af} genome{ac an af}}}'}),
                   "pubmed.xml": (f"{EUTILS}?db=pubmed&id=1671712&retmode=xml", None)}
        for name, (url, body) in outputs.items():
            raw = fetch(url, body)
            if name == "pubmed.xml":
                root = ElementTree.fromstring(raw)
                article = root.find("PubmedArticle")
                if article is None or article.findtext("MedlineCitation/PMID") != "1671712":
                    raise ValueError("expected PMID 1671712")
                for parent, keep in ((article.find("MedlineCitation/Article"), {"ArticleTitle", "PublicationTypeList"}),
                                     (article.find("MedlineCitation"), {"PMID", "Article", "CommentsCorrectionsList"}),
                                     (article, {"MedlineCitation"})):
                    for node in list(parent):
                        if node.tag not in keep:
                            parent.remove(node)
                raw = ElementTree.tostring(root, encoding="utf-8", xml_declaration=True)
            (stage / name).write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
        if dest.exists():
            raise ValueError("choose a new directory for the public release capture")
        stage.rename(dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    refresh(p.parse_args().out.resolve())
