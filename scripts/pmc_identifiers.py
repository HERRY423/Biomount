"""Verify the NCBI PMC identifiers file and project one-to-one DOI/PMID links only."""

from collections import defaultdict
import csv
import gzip
from hashlib import sha256
from pathlib import Path

from biomount.observatory_sources import DOI, NUMBER

URL = "https://ftp.ncbi.nlm.nih.gov/pub/pmc/PMC-ids.csv.gz"
ARCHIVE = "f4a77274b8f80115447394e9a4ae88e76159b9dfcd8d5f64b60182f839277831"
PROJECTED = Path(__file__).with_name("pmc-identifiers-20261218.tsv.gz")
SHA = "2780d1d129ac1648d5072fabf81bc0629f00c6bc31213af85cb9aef0818853f9"


def _rows(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f)
        header = next(rows)
        if len(set(header)) != len(header):
            raise ValueError("ambiguous PMC identifier columns")
        d, p = header.index("DOI"), header.index("PMID")
        for row in rows:
            if len(row) != len(header):
                raise ValueError("truncated PMC identifier row")
            if row[d] and row[p]:
                yield row[d].strip().lower(), row[p].strip()


def unique(rows, targets):
    """Check both directions, including other papers outside the publisher selection."""
    doi_to_pmids = defaultdict(set)
    for doi, pmid in rows():
        if doi in targets:
            doi_to_pmids[doi].add(pmid)
    candidates = {p for group in doi_to_pmids.values() for p in group}
    pmid_to_dois = defaultdict(set)
    for doi, pmid in rows():
        if pmid in candidates:
            pmid_to_dois[pmid].add(doi)
    return {doi: pmid for doi, group in doi_to_pmids.items() if len(group) == 1 and DOI.fullmatch(doi)
            for pmid in group if NUMBER.fullmatch(pmid) and pmid_to_dois[pmid] == {doi}}


def project(path, targets):
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    if h.hexdigest() != ARCHIVE:
        raise ValueError("wrong PMC identifier release")
    pairs = unique(lambda: _rows(path), targets)
    return "".join(f"{d}\t{p}\n" for d, p in sorted(pairs.items())).encode()


def verified():
    with gzip.open(PROJECTED) as f:
        raw = f.read(2 << 20)
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("PMC identifier projection differs")
    return dict(line.split("\t") for line in raw.decode().splitlines())


if __name__ == "__main__":
    import argparse
    from scripts.publisher_updates import links
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    raw = project(args.archive, {doi for doi, _ in links()[0]})
    if sha256(raw).hexdigest() != SHA:
        parser.error("projected identifiers differ")
    verified()
    print(len(raw.splitlines()), "unique pairs", SHA)
