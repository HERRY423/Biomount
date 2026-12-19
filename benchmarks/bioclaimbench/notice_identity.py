"""Audit shared identifiers offline, independently of scanner scores. Public identifiers only."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
SHARED = "ae389bed74e949fbd888a556ab40906374dab35ea0f03a21ac758b86e9f62c0a"
SEARCH = "a41f381b9e44edc878c07625b77b4a17f6ecdabe73d04af1fd7b37975f9989ef"
PLAN = "da4c171f4b1808314cad06675f6f3ccaf0e9aba1825098441176e5bbc38ac407"
COLUMNS = (
    "watch_id",
    "kind",
    "shared_pmid",
    "article_doi",
    "notice_doi",
    "shared_doi_match",
    "article_pmid",
    "notice_pmid",
    "reciprocal_role",
    "pair_rows",
)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(name, expected):
    with gzip.open(ROOT / name) as stream:
        data = stream.read(4 << 20)
        require(not stream.read(1) and sha256(data).hexdigest() == expected, "wrong evidence: " + name)
    return json.loads(data)


def distinct(row):
    return bool(row["article"] and row["notice"] and row["article"] != row["notice"])


def doi_index(shared, search):
    requested = sorted({r[field] for r in shared.values() if distinct(r) for field in ("article", "notice")})
    groups = [requested[i : i + 10] for i in range(0, len(requested), 10)]
    require(groups == [q["request"] for q in search["queries"]], "incomplete or reordered DOI requests")
    docs = search["records"]
    required = {str(r["pmid"]) for r in shared.values()}
    matches = defaultdict(set)
    for q in search["queries"]:
        require(len(q["results"]) == len(set(q["results"])), "repeated result within query")
        for uid in q["results"]:
            require(uid in docs, "missing PubMed result")
            required.add(uid)
            for doi in set(q["request"]) & set(docs[uid].get("dois", ())):
                matches[doi].add(int(uid))
    require(set(docs) == required, "inconsistent PubMed coverage")
    return {s: sorted(matches[s]) for s in requested}


def unique(items):
    return items[0] if len(items) == 1 else None


def role(uid, article, notice, docs):
    """Only reciprocal records bound to two distinct exact DOI matches can resolve a role."""
    if article and notice and article != notice:
        a, n = docs[str(article)], docs[str(notice)]
        if ["Retraction of", article] in n.get("relations", []) and ["Retraction in", notice] in a.get(
            "relations", []
        ):
            if uid == notice:
                return "notice"
            if uid == article:
                return "article"
    return "unresolved"


def review(original, search):
    left, right = (original["sources"][k] for k in ("1208", "1215"))
    shared = left["shared"]
    require(shared == right["shared"], "the shared-PMID sets differ across dates")
    idx = doi_index(shared, search)
    docs = search["records"]
    pairs = Counter((v["article"], v["notice"]) for v in shared.values() if distinct(v))
    rows = []
    for key, r in sorted(shared.items(), key=lambda p: int(p[0])):
        ident = r["pmid"]
        doc = docs[str(ident)]
        require(doc.get("dois") == original["records"][str(ident)].get("doi"), "changed typed DOI list")
        d, n = r["article"], r["notice"]
        for value in (d, n):
            require(
                not value or re.fullmatch(r"10\.[0-9]{4,9}/[0-9a-z._+:()/;-]{1,145}", value),
                "noncanonical DOI",
            )
        dois = doc.get("dois", [])
        match = (
            "unavailable"
            if doc.get("error")
            else "missing"
            if not d or not n
            else "both"
            if d in dois and n in dois
            else "article"
            if d in dois
            else "notice"
            if n in dois
            else "neither"
        )
        a_uid = n_uid = None
        if distinct(r):
            a_uid, n_uid = unique(idx[d]), unique(idx[n])
        rows.append(
            dict(
                watch_id=int(key),
                kind=r["kind"],
                shared_pmid=ident,
                article_doi=d,
                notice_doi=n,
                shared_doi_match=match,
                article_pmid=a_uid,
                notice_pmid=n_uid,
                reciprocal_role=role(ident, a_uid, n_uid, docs),
                pair_rows=pairs[d, n] or None,
            )
        )
    return rows, idx


def audit():
    require(
        sha256((ROOT / "identifier-plan.json").read_bytes()).hexdigest() == PLAN, "different lookup protocol"
    )
    original = read("watch-shared.json.gz", SHARED)
    search = read("identifier-search.json.gz", SEARCH)
    rows, idx = review(original, search)
    selected = [r for r in rows if r["pair_rows"]]
    pairs = {(r["article_doi"], r["notice_doi"]) for r in selected}
    require(len(rows) == 1342 and len(selected) == 454 and len(pairs) == 183, "unexpected denominator")
    summary = dict(
        watch_rows=len(rows),
        shared_pmids=len({r["shared_pmid"] for r in rows}),
        shared_doi_match=Counter(r["shared_doi_match"] for r in rows),
        two_distinct_dois=len(selected),
        ordered_pairs=len(pairs),
        largest_group=max(r["pair_rows"] for r in selected),
        doi_queries=len(search["queries"]),
        searched_dois=len(idx),
        unique_matches=sum(len(q) == 1 for q in idx.values()),
        article_and_notice_unique=sum(bool(r["article_pmid"] and r["notice_pmid"]) for r in selected),
        reciprocal_role=Counter(r["reciprocal_role"] for r in rows),
        notice_ids=[r["watch_id"] for r in rows if r["reciprocal_role"] == "notice"],
        projection_sha256=SEARCH,
        tsv_sha256=sha256(tsv(rows)).hexdigest(),
        scope="Post hoc identifier audit, December 11 and 17 Watch snapshots. Repeated rows remain visible. "
        "Count the shared PMID once per row. A missing DOI search result does not rule out a match.",
    )
    return rows, summary


def tsv(rows):
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue().encode("utf-8")


def lookup(rows, pmids):
    """Look up an original as well as a notice, including IDs missing from the Watch row."""
    return [r for r in rows if pmids.intersection((r["shared_pmid"], r["article_pmid"], r["notice_pmid"]))]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    action = p.add_mutually_exclusive_group()
    action.add_argument("--tsv", type=Path, help="export all reviewed rows to a new file")
    action.add_argument("--pmid", nargs="+", type=int, help="inspect the rows for specific public IDs")
    args = p.parse_args()
    rows, info = audit()
    if args.tsv:
        with args.tsv.open("xb") as f:
            f.write(tsv(rows))
    elif args.pmid:
        if not all(0 < n < 10**12 for n in args.pmid):
            p.error("expected positive numeric identifiers")
        info = dict(scope=info["scope"], matches=lookup(rows, set(args.pmid)))
    print(json.dumps(info, indent=2, sort_keys=True, allow_nan=False))
