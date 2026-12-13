"""Re-extract selected ClinGen Evidence Repository report headers offline."""

import argparse
import hashlib
import json
import re
import sys
from datetime import date
from itertools import groupby
from pathlib import Path
from uuid import UUID

HERE = Path(__file__).resolve().parent
ACCESSED = "2026-12-12"
URL_PREFIX = "https://erepo.clinicalgenome.org/evrepo/ui/classification/"
IDENTITY = ("uuid", "variant", "genomic_hgvs", "gene", "condition", "mondo", "inheritance", "panel")


def report(path):
    """Read one indexed text excerpt, requiring the observed report layout."""
    raw = path.read_bytes()
    text = raw.decode("utf-8")

    def unique(pattern):
        matches = re.findall("^" + pattern + "$", text, re.MULTILINE)
        if len(matches) != 1:
            raise ValueError(f"{path.name}: expected one {pattern!r}")
        return matches[0]

    url = unique(r"URL: (\S+)")
    uid = str(UUID(unique(r"UUID: (\S+)")))
    version = url.partition("?version=")[2]
    if (
        not re.fullmatch(r"\d+\.\d+", version)
        or url != f"{URL_PREFIX}{uid}?version={version}"
        or path.name != f"{uid}-{version}.txt"
    ):
        raise ValueError(f"{path.name}: URL/UUID/version mismatch")

    def day(field):
        parts = unique(field + r" on: (\d{4}/\d{1,2}/\d{1,2})").split("/")
        return date(*map(int, parts)).isoformat()

    approved, published = day("Approved"), day("Published")
    if not approved <= published <= ACCESSED:
        raise ValueError(f"{path.name}: inconsistent dates")

    condition, mondo = unique(r"Condition: (.+) \((MONDO:\d{7})\)")
    # Require a versioned genomic expression from both pages in addition to the variant title.
    genomic = re.findall(r"^NC_\d+\.\d+:g\.\S+$", text, re.MULTILINE)
    clinvar = re.findall(r"^#### (\d+) \(ClinVar\)$", text, re.MULTILINE)
    if not genomic or len(clinvar) > 1:
        raise ValueError(f"{path.name}: missing genomic HGVS or ambiguous cross-reference")
    headings = re.findall(r"^### (.+)$", text, re.MULTILINE)
    if len(headings) != 3 or headings[1] != "HGVS expressions":
        raise ValueError(f"{path.name}: unexpected report layout")
    return {
        "uuid": uid,
        "version": version,
        "url": url,
        "header": f"headers/{path.name}",
        "sha256": hashlib.sha256(raw).hexdigest(),
        "variant": unique(r"### Variant: (.+)"),
        "genomic_hgvs": genomic[0],
        "gene": unique(r"Gene: (.+)"),
        "condition": condition,
        "mondo": mondo,
        "inheritance": unique(r"Inheritance Mode: (.+)"),
        "panel": unique(r"#### Expert Panel\n+(.* VCEP)"),
        "approved_on": approved,
        "published_on": published,
        "classification": headings[2],
        "displayed_clinvar_id": clinvar[0] if clinvar else None,
        "warnings": re.findall(r"^- (.+)$", text, re.MULTILINE),
    }


def compare(a, b):
    """Compare literal source labels only for the same curation context."""
    if a["published_on"] >= b["published_on"]:
        raise ValueError(f"Publication dates out of order for {a['uuid']}")
    mismatch = [k for k in IDENTITY if a[k] != b[k] or a[k] == "N/A"]
    return {
        "before": a["url"],
        "after": b["url"],
        "excluded_fields": mismatch,
        "classification_changed": None if mismatch else a["classification"] != b["classification"],
    }


def extract(directory):
    reports = [report(p) for p in (directory / "headers").glob("*.txt")]
    if not reports:
        raise ValueError("No report headers")
    reports.sort(key=lambda r: (r["uuid"], tuple(map(int, r["version"].split(".")))))
    comparisons = []
    for uid, records in groupby(reports, key=lambda r: r["uuid"]):
        records = list(records)
        if len(records) < 2:
            raise ValueError(f"Unpaired curation {uid}")
        comparisons.extend(compare(a, b) for a, b in zip(records, records[1:]))
    return {
        "source": "Clinical Genome Resource (ClinGen), Evidence Repository",
        "retrieval": "Exa indexed report header excerpts, outer line whitespace stripped",
        "accessed_on": ACCESSED,
        "terms": "https://clinicalgenome.org/docs/terms-of-use/",
        "terms_excerpt_sha256": hashlib.sha256((directory / "terms.txt").read_bytes()).hexdigest(),
        "scope": "Selected versions only. No ClinVar or manual rule adjudication.",
        "reports": reports,
        "comparisons": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare output with evidence.json")
    args = parser.parse_args()
    result = extract(HERE)
    data = (json.dumps(result, indent=2, sort_keys=True) + "\n").encode("utf-8")
    if not args.check:
        sys.stdout.buffer.write(data)
        return
    if data != (HERE / "evidence.json").read_bytes():
        raise SystemExit("Extracted data differ from evidence.json")
    flags = [c["classification_changed"] for c in result["comparisons"]]
    print(
        f"{len(result['reports'])} report headers, {flags.count(True)} label changes, "
        f"{flags.count(False)} unchanged, {flags.count(None)} excluded"
    )


if __name__ == "__main__":
    main()
