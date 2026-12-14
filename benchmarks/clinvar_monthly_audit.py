"""Offline comparison of the October and November 2026 ClinVar variant_summary files."""

import argparse
from array import array
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path


CATALOG = Path(__file__).resolve().parents[1] / "examples/clinvar-months/catalog.json"
# Physical rows and compressed SHA-256 copied from the G3 archive inventory.
MONTHS = {
    "2026-10": (9223698, "a6a58df4d9049c9187a79a8fb4e70f1f3b5550e1708c6c74b7be0b268f5032da"),
    "2026-11": (9345867, "7c39f2d875f3cd1ccd2d568662f06a7df647dd91fc0f51a072a758b08004c72e"),
}
MAX_ID = 10_000_000
MAX_LABELS = 512
MAX_LINE = 8 << 20
ABSENT, MULTIPLE = 0, 1
PATHOGENIC = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}


def index(stream, limit=MAX_ID):
    """One 16-bit code per possible ID, independent of row order and number of placements."""
    header = stream.readline(MAX_LINE).decode("utf-8-sig").rstrip("\r\n").lstrip("#").split("\t")
    if len(header) != len(set(header)):
        raise ValueError("duplicate column name")
    vi, ci = (header.index(k) for k in ("VariationID", "ClinicalSignificance"))
    width = len(header)
    labels = {}
    slots = array("H", [ABSENT]) * (limit + 1)
    rows = 0
    while line := stream.readline(MAX_LINE):
        rows += 1
        if len(line) >= MAX_LINE:
            raise ValueError("oversized ClinVar row")
        fields = line.rstrip(b"\r\n").split(b"\t")
        if len(fields) != width:
            raise ValueError("wrong ClinVar row width")
        key = fields[vi]
        if not key.isdigit() or len(key) > 10:
            raise ValueError("invalid VariationID")
        vid = int(key)
        if not 0 < vid <= limit:
            raise ValueError("VariationID outside the audited range")
        label = fields[ci]
        if len(label) > 4096:
            raise ValueError("oversized clinical label")
        code = labels.setdefault(label, len(labels) + 2)
        if code > MAX_LABELS + 1:
            raise ValueError("too many distinct clinical labels")
        prior = slots[vid]
        if not prior:
            slots[vid] = code
        elif prior != code:
            slots[vid] = MULTIPLE
    if not rows:
        raise ValueError("empty ClinVar release")
    return slots, [None, None, *(k.decode("utf-8") for k in labels)], rows


def read(path, meta, expected, limit=MAX_ID):
    rows, digest = expected
    with path.open("rb") as raw:
        stat = os.fstat(raw.fileno())
        if stat.st_size != meta["bytes"] or meta["sha256"] != digest:
            raise ValueError("archive size or catalog digest mismatch")
        check = hashlib.sha256()
        for block in iter(lambda: raw.read(1 << 20), b""):
            check.update(block)
        if check.hexdigest() != digest:
            raise ValueError("archive digest mismatch")
        raw.seek(0)
        with gzip.GzipFile(fileobj=raw) as stream:
            data = index(stream, limit)
        if data[2] != rows or os.fstat(raw.fileno()).st_mtime_ns != stat.st_mtime_ns:
            raise ValueError("unexpected row count or archive changed during audit")
        return data


def group(code, labels):
    if code == ABSENT:
        return "absent"
    if code == MULTIPLE:
        return "multiple_distinct_values"
    label = labels[code]
    if label in PATHOGENIC:
        return "p_lp"
    if label in {"", "-", "not provided", "no classification for the single variant",
                 "no classifications from unflagged records"}:
        return "missing"
    if label.startswith(("Conflicting classifications of pathogenicity",
                         "Conflicting interpretations of pathogenicity")):
        return "conflicting"
    if label == "Uncertain significance":
        return "vus"
    if label in {"Benign", "Likely benign", "Benign/Likely benign"}:
        return "b_lb"
    # The TSV separates traits with semicolons. Commas can be part of a single label
    # such as "Pathogenic, low penetrance" and must not turn it into plain Pathogenic.
    if ";" in label:
        terms = {term.strip() for term in label.split(";")}
        return "compound_with_p_lp" if PATHOGENIC.intersection(terms) else "compound_other"
    return "other"


def summarize(old, new):
    if len(old[0]) != len(new[0]):
        raise ValueError("index bounds differ")
    counts = Counter(zip(old[0], new[0]))
    counts.pop((ABSENT, ABSENT), None)
    sides = Counter(), Counter()
    joined = Counter()
    changed = 0
    for (i, j), n in counts.items():
        a, b = group(i, old[1]), group(j, new[1])
        if i:
            sides[0][a] += n
        if j:
            sides[1][b] += n
        joined[a, b] += n
        if i > MULTIPLE and j > MULTIPLE and old[1][i] != new[1][j]:
            changed += n

    def totals(side, rows):
        return {"rows": rows, "distinct_ids": sum(side.values()),
                "single_value_ids": sum(side.values()) - side["multiple_distinct_values"],
                "groups": dict(side)}

    def both(a, b):
        return a != "absent" and b != "absent"

    def flow(positive, exclude_missing=False):
        entered, left = Counter(), Counter()
        for (a, b), n in joined.items():
            if exclude_missing and "missing" in (a, b):
                continue
            if both(a, b) and "multiple_distinct_values" not in (a, b):
                if a not in positive and b in positive:
                    entered[a] += n
                if a in positive and b not in positive:
                    left[b] += n
        return {"entered": sum(entered.values()), "entered_from": dict(entered),
                "left": sum(left.values()), "left_to": dict(left)}

    return {
        "baseline": totals(sides[0], old[2]),
        "current": totals(sides[1], new[2]),
        "added": sum(n for (a, b), n in joined.items() if a == "absent"),
        "removed": sum(n for (a, b), n in joined.items() if b == "absent"),
        "shared": sum(n for (a, b), n in joined.items() if both(a, b)),
        "shared_multiple_excluded": sum(n for (a, b), n in joined.items()
                                        if both(a, b) and "multiple_distinct_values" in (a, b)),
        "shared_single_changed_raw_label": changed,
        "strict": flow({"p_lp"}),
        "strict_excluding_missing": flow({"p_lp"}, exclude_missing=True),
        "include_compound": flow({"p_lp", "compound_with_p_lp"}),
        "added_strict": joined["absent", "p_lp"],
        "removed_strict": joined["p_lp", "absent"],
    }


def audit(directory):
    catalog = json.loads(CATALOG.read_bytes())
    sources, versions = [], []
    for month, expected in MONTHS.items():
        meta = catalog[month]
        name = f"variant_summary_{month}.txt.gz"
        versions.append(read(directory / name, meta, expected))
        sources.append({k: meta[k] for k in ("name", "released", "url", "bytes", "sha256")})
    return {
        "sources": sources,
        "key": "VariationID across all placements",
        "field": "ClinicalSignificance",
        "strict_labels": sorted(PATHOGENIC),
        "comparison": summarize(*versions),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="local directory containing both G3 .txt.gz files")
    args = parser.parse_args()
    print(json.dumps(audit(args.directory), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
