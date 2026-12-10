"""Stratum-specific allele-number intervals from a local gnomAD all-sites export."""

import gzip
import re
from bisect import bisect_right

from ..reference import chromosome
from . import _hash, _stamp


def project(path, regions, labels, put):
    """Stream a sorted BED4 (chrom, start, end, AN) and retain selected bases."""
    stamp, source = _stamp(path), _hash(path)
    with path.open("rb") as binary:
        compressed = binary.read(2) == b"\x1f\x8b"
    headers, ends = {}, {}
    with (gzip.open if compressed else open)(path, "rt", encoding="utf-8-sig") as stream:
        for number, line in enumerate(stream, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                key, sep, value = line.lstrip("#").partition("=")
                if sep and key in labels:
                    if key in headers or value != labels[key]:
                        raise ValueError(f"callability {key} conflicts with the selected slice")
                    headers[key] = value
                continue
            if headers != labels:
                raise ValueError("callability BED requires assembly, dataset, stratum and data_version headers")
            cols = line.split("\t")
            if len(cols) != 4:
                raise ValueError(f"callability BED line {number} requires chrom, start, end and AN")
            contig = chromosome(labels["assembly"], cols[0])
            start, end, an = map(int, cols[1:])
            if not (ends.get(contig.chrom, 0) <= start < end <= contig.length and 0 <= an < 2**63):
                raise ValueError(f"invalid or overlapping callability interval at line {number}")
            ends[contig.chrom] = end
            spans = regions.get(contig.chrom, [])
            i = max(0, bisect_right(spans, [start, float("inf")]) - 1)
            while i < len(spans) and spans[i][0] < end:
                lo, hi = max(start, spans[i][0]), min(end, spans[i][1])
                if lo < hi:
                    put({"an_interval": [contig.chrom, lo, hi, an]})
                i += 1
    if headers != labels or _stamp(path) != stamp:
        raise ValueError("incomplete or changed callability input")
    return source


def assess(db, chrom, lo, hi):
    policy = db.execute("SELECT sha256,min_an FROM callability_source").fetchone()
    if not policy:
        return {"status": "unmeasured_callability"}
    sha, minimum = policy
    evidence = {"source_sha256": sha, "min_an": minimum}
    # Disjoint intervals: only the predecessor of lo and starts before hi can contribute.
    rows = db.execute("SELECT start,end,an FROM callability WHERE chrom=? AND start>=coalesce("
                      "(SELECT max(start) FROM callability WHERE chrom=? AND start<=?),?) AND start<? ORDER BY start",
                      (chrom, chrom, lo, lo, hi))
    cursor, lowest = lo, None
    spans = []
    for start, end, an in rows:
        if end <= cursor:
            continue
        if start > cursor:
            break
        lowest = an if lowest is None else min(lowest, an)
        stop = min(hi, end)
        if spans and spans[-1][2] == an:
            spans[-1][1] = stop
        else:
            spans.append([cursor, stop, an])
        cursor = stop
    evidence["an_intervals"] = spans
    if cursor < hi:
        return {**evidence, "status": "incomplete_callability"}
    return {**evidence, "minimum_observed_an": lowest,
            "status": "callable" if lowest >= minimum else "insufficient_callability"}


def supports_absence(assay, interval):
    """Verify the archived allele-number measurements across the claimed half-open interval."""
    minimum = assay.get("min_an")
    if (assay.get("status") != "callable" or type(minimum) is not int or minimum <= 0 or type(assay.get("minimum_observed_an")) is not int
            or not re.fullmatch(r"sha256:[0-9a-f]{64}", str(assay.get("source_sha256", "")))
            or not isinstance(interval, list) or len(interval) != 2 or not all(type(n) is int for n in interval)):
        return False
    cursor, stop = interval
    spans = assay.get("an_intervals")
    if not 0 <= cursor < stop or not isinstance(spans, list) or not spans:
        return False
    lowest = None
    for row in spans:
        if not isinstance(row, list) or len(row) != 3 or any(type(n) is not int for n in row):
            return False
        start, end, an = row
        if start != cursor or not start < end <= stop or an < minimum:
            return False
        cursor, lowest = end, an if lowest is None else min(lowest, an)
    return cursor == stop and lowest == assay.get("minimum_observed_an")
