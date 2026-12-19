"""Build a local ClinVar time series for every eligible baseline coordinate on both primary builds."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

from biomount import radar_records as records
from scripts.build_shards import build
from scripts.radar_inputs import variants

# Keep four separate gap codes. Reserve zero for a missing observation so an
# untouched byte in any later vector is never evidence that a label persisted.
LABELS = ("Benign", "Likely benign", "Benign/Likely benign", "Uncertain significance",
          "Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic",
          "Conflicting classifications of pathogenicity", "Conflicting interpretations of pathogenicity")
OFFSET = len(records.GAP_REASONS)
CODES = {label.encode(): i for i, label in enumerate(LABELS, OFFSET)}
BANDS = bytes([0] * OFFSET + [1, 1, 1, 2, 3, 3, 3, 4, 4]).ljust(256, b"\0")


def observations(root, month, pin, counts):
    path = root / f"variant_summary_{month}.txt.gz"
    before = path.stat()
    digest = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    if before.st_size != pin["bytes"] or digest.hexdigest() != pin["sha256"]:
        raise ValueError("different ClinVar archive for " + month)
    yield from variants(path, counts)
    after = path.stat()
    if (before.st_dev, before.st_ino, before.st_mtime_ns, before.st_size) != (
            after.st_dev, after.st_ino, after.st_mtime_ns, after.st_size):
        raise ValueError("ClinVar archive changed during compilation")


def index(rows):
    locations, identities, data = {}, [], bytearray()
    for key, label in rows:
        aid, vid, gene, locus = key.split(b"\t", 3)
        if locus in locations:
            data[locations[locus]] = 1
            continue
        locations[locus] = len(data)
        identities.append(b"\t".join((aid, vid, gene)))
        data.append(CODES.get(label, 3))
    return locations, identities, data


def project(rows, locations, identities):
    vector = bytearray(len(locations))
    for key, label in rows:
        aid, vid, gene, locus = key.split(b"\t", 3)
        i = locations.get(locus)
        if i is None:
            continue
        if vector[i]:
            vector[i] = 1
        elif identities[i] != b"\t".join((aid, vid, gene)):
            vector[i] = 2
        else:
            vector[i] = CODES.get(label, 3)
    return vector


def events(locations, identities, months, vectors, counts):
    for locus, track in zip(locations, zip(*vectors)):
        assembly = locus[:6].decode()
        stats = counts.setdefault(assembly, Counter())
        if track[0] < OFFSET:
            stats["excluded_at_baseline"] += 1
            continue
        stats["baseline"] += 1
        bands = bytes(track).translate(BANDS)
        gap = bands.find(b"\0")
        if gap == -1 and bands.count(bands[0]) == len(bands):
            stats["same_band_throughout"] += 1
            continue
        build, chrom, pos, ref, alt = locus.decode().split("\t")
        aid, vid, gene = identities[locations[locus]].decode().split("\t")
        history = [[m, LABELS[v-OFFSET] if v >= OFFSET else None]
                   for m, v in zip(months, track if gap == -1 else track[:gap+1])]
        event = dict(source="clinvar", id=f"VCV{int(vid):09d}", allele_id=aid,
                     before=history[0][1], after=history[-1][1], history=history)
        if gene:
            event["hgnc"] = gene
        if gap != -1:
            event.update(kind="history_gap", gap=records.GAP_REASONS[track[gap]])
            stats["first_gap_" + event["gap"]] += 1
        elif bands[0] == bands[-1]:
            event["kind"] = "intermediate_change"
        else:
            event["kind"] = records.clinical_change(event["before"], event["after"])
        stats[event["kind"]] += 1
        yield [records.allele_key(build, chrom, pos, ref, alt)], event


def compile_history(root, pins, out, codec="gzip"):
    months = sorted(pins)
    if not records.consecutive_months(months):
        raise ValueError("require 3–24 consecutive releases")
    stats, counts, vectors = {}, {}, []
    for month in months:
        rows = observations(root, month, pins[month], stats.setdefault(month, Counter()))
        if not vectors:
            locations, identities, vector = index(rows)
        else:
            vector = project(rows, locations, identities)
        vectors.append(vector)
        print(month, "read", stats[month]["raw"], "rows", file=sys.stderr, flush=True)
    coverage = dict(clinvar=dict(
        history_months=months,
        scope=f"{months[0]} to {months[-1]} monthly, GRCh37/38 literal coordinates only. "
              "One baseline identity, three clinical bands and conflict. Stop at the first gap."))
    inputs = {m: {k: pins[m][k] for k in ("archive_date", "bytes", "sha256", "url")} for m in months}
    result = build(events(locations, identities, months, vectors, counts), out,
                   pins[months[-1]]["archive_date"], inputs, coverage, codec=codec, page_size=256)
    return dict(catalog=result, counts=counts, inputs=stats)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archives", type=Path)
    p.add_argument("pins", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--codec", choices=("gzip", "parquet"), default="gzip")
    args = p.parse_args()
    result = compile_history(args.archives, json.loads(args.pins.read_bytes()), args.output, args.codec)
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
