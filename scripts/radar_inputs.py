"""Compile public records locally. No study files or network clients are used here."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from biomount import observatory_sources as sources, radar_records as records  # noqa: E402

PINS = json.loads(Path(__file__).with_name("radar_sources.json").read_bytes())
MONTHS = ("variant_summary_2020-12.txt.gz", "variant_summary_2026-12.txt.gz")
RECENT = "variant_summary_2026-11.txt.gz"


def pinned(root, name):
    path = root / name
    h = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            h.update(chunk)
    if h.hexdigest() != PINS[name]["sha256"]:
        raise ValueError(f"source digest differs for {name}")
    return path


def variants(path, counts):
    """Project only literal alleles on the primary builds, with an unambiguous location."""
    columns = ("#AlleleID", "VariationID", "HGNC_ID", "Assembly", "Chromosome",
               "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF", "ClinicalSignificance")
    bases = re.compile(b"[ACGT]{1,200}")
    chrom = re.compile(b"(?:[1-9]|1[0-9]|2[012]|X|Y|MT)")
    with gzip.open(path, "rb") as f:
        header = next(f).decode().rstrip().split("\t")
        if len(header) != len(set(header)):
            raise ValueError("duplicate ClinVar header")
        pos = [header.index(c) for c in columns]
        for raw in f:
            counts["raw"] += 1
            row = raw.rstrip(b"\r\n").split(b"\t")
            if len(row) != len(header):
                raise ValueError("incorrect ClinVar column count")
            aid, vid, gene, build, contig, site, ref, alt, label = [row[i] for i in pos]
            if not (build in (b"GRCh37", b"GRCh38") and chrom.fullmatch(contig) and site.isdigit()
                    and 0 < int(site) < 300_000_000 and bases.fullmatch(ref) and bases.fullmatch(alt)
                    and ref != alt and aid.isdigit() and vid.isdigit() and label):
                counts["out_of_scope"] += 1
                continue
            # A historical AlleleID alone cannot bridge changed locations or gene assignments.
            yield b"\t".join((aid, vid, gene, build, contig, site, ref, alt)), label


def monthly(root, counts, baseline=MONTHS[0]):
    old, changed = {}, {}
    for key, label in variants(pinned(root, baseline), counts["baseline"]):
        old[key] = None if key in old else label
    for key, label in variants(pinned(root, MONTHS[1]), counts["current"]):
        before = old.get(key)
        if before is None:
            continue
        if before is False:
            changed.pop(key, None)
            counts["current"]["duplicate"] += 1
            continue
        old[key] = False
        if label != before:
            changed[key] = before, label
        else:
            counts["current"]["identical"] += 1
    del old
    for key, (before, after) in sorted(changed.items()):
        aid, vid, gene, build, chrom, pos, ref, alt = key.decode().split("\t")
        old_label, new_label = before.decode(), after.decode()
        kind = records.clinical_change(old_label, new_label)
        counts["clinvar"][kind] += 1
        if kind in ("same_band", "terminology_only", "persistent_conflict"):
            continue
        vcv = f"VCV{int(vid):09d}"
        yield [vcv, records.allele_key(build, chrom, pos, ref, alt)], dict(
            source="clinvar", id=vcv, allele_id=aid, hgnc=gene, kind=kind, before=old_label, after=new_label)


def hgnc(complete, withdrawn):
    mapping, active = defaultdict(list), set()
    with complete.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t", strict=True):
            if row["status"] != "Approved":
                continue
            symbol, gene = row["symbol"], row["hgnc_id"]
            if symbol in active or not sources.HGNC.fullmatch(gene):
                raise ValueError("ambiguous HGNC record")
            active.add(symbol)
            for past in row["prev_symbol"].split("|"):
                if sources.SYMBOL.fullmatch(past):
                    mapping[past].append(dict(source="hgnc", id=gene, kind="renamed",
                                              before=past, after=symbol))
    with withdrawn.open(encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t", strict=True)
        if next(rows)[:3] != ["HGNC_ID", "STATUS", "WITHDRAWN_SYMBOL"]:
            raise ValueError("invalid HGNC withdrawal header")
        for key, status, past, targets in rows:
            if not sources.HGNC.fullmatch(key) or status not in ("Entry Withdrawn", "Merged/Split"):
                raise ValueError("invalid HGNC withdrawal")
            event = dict(source="hgnc", id=key, kind="withdrawn" if status == "Entry Withdrawn" else "merged_split",
                         before=past, after=sorted(set(re.findall(r"HGNC:[1-9][0-9]*", targets))))
            if sources.SYMBOL.fullmatch(past):
                mapping[past].append(event)
            yield [key], event
    for past, candidates in sorted(mapping.items()):
        if past in active:
            continue
        # A symbol can denote both a withdrawn and a subsequent record.
        if len(candidates) > 1:
            yield ["gene:" + past], dict(source="hgnc", id=past, kind="ambiguous_symbol",
                                        before=past, after=sorted({v["id"] for v in candidates}))
        else:
            yield ["gene:" + past], candidates[0]


def notices(path):
    for key, row in sources.iter_records("retractions", path):
        nature = row["nature"].casefold()
        if nature not in sources.EVENTS:
            continue
        doi, pmid = row["original_doi"], row["original_pmid"]
        keys = (["doi:" + doi] if doi and sources.DOI.fullmatch(doi) else [])
        if pmid and sources.NUMBER.fullmatch(pmid):
            keys.append("PMID:" + pmid)
        if keys:
            yield keys, dict(source="retractions", id=key, kind=nature.replace(" ", "_"),
                             date=row["notice_date"], notice=row["notice_doi"])


def transcripts(before, after):
    def selected(path):
        subset = {}
        for key, r in sources.iter_records("mane", path):
            if r["mane_status"] == "MANE Select" and sources.HGNC.fullmatch(r["hgnc_id"] or ""):
                if r["hgnc_id"] in subset:
                    raise ValueError("nonunique MANE Select gene")
                subset[r["hgnc_id"]] = [r["refseq_nuc"], r["ensembl_nuc"]]
        return subset
    old, new = selected(before), selected(after)
    for gene in sorted(old.keys() | new.keys()):
        a, b = old.get(gene, []), new.get(gene, [])
        tokens = sorted({x.partition(".")[0] for x in a + b})
        yield tokens, dict(source="mane", id=gene, kind="select", before=a, after=b)


def project(root, counts):
    missing = [name for name in sorted(PINS) if not (root / name).is_file()]
    if missing:
        raise ValueError("missing pinned sources: " + ", ".join(missing))
    # Resolve the smaller, frequently replaced exports before processing millions of sites.
    yield from hgnc(pinned(root, "hgnc_complete_set.txt"), pinned(root, "withdrawn.txt"))
    yield from notices(pinned(root, "retractions.csv"))
    yield from transcripts(pinned(root, "mane-1.4.txt.gz"), pinned(root, "mane-1.5.txt.gz"))
    yield from records.civic_delta(pinned(root, "01-Nov-2026.tsv"), pinned(root, "01-Dec-2026.tsv"))
    yield from monthly(root, counts)
    recent = defaultdict(Counter)
    for keys, event in monthly(root, recent, RECENT):
        yield [PINS[RECENT]["release"] + "|" + k for k in keys], event
    counts["recent"] = recent


COVERAGE = {
    "clinvar": {"scope": "Exact changes in paired GRCh37/38 literal alleles (1-200 bases). "
                "Same-band, continuing conflict and terminology changes excluded.",
                "releases": [MONTHS[0], RECENT, MONTHS[1]], "default_baseline": PINS[MONTHS[0]]["release"],
                "current": PINS[MONTHS[1]]["release"]},
    "hgnc": {"scope": "Previous symbols and withdrawn entries. Current symbols take precedence."},
    "mane": {"scope": "MANE Select 1.4 and 1.5, including transcript versions."},
    "retractions": {"scope": "Crossref Retraction Watch notices for original DOI/PMID through 2026-12-11."},
    "civic": {"scope": "Accepted CIViC EIDs, selected field changes between November and December 2026."},
}


def compile_catalog(events, out, codec, *, temporary_removals=None):
    from scripts.build_shards import build
    from scripts.publisher_updates import include
    observed = "2026-12-18"
    inputs = dict(PINS)
    coverage = {k: dict(v) for k, v in COVERAGE.items()}
    if temporary_removals is not None:
        inputs["retractions.csv"] = dict(PINS["retractions.csv"], temporary_removals=temporary_removals)
        coverage["retractions"]["temporary_removals"] = len(temporary_removals)
    merged = include(events, observed, inputs, coverage)
    return build(merged, out, observed, inputs, coverage, codec=codec)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source_dir", type=Path, help="raw downloads named and pinned in scripts/radar_sources.json")
    p.add_argument("out", type=Path)
    p.add_argument("--codec", choices=("parquet", "gzip", "bz2"), default="parquet")
    args = p.parse_args()
    counts = defaultdict(Counter)
    from biomount import observatory
    removals = observatory._temporary_removals((args.source_dir / "retractions.csv").resolve(),
                                              PINS["retractions.csv"]["sha256"])
    result = compile_catalog(project(args.source_dir, counts), args.out, args.codec, temporary_removals=removals)
    print(json.dumps({"projection": counts, "replayed": result}, indent=2))


if __name__ == "__main__":
    main()
