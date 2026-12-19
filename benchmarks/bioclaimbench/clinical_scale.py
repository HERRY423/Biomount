"""Independent coordinate-only retrieval check against two original ClinVar tables.

Use a restricted, explicit vocabulary. Exclude ambiguous identities on either
side. Never import the catalog compiler, transition code or panel answers here.
"""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import platform
import re
from statistics import median
import time

PINS = json.loads((Path(__file__).resolve().parents[2] / "scripts/radar_sources.json").read_bytes())
MONTHS = ("2026-11", "2026-12")
MILLION = "d20f9bf828c913a54fdd4c3d65c6c9db168de442990827ff6c5f5e4c718b4a5b"
HEADER = (b"##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
BANDS = {b"Pathogenic": "P", b"Likely pathogenic": "P", b"Pathogenic/Likely pathogenic": "P",
         b"Benign": "B", b"Likely benign": "B", b"Benign/Likely benign": "B", b"Uncertain significance": "U",
         b"Conflicting classifications of pathogenicity": "C", b"Conflicting interpretations of pathogenicity": "C"}
NEGATIVE = {"stable", "same_band", "persistent_conflict"}


def code(before, after):
    old, new = BANDS[before], BANDS[after]
    if old == new:
        if old == "C":
            return "persistent_conflict"
        return "stable" if before == after else "same_band"
    if new == "C":
        return "new_conflict"
    return "conflict_to_tier" if old == "C" else "tier_shift"


def rows(path):
    bases = re.compile(b"[ACTG]{1,200}").fullmatch
    chromosome = re.compile(b"(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)").fullmatch
    with gzip.open(path, "rb") as table:
        fields = next(table).rstrip(b"\r\n").split(b"\t")
        cols = [fields.index(k) for k in (b"Assembly", b"Chromosome", b"PositionVCF", b"ReferenceAlleleVCF",
                                          b"AlternateAlleleVCF", b"#AlleleID", b"VariationID",
                                          b"HGNC_ID", b"ClinicalSignificance")]
        for line in table:
            data = line.rstrip(b"\r\n").split(b"\t")
            if len(data) != len(fields):
                raise ValueError("truncated variant table")
            if data[cols[0]] != b"GRCh38":
                continue
            chrom, pos, ref, alt, aid, vid, gene, label = (data[i] for i in cols[1:])
            if (chromosome(chrom) and pos.isdigit() and 0 < int(pos) < 300_000_000 and ref != alt
                    and bases(ref) and bases(alt) and aid.isdigit() and vid.isdigit()):
                yield b"\t".join((chrom, pos, b".", ref, alt)), b"\t".join((aid, vid, gene, label))


def select(first, second, count):
    # Preserve source order and continue through EOF to invalidate later duplicates.
    baseline, current = {}, {}
    cap = count + max(100, count // 5)
    for key, val in first:
        if key in baseline:
            baseline[key] = None
        elif len(baseline) < cap:
            baseline[key] = val
    for key, val in second:
        if key in baseline:
            current[key] = None if key in current else val
    for key, a in baseline.items():
        b = current.get(key)
        if not a or not b:
            continue
        old, _, x = a.rpartition(b"\t")
        new, _, y = b.rpartition(b"\t")
        if old == new and x in BANDS and y in BANDS:
            yield key, old, x, y
            count -= 1
            if not count:
                return
    raise ValueError("insufficient unique pairs in the fixed source prefix")


def project(first, second, count, dest):
    expected, totals = {}, Counter()
    digest = sha256(HEADER)
    with dest.open("xb") as f:
        f.write(HEADER)
        for line, (location, identity, before, after) in enumerate(select(first, second, count), 4):
            raw = location + b"\t.\t.\t.\n"
            digest.update(raw)
            f.write(raw)
            reason = code(before, after)
            totals[reason] += 1
            if reason not in NEGATIVE:
                aid, vid, gene = identity.decode().split("\t")
                chrom, pos, _, ref, alt = location.decode().split("\t")
                expected[line] = dict(kind=reason, id=f"VCV{int(vid):09d}", allele_id=aid, hgnc=gene,
                                      matched=f"GRCh38:{chrom}-{pos}-{ref}-{alt}",
                                      before=before.decode(), after=after.decode())
    return dict(inputs={m: PINS[f"variant_summary_{m}.txt.gz"]["sha256"] for m in MONTHS},
                vcf_sha256=digest.hexdigest(), strata=dict(totals), rows=count, expected=expected)


def build(root, dest, count):
    paths = []
    for month in MONTHS:
        path = root / f"variant_summary_{month}.txt.gz"
        digest = sha256()
        with path.open("rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                digest.update(block)
        if digest.hexdigest() != PINS[path.name]["sha256"]:
            raise ValueError("wrong public source")
        paths.append(path)
    dest.mkdir()
    key = project(rows(paths[0]), rows(paths[1]), count, dest / "sites.vcf")
    (dest / "control.json").write_bytes((json.dumps(key, sort_keys=True, indent=2) + "\n").encode())


def check(dest, native=None, *, count=1_000_000):
    from biomount import radar
    start = time.perf_counter_ns()
    scan = radar.scan([dest / "sites.vcf"], clinvar_from=MONTHS[0], limit=100000, native=native)
    elapsed = time.perf_counter_ns() - start
    # Open the key after all VCF queries have completed.
    raw = (dest / "control.json").read_bytes()
    digest = sha256(raw).hexdigest()
    if count == 1_000_000 and digest != MILLION:
        raise ValueError("wrong million-row control")
    control = json.loads(raw)
    expected = control.pop("expected")
    info = scan["inputs"][0]
    if (control["rows"] != count or control["vcf_sha256"] != info["decoded_sha256"] or scan["omitted"] or
            info["sites"]["literal_alleles"] != control["rows"] or sum(control["strata"].values()) != control["rows"]
            or sum(n for k, n in control["strata"].items() if k not in NEGATIVE) != len(expected)):
        raise ValueError("unverified or incomplete scale control")
    hits, wrong = set(), []
    for record in scan["findings"]:
        key = str(record["line"])
        if (key not in hits and key in expected and record["source"] == "clinvar"
                and all(record.get(k) == v for k, v in expected[key].items())):
            hits.add(key)
        else:
            wrong.append(key)
    review = dict(scan, release={k: v for k, v in scan["release"].items() if k != "native"})
    return dict(control, control_sha256=digest, pinned=digest == MILLION,
                review_sha256=sha256(json.dumps(review, sort_keys=True, allow_nan=False).encode()).hexdigest(),
                scope="Coordinate retrieval on shared source tables. Source order, restricted labels.",
                scan_ns=elapsed, sites=info["sites"], release=scan["release"], calls=len(scan["findings"]),
                correct=len(hits), missing=sorted(set(expected) - hits), wrong=wrong)


def compare(dest, batch, scalar=None, *, count=1_000_000):
    """Use every backend order equally often. Verify the complete report before comparing times."""
    from biomount import delta_shards

    paths = {"python": None, "batch": batch}
    if scalar is not None:
        paths["scalar"] = scalar
    pins = {}
    for name, path in paths.items():
        if path is not None:
            pins[name] = sha256(path.read_bytes()).hexdigest()
            # Use the same authenticated catalog and index layout as the timed reads.
            with delta_shards.Shards(native=path, clinvar_from=MONTHS[0]) as shard:
                if (shard.candidates is not None) != (name == "batch"):
                    raise ValueError("unexpected native lookup capability")
    orders = list(permutations(paths))
    orders *= 6 // len(orders)
    times = {name: [] for name in paths}
    reference = None
    for order in orders:
        for name in order:
            result = check(dest, paths[name], count=count)
            times[name].append(result.pop("scan_ns"))
            result["release"].pop("native")
            if result["missing"] or result["wrong"] or result["calls"] != result["correct"] or not result["correct"]:
                raise ValueError("incorrect calls in scale comparison")
            if reference is not None and reference != result:
                raise ValueError("lookup results disagree")
            reference = result
    if any(sha256(paths[k].read_bytes()).hexdigest() != v for k, v in pins.items()):
        raise ValueError("native library changed")
    return dict(method="Scanner wall time only. Single process, OS cache may be warm. Full review matched.",
                python=platform.python_version(), machine=platform.machine(), library_sha256=pins,
                reference=reference, orders=orders, times_ns=times, medians_ns={k: median(v) for k, v in times.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="new directory for --sources or existing exported control")
    p.add_argument("--sources", type=Path)
    p.add_argument("--rows", type=int, default=1_000_000)
    p.add_argument("--native", type=Path, help="trusted local library")
    p.add_argument("--compare-batch", type=Path, help="trusted batch library, optionally with a scalar --native")
    args = p.parse_args()
    if not 1 <= args.rows <= 2_000_000:
        p.error("choose 1 to 2,000,000 rows")
    if args.sources:
        build(args.sources, args.directory, args.rows)
    if args.compare_batch:
        print(json.dumps(compare(args.directory, args.compare_batch, args.native, count=args.rows),
                         sort_keys=True, indent=2))
        return 0
    result = check(args.directory, args.native, count=args.rows)
    print(json.dumps(result, sort_keys=True, indent=2))
    return int(bool(result["wrong"] or result["missing"] or not result["correct"]))


if __name__ == "__main__":
    raise SystemExit(main())
