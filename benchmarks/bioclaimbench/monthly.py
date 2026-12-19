"""Follow an April-defined cohort without conditioning on the availability of later labels."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import tempfile

from . import clinical_scale as scale

SOURCES = Path(__file__).with_name("monthly_sources.json")
PIN = json.loads(SOURCES.read_bytes())
MONTHS = tuple(f"2026-{i:02d}" for i in range(4, 13))
N = 1_000_000
GAPS = ("no_eligible_record", "ambiguous", "identity_changed", "label_outside_codebook")
LABELS = tuple(scale.BANDS)
OFFSET = len(GAPS)
ENCODE = {label: i + OFFSET for i, label in enumerate(LABELS)}


def verified(root, month):
    pin = PIN[month]
    path = root / ("variant_summary_" + month + ".txt.gz")
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    if path.stat().st_size != pin["bytes"] or digest.hexdigest() != pin["sha256"]:
        raise ValueError("different ClinVar archive for " + month)
    return scale.rows(path)


def cohort(records, count=N):
    # Decide membership on the first release alone, including late duplicates.
    prefix = {}
    limit = count + max(100, count // 5)
    for key, data in records:
        if key in prefix:
            prefix[key] = None
        elif len(prefix) < limit:
            prefix[key] = data
    locations, identities, states = {}, [], bytearray()
    for key, data in prefix.items():
        if not data:
            continue
        identity, _, label = data.rpartition(b"\t")
        if label in ENCODE:
            locations[key] = len(identities)
            identities.append(identity)
            states.append(ENCODE[label])
            if len(identities) == count:
                return locations, identities, bytes(states)
    raise ValueError("too few eligible baseline sites")


def project(records, locations, identities):
    seen = bytearray(len(identities))
    for key, data in records:
        pos = locations.get(key)
        if pos is None:
            continue
        identity, _, label = data.rpartition(b"\t")
        if seen[pos]:
            seen[pos] = 1
        elif identities[pos] != identity:
            seen[pos] = 2
        else:
            seen[pos] = ENCODE.get(label, 3)
    return bytes(seen)


def _write(path, data):
    with path.open("xb") as stream, gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as out:
        out.write(data)


def build(root, dest):
    dest.mkdir()
    positions, identities, first = cohort(verified(root, MONTHS[0]))
    # The key file is only needed to recheck individual sites. Offline comparisons
    # use the smaller, pinned vectors of states in the same baseline order.
    digest = sha256()
    with (dest / "cohort.tsv.gz").open("xb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as out:
        for key, identity in zip(positions, identities):
            row = key + b"\t" + identity + b"\n"
            digest.update(row)
            out.write(row)
    if digest.hexdigest() != PIN[MONTHS[0]]["cohort_sha256"]:
        raise ValueError("baseline identities disagree")
    for month in MONTHS:
        data = first if month == MONTHS[0] else project(verified(root, month), positions, identities)
        if sha256(data).hexdigest() != PIN[month]["vector_sha256"]:
            raise ValueError("different projected states for " + month)
        _write(dest / (month + ".bin.gz"), data)


def vectors(folder):
    result = {}
    for month in MONTHS:
        with gzip.open(folder / (month + ".bin.gz"), "rb") as stream:
            data = stream.read(N + 1)
        if (len(data) != N or max(data) >= OFFSET + len(LABELS)
                or sha256(data).hexdigest() != PIN[month]["vector_sha256"]):
            raise ValueError("wrong or incomplete projection for " + month)
        result[month] = data
    return result


def changes(a, b):
    if min(a, b) < OFFSET:
        return "not_comparable"
    return scale.code(LABELS[a - OFFSET], LABELS[b - OFFSET])


def _band(a):
    return scale.BANDS[LABELS[a - OFFSET]] if a >= OFFSET else "?"


def _distribution(pairs):
    from biomount import radar_records
    counts = Counter()
    for (a, b), n in pairs.items():
        expected = changes(a, b)
        if expected != "not_comparable":
            observed = radar_records.clinical_change(LABELS[a - OFFSET].decode(), LABELS[b - OFFSET].decode())
            if observed != expected:
                raise ValueError("transition disagrees with the restricted codebook")
        counts[expected] += n
    return dict(sorted(counts.items()))


def analyze(states):
    """A gap breaks the comparison. Count transient events only on uninterrupted paths."""
    months, data = list(states), list(states.values())
    if (len(months) < 3 or not data[0] or len({len(d) for d in data}) != 1
            or min(data[0]) < OFFSET or max(map(max, data)) >= OFFSET + len(LABELS)):
        raise ValueError("require aligned projections with known baseline labels")
    releases = []
    for i, (month, codes) in enumerate(states.items()):
        statuses = Counter(codes)
        gaps = {name: statuses[v] for v, name in enumerate(GAPS)}
        item = dict(month=month, gaps=gaps, eligible=len(codes) - sum(gaps.values()))
        if i:
            item["vs_previous"] = _distribution(Counter(zip(data[i-1], codes)))
        releases.append(item)
    endpoint = _distribution(Counter(zip(data[0], data[-1])))
    tracks, masked = Counter(), set()
    for path, n in Counter(zip(*data)).items():
        bands = "".join(map(_band, path))
        steps = sum(a != b and "?" not in (a, b) for a, b in zip(bands, bands[1:]))
        tracks["observable_steps"] += steps * n
        tracks["sites_with_observed_change"] += (steps > 0) * n
        if "?" in bands:
            tracks["sites_with_gap"] += n
            tracks["sites_with_gap_and_observed_change"] += (steps > 0) * n
            continue
        tracks["continuous"] += n
        tracks["continuous_with_change"] += (steps > 0) * n
        tracks["continuous_endpoints_differ"] += (bands[0] != bands[-1]) * n
        tracks["continuous_multiple_steps"] += (steps >= 2) * n
        if steps and bands[0] == bands[-1]:
            tracks["continuous_return_to_start"] += n
            tracks["return_involving_conflict"] += ("C" in bands) * n
            masked.add(path)
    if tracks["continuous_with_change"] != tracks["continuous_endpoints_differ"] + tracks["continuous_return_to_start"]:
        raise ValueError("inconsistent endpoint partition")
    return dict(sites=len(data[0]), baseline=months[0], last=months[-1], snapshots=releases,
                endpoints=endpoint, paths=dict(tracks),
                scope="GRCh38 literal locations chosen at baseline only. Counts refer to aggregate labels on "
                      "file dates. Gaps are never bridged in adjacent comparisons. Endpoint labels alone "
                      "do not describe all observed transitions."), masked


def _positions(root, states):
    """Callers stage any output until all rows have been consumed and authenticated."""
    digest = sha256()
    with gzip.open(root / "cohort.tsv.gz", "rb") as f:
        for i, path in enumerate(zip(*states.values()), 1):
            line = f.readline(4096)
            if len(line) == 4096 or not line.endswith(b"\n"):
                raise ValueError("missing or malformed baseline record")
            digest.update(line)
            yield i, path, line
        if f.read(1) or digest.hexdigest() != PIN[MONTHS[0]]["cohort_sha256"]:
            raise ValueError("baseline file does not match the projections")


def examples(root, out, states, masked):
    """Recover only the sites that changed band and returned on a gap-free path."""
    selected = []
    for i, path, line in _positions(root, states):
        if path in masked:
            chrom, pos, _, ref, alt, aid, vid, gene = line.decode().rstrip("\n").split("\t")
            selected.append([str(i), chrom, pos, ref, alt, aid, f"VCV{int(vid):09d}", gene,
                             *(LABELS[x - OFFSET].decode() for x in path)])
    with out.open("x", encoding="utf-8", newline="") as f:
        for row in [["ordinal", "chrom", "pos", "ref", "alt", "allele_id", "vcv", "hgnc", *states], *selected]:
            f.write("\t".join(row) + "\n")
    return len(selected)


def catalogs(root, out, states, masked, native=None):
    """Compile historical, cohort-only catalogs, then replay every eligible and negative coordinate."""
    from biomount import radar, radar_records
    from scripts.build_shards import build as compile_shards

    if out.exists() or out.is_symlink():
        raise ValueError("choose a new catalog directory")
    pairs = [(i - 1, i) for i in range(1, len(states))] + [(0, len(states) - 1)]
    expected = {pair: {} for pair in pairs}
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest, vcf = Path(tmp) / "history", Path(tmp) / "sites.vcf"
        dest.mkdir()
        with vcf.open("xb") as sites, (dest / "returns.vcf").open("xb") as demo:
            sites.write(scale.HEADER)
            demo.write(scale.HEADER)
            for i, path, line in _positions(root, states):
                raw = line.rsplit(b"\t", 3)[0] + b"\t.\t.\t.\n"
                sites.write(raw)
                if path in masked:
                    demo.write(raw)
                if path.count(path[0]) == len(path):
                    continue
                chrom, pos, _, ref, alt, aid, vid, gene = line.decode().rstrip("\n").split("\t")
                for a, b in pairs:
                    kind = changes(path[a], path[b])
                    if kind in scale.NEGATIVE or kind == "not_comparable":
                        continue
                    expected[a, b][i+3] = dict(
                        source="clinvar", id=f"VCV{int(vid):09d}", allele_id=aid, hgnc=gene, kind=kind,
                        matched=f"GRCh38:{chrom}-{pos}-{ref}-{alt}", before=LABELS[path[a] - OFFSET].decode(),
                        after=LABELS[path[b] - OFFSET].decode())

        def events(reference):
            for row in reference.values():
                body = row.copy()
                key = body.pop("matched")
                body["kind"] = radar_records.clinical_change(body["before"], body["after"])
                yield [key], body

        pins = {}
        for (a, b), reference in expected.items():
            first, last = MONTHS[a], MONTHS[b]
            name = first + "_to_" + last
            folder = dest / name
            source = {m: PIN[m] for m in (MONTHS[0], first, last)}
            coverage = dict(clinvar=dict(scope=f"Historical sample only. {N} GRCh38 baseline sites, "
                                                f"restricted labels, {first} to {last}."))
            pin = compile_shards(events(reference), folder, PIN[last]["archive_date"], source,
                                 coverage, codec="gzip", page_size=128)["manifest_sha256"]
            result = radar.scan([vcf], root=folder, expect=pin, native=native, limit=100000)
            if (result["omitted"] or len(result["findings"]) != len(reference)
                    or result["inputs"][0]["sites"].get("literal_alleles") != N):
                raise ValueError("incomplete historical screen")
            pending = reference.copy()
            for hit in result["findings"]:
                row = pending.pop(hit["line"], None)
                if not row or any(hit.get(k) != v for k, v in row.items()):
                    raise ValueError("historical line, identity, labels or action disagree")
            pins[name] = dict(sha256=pin, counts=result["counts"], tested=N, matched=len(reference))
        (dest / "catalogs.json").write_text(json.dumps(pins, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        dest.rename(out)
    return pins


def verify_history(root, states, folder, pin, native=None):
    """Score a separately compiled, full two-build catalog against the frozen GRCh38 projection."""
    from biomount import radar
    pending = {}
    with tempfile.TemporaryDirectory() as tmp:
        vcf = Path(tmp) / "baseline.vcf"
        with vcf.open("xb") as sites:
            sites.write(scale.HEADER)
            for i, path, line in _positions(root, states):
                sites.write(line.rsplit(b"\t", 3)[0] + b"\t.\t.\t.\n")
                if path.count(path[0]) == len(path):
                    continue
                bands = list(map(_band, path))
                if len(set(bands)) == 1:
                    continue
                chrom, pos, _, ref, alt, aid, vid, gene = line.decode().rstrip("\n").split("\t")
                observed = {}
                if "?" in bands:
                    gap = bands.index("?")
                    observed.update(kind="history_gap", gap=GAPS[path[gap]])
                    path = path[:gap+1]
                elif bands[0] == bands[-1]:
                    observed["kind"] = "intermediate_change"
                else:
                    observed["kind"] = changes(path[0], path[-1])
                points = [[m, LABELS[t-OFFSET].decode() if t >= OFFSET else None] for m, t in zip(MONTHS, path)]
                observed.update(id=f"VCV{int(vid):09d}", allele_id=aid, hgnc=gene or None,
                                matched=f"GRCh38:{chrom}-{pos}-{ref}-{alt}", history=points,
                                before=points[0][1], after=points[-1][1])
                pending[i+3] = observed
        result = radar.scan([vcf], root=folder, expect=pin, native=native, limit=100000)
        if result["omitted"] or result["inputs"][0]["sites"].get("literal_alleles") != N:
            raise ValueError("incomplete history review")
        for hit in result["findings"]:
            observed = pending.pop(hit["line"], None)
            if observed is None or any(hit.get(k) != v for k, v in observed.items()):
                raise ValueError("wrong history or location in independent review")
        if pending:
            raise ValueError("missing historical alerts")
    return dict(sha256=pin, counts=result["counts"], tested=N,
                matches=len(result["findings"]), negative=N-len(result["findings"]),
                review_sha256=sha256(json.dumps(result["findings"], sort_keys=True).encode()).hexdigest())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="cached projection directory or new directory with --sources")
    p.add_argument("--sources", type=Path, help="rebuild from all nine pinned archives")
    p.add_argument("--returns", type=Path, help="new TSV with auditable returns, requires cohort.tsv.gz")
    p.add_argument("--catalogs", type=Path, help="compile and recheck the cohort-only monthly catalogs")
    p.add_argument("--history", type=Path, help="check a separately compiled history against the baseline cohort")
    p.add_argument("--expect", help="independently reviewed digest of the full history catalog")
    p.add_argument("--native", type=Path, help="trusted optional lookup library for --catalogs or --history")
    args = p.parse_args()
    if bool(args.history) != bool(args.expect):
        p.error("use --history with --expect")
    if args.native and not (args.catalogs or args.history):
        p.error("--native requires --catalogs or --history")
    if args.sources:
        build(args.sources, args.directory)
    states = vectors(args.directory)
    result, masked = analyze(states)
    if args.history:
        result["history"] = verify_history(args.directory, states, args.history, args.expect, args.native)
    if args.catalogs:
        result["catalogs"] = catalogs(args.directory, args.catalogs, states, masked, args.native)
    if args.returns:
        found = examples(args.directory, args.returns, states, masked)
        if found != result["paths"].get("continuous_return_to_start", 0):
            raise ValueError("inconsistent review table")
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
