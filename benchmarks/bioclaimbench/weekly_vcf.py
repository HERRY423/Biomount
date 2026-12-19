"""Independently compare adjacent complete ClinVar VCF exports, then open the XML-derived calls.

The pair is merged in site order. An accession alone, an rsID or a position
cannot establish a shared comparison. This file imports no scanner or XML
classification code. The two assemblies overlap and are scored separately.
"""

import argparse
from collections import Counter
import csv
from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess

DATES = ("20261208", "20261215")
ASSEMBLIES = ("GRCh37", "GRCh38")
CHROMS = tuple(str(i) for i in range(1, 23)) + ("X", "Y", "MT")
RANK = {chrom.encode(): n for n, chrom in enumerate(CHROMS)}
CODES = {
    b"Benign": "B",
    b"Likely_benign": "B",
    b"Benign/Likely_benign": "B",
    b"Uncertain_significance": "U",
    b"Pathogenic": "P",
    b"Likely_pathogenic": "P",
    b"Pathogenic/Likely_pathogenic": "P",
    b"Conflicting_classifications_of_pathogenicity": "!",
    b"Conflicting_interpretations_of_pathogenicity": "!",
}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@lru_cache(maxsize=512)
def band(label):
    """Allow a single primary classification and preserve any secondary traits."""
    first, _, suffix = label.partition(b"|")
    return CODES.get(first), suffix


def token(build, site, key):
    chromosome, position = site
    _, _, ref, alt = key
    return f"{build}:{CHROMS[chromosome]}-{position}-{ref.decode()}-{alt.decode()}"


def field(raw, marker):
    data = raw.partition(marker)[2]
    return data.partition(b";")[0].rstrip(b"\r\n") if data else b""


def positions(stream, build, date, stats):
    """Read an entire dated sites-only VCF, grouping ties independently of input order."""
    where = None
    records = {}
    stamp = f"{date[:4]}-{date[4:6]}-{date[6:]}"
    header = {f"##fileDate={stamp}".encode(), b"##source=ClinVar", f"##reference={build}".encode()}
    numbered = enumerate(stream, 1)
    for _, line in numbered:
        if line.startswith(b"##"):
            header.discard(line.rstrip(b"\r\n"))
            continue
        check(
            not header and line.split() == b"#CHROM POS ID REF ALT QUAL FILTER INFO".split(),
            "wrong VCF header",
        )
        break
    else:
        raise ValueError("missing header")
    for line, row in numbered:
        chrom, loc, v, ref, alt, _, _, info = row.split(b"\t")
        stats["rows"] += 1
        if chrom not in RANK:
            stats["non_primary_contig"] += 1
            continue
        here = (RANK[chrom], int(loc))
        if here != where:
            if where is not None:
                check(here > where, "records out of site order")
                yield where, records
            where, records = here, {}
        if (
            max(len(ref), len(alt)) > 200
            or ref == alt
            or not ref
            or not alt
            or ref.strip(b"ACGT")
            or alt.strip(b"ACGT")
        ):
            stats["excluded_allele"] += 1
            continue
        info = b";" + info
        allele = field(info, b";ALLELEID=")
        if not (v.isdigit() and allele.isdigit() and int(allele) and int(v)):
            stats["excluded_id"] += 1
            continue
        identity = (v, allele, ref, alt)
        check(identity not in records, "duplicate complete identity")
        label = field(info, b";CLNSIG=")
        records[identity] = label, line
        stats["eligible"] += 1
        if band(label)[0] is None:
            stats["without_primary"] += 1
    check(where is not None, "empty VCF")
    check(
        stats["rows"]
        == sum(stats[k] for k in ("non_primary_contig", "excluded_allele", "excluded_id", "eligible")),
        "unaccounted VCF row",
    )
    yield where, records


def compare(left, right, build):
    """Account for every row before seeing any calls made by the XML workflow."""
    old, new, common, changes = Counter(), Counter(), Counter(), []
    lhs = positions(left, build, DATES[0], old)
    rhs = positions(right, build, DATES[1], new)
    a, b = next(lhs), next(rhs)
    while a or b:
        if b is None or (a and a[0] < b[0]):
            common["baseline_only"] += len(a[1])
            a = next(lhs, None)
            continue
        if a is None or b[0] < a[0]:
            common["current_only"] += len(b[1])
            b = next(rhs, None)
            continue
        where, before = a
        after = b[1]
        common["baseline_only"] += len(before.keys() - after.keys())
        common["current_only"] += len(after.keys() - before.keys())
        for key in sorted(before.keys() & after.keys()):
            common["paired"] += 1
            (first, line1), (last, line2) = before[key], after[key]
            x, y = band(first), band(last)
            if x[0] is None or y[0] is None:
                common["outside_primary"] += 1
            elif x[0] == y[0]:
                common["identical" if first == last else "within_primary"] += 1
            elif x[1] != y[1]:
                common["additional_traits_changed"] += 1
            else:
                kind = "new_conflict" if y[0] == "!" else "conflict_to_tier" if x[0] == "!" else "tier_shift"
                common[kind] += 1
                changes.append(
                    dict(
                        vcv=f"VCV{int(key[0]):09d}",
                        allele_id=key[1].decode(),
                        site=token(build, where, key),
                        kind=kind,
                        baseline_line=line1,
                        current_line=line2,
                        from_band=x[0],
                        to_band=y[0],
                        left=first.decode(),
                        right=last.decode(),
                    )
                )
        a, b = next(lhs, None), next(rhs, None)
    check(old["eligible"] == common["paired"] + common["baseline_only"], "lost old rows")
    check(new["eligible"] == common["paired"] + common["current_only"], "lost new rows")
    check(
        common["paired"]
        == len(changes)
        + sum(
            common[k] for k in ("identical", "within_primary", "outside_primary", "additional_traits_changed")
        ),
        "lost comparisons",
    )
    return dict(baseline=old, current=new, comparison=common, changes=changes)


def decoded(reader, digest):
    for line in reader:
        digest.update(line)
        yield line


def build_reference(directory, sources):
    results = {}
    for build in ASSEMBLIES:
        paths = []
        for date in DATES:
            name = f"{build}-{date}"
            path = directory / (name + ".vcf.gz")
            check(
                path.stat().st_size == sources[name]["bytes"] and digest(path) == sources[name]["sha256"],
                "different VCF " + name,
            )
            paths.append(path)
        old, new = hashlib.sha256(), hashlib.sha256()
        with gzip.open(paths[0], "rb") as a, gzip.open(paths[1], "rb") as b:
            results[build] = compare(decoded(a, old), decoded(b, new), build)
        results[build]["baseline_decoded"] = old.hexdigest()
        results[build]["current_decoded"] = new.hexdigest()
    return dict(sources=sources, results=results)


PANEL = Path(__file__).with_name("weekly-panel.json.gz")
PANEL_SHA256 = "11b431cfbc9598ecdee58f5861dec1990ed280317aef46f1a0075518e2c594af"


def grade(reference, raw):
    """A location match cannot compensate for a wrong identifier, direction, or label."""
    rows = list(csv.DictReader(io.StringIO(raw), delimiter="\t"))
    check(len(rows) == len({r["vcv"] for r in rows}), "duplicate accession")
    report = {}
    for build in ASSEMBLIES:
        truth = reference["results"][build]["changes"]
        expected = {}
        for r in truth:
            key = (r["vcv"], r["allele_id"], r["site"])
            check(key not in expected, "duplicate reference")
            expected[key] = (r["kind"], r["from_band"], r["to_band"], r["left"], r["right"])
        actual = {}
        for r in rows:
            for site in r[build].split("|") if r[build] else ():
                key = (r["vcv"], r["allele_id"], site)
                check(key not in actual, "duplicate candidate site")
                actual[key] = (
                    r["kind"],
                    r["from_band"],
                    r["to_band"],
                    r["before"].replace(" ", "_"),
                    r["after"].replace(" ", "_"),
                )
        paired = expected.keys() & actual.keys()
        conflict = sorted(k for k in paired if expected[k] != actual[k])
        found = Counter(expected[k][0] for k in paired if expected[k] == actual[k])
        counts = {k: v for k, v in reference["results"][build].items() if k != "changes"}
        report[build] = dict(
            **counts,
            complete_label_matches=sum(found.values()),
            exact_by_kind=found,
            vcf_transitions=len(expected),
            xml_site_transitions=len(actual),
            vcf_only=sorted(expected.keys() - paired),
            xml_only=sorted(actual.keys() - paired),
            discordant=conflict,
        )
    return dict(
        assemblies=report,
        xml_accessions=len(rows),
        xml_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        scope="Complete dated ClinVar VCFs. Same upstream source as XML. Assemblies overlap.",
    )


def verify_locations(ref, report, build, pin, native):
    """Check the physical input lines of every broad or conflict change on both raw files."""
    check(report["release"]["manifest_sha256"] == pin and not report["omitted"], "wrong or partial result")
    check(
        report["release"]["native"] is native and len(report["inputs"]) == 2, "unexpected backend or inputs"
    )
    kinds = {"tier_shift", "new_conflict", "conflict_to_tier"}
    details = {}
    for index, side in enumerate(("baseline", "current"), 1):
        info = report["inputs"][index - 1]
        check(info["file"] == index and info["assembly"] == build, "wrong assembly")
        check(info["decoded_sha256"] == ref[side + "_decoded"], "wrong decoded VCF")
        check(info["sites"]["literal_alleles"] == ref[side]["eligible"], "different literal coverage")
        check(
            sum(info["sites"].get(k, 0) for k in ("literal_alleles", "out_of_scope")) == ref[side]["rows"],
            "missing rows",
        )
        candidates = [r for r in report["findings"] if r["file"] == index]
        check(Counter(x["kind"] for x in candidates) == info["counts"], "wrong counts")
        check(all(x["source"] == "clinvar" for x in candidates), "unexpected source")
        check(not any(x["kind"] == "identity_mismatch" for x in candidates), "different variant identity")
        actual = Counter(
            (
                r["id"],
                str(r["allele_id"]),
                r["line"],
                r["matched"],
                r["kind"],
                r["before"].replace(" ", "_"),
                r["after"].replace(" ", "_"),
            )
            for r in candidates
            if r["kind"] in kinds
        )
        wanted = Counter(
            (r["vcv"], r["allele_id"], r[side + "_line"], r["site"], r["kind"], r["left"], r["right"])
            for r in ref["changes"]
        )
        check(actual == wanted, "different whole-file decisions or line references")
        details[side] = dict(
            rows=ref[side]["rows"],
            matches=sum(actual.values()),
            all_findings=len(candidates),
            counts=info["counts"],
            sites=info["sites"],
        )
    check(
        sum(row["all_findings"] for row in details.values()) == len(report["findings"]),
        "unknown input number",
    )
    return details


def run_scanner(ref, directory, build, bm, catalog, pin, native):
    paths = [directory / f"{build}-{date}.vcf.gz" for date in DATES]
    cmd = [
        bm,
        "--mode",
        "offline",
        "radar",
        *paths,
        "--shards",
        catalog,
        "--expect",
        pin,
        "--limit",
        "100000",
        "--json",
    ]
    if native:
        cmd.extend(["--native", native])
    report = json.loads(subprocess.check_output(cmd, timeout=2400))
    return verify_locations(ref, report, build, pin, bool(native))


def recheck(vcfs=None, transitions=None, *, bm=None, catalog=None, pin=None, native=None):
    raw = PANEL.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == PANEL_SHA256, "unexpected weekly panel")
    panel = json.loads(gzip.decompress(raw))
    reference = panel["reference"]
    if vcfs is not None:
        check(build_reference(vcfs, reference["sources"]) == reference, "different VCF calls")
    review = panel["review"] if transitions is None else transitions.read_bytes().decode("utf-8")
    result = grade(reference, review)
    if bm:
        check(vcfs and catalog and pin, "whole-file replay requires vcfs, catalog and pin")
        result["whole_files"] = {
            build: run_scanner(reference["results"][build], vcfs, build, bm, catalog, pin, native)
            for build in ASSEMBLIES
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--vcfs", type=Path, help="also verify four complete pinned GRCh{37,38}-YYYYMMDD.vcf.gz files"
    )
    parser.add_argument("--transitions", type=Path, help="alternate TSV from weekly_check")
    parser.add_argument("--bm", help="also run this installed executable on the four complete input files")
    parser.add_argument("--catalog", type=Path, help="weekly radar directory for --bm")
    parser.add_argument("--expect", help="independently reviewed weekly radar SHA-256")
    parser.add_argument("--native", type=Path, help="optional trusted local scanner library for --bm")
    args = parser.parse_args()
    if args.bm and not (args.vcfs and args.catalog and args.expect):
        parser.error("--bm requires --vcfs, --catalog and --expect")
    if not args.bm and (args.catalog or args.expect or args.native):
        parser.error("provide --bm for a whole-file replay")
    print(
        json.dumps(
            recheck(
                args.vcfs,
                args.transitions,
                bm=args.bm,
                catalog=args.catalog,
                pin=args.expect,
                native=args.native,
            ),
            indent=2,
            sort_keys=True,
        )
    )
