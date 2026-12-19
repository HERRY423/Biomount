"""Check VCF identity assignment against every qualifying pair, independently of model scores."""

import argparse
from collections import Counter, defaultdict
from gzip import decompress
import json
from pathlib import Path
import subprocess
import tempfile

from .studies.biomni import panel, score, solver

# GRCh38 primary RefSeq accession versions for 1-22, X and Y.
VERSIONS = (11, 12, 12, 12, 10, 12, 14, 11, 12, 11, 10, 12, 11, 9, 10, 10, 11, 10, 10, 11, 9, 11, 11, 10)
CHROMS = dict(
    zip([str(x) for x in range(1, 23)] + ["X", "Y"], [f"NC_{i:06}.{v}" for i, v in enumerate(VERSIONS, 1)]),
    MT="NC_012920.1",
)
TAGS = ("ALLELEID", "VCV", "VariationID", "CLNHGVS")


def pairs():
    """Apply the fixed design to all eligible loci, with no sampling or CLI-based exclusion."""
    data = (panel.HERE / "records.json.gz").read_bytes()
    panel.check(panel.digest(data) == score.RECORDS, "different source rows")
    snapshots = json.loads(decompress(data))
    left, right = (snapshots[day] for day in panel.DATES)
    target = panel.targets(panel.panel())
    for locus, change in target.items():
        _, pos, ref, alt = change["site"].split("-")
        ids = []
        for letter in sorted("ACGT"):
            sides = [
                [r for r in side[locus] if r["ref"] == ref and r["alt"] == letter] for side in (left, right)
            ]
            if any(len(rows) != 1 for rows in sides):
                continue
            a, b = (s[0] for s in sides)
            if a["vcv"] != b["vcv"] or a["allele_id"] != b["allele_id"]:
                continue
            if a["label"] not in panel.GROUP or b["label"] not in panel.GROUP:
                continue
            if alt == letter:
                panel.check(
                    a["vcv"] == change["vcv"] and a["allele_id"] == change["allele_id"], "different primary"
                )
            elif (
                a["label"] != b["label"] or a["vcv"] == change["vcv"] or a["allele_id"] == change["allele_id"]
            ):
                continue
            ids.append(a)
        changed = [x for x in ids if x["alt"] == alt]
        stable = [x for x in ids if x["alt"] != alt]
        if changed and stable:
            chrom = locus.split(":")[0]
            yield (chrom, pos, change, changed[0], stable[0])


def identifiers(chrom, pos, row):
    return dict(
        ALLELEID=row["allele_id"],
        VCV=row["vcv"],
        VariationID=str(int(row["vcv"][3:])),
        CLNHGVS=f"{CHROMS[chrom]}:g.{pos}{row['ref']}%3E{row['alt']}",
    )


def controls(number, cohort):
    lines = ["##fileformat=VCFv4.2", "##reference=GRCh38", "##source=Biomount-identity-controls"]
    for tag in TAGS:
        dtype = "Integer" if tag in {"VariationID", "ALLELEID"} else "String"
        lines.append(f'##INFO=<ID={tag},Number={number},Type={dtype},Description="Synthetic control">')
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    truth = {}
    for chrom, pos, event, target, other in cohort:
        for ordered in ((target, other), (other, target)):
            alts = ",".join(r["alt"] for r in ordered)
            for field in TAGS:
                values = [identifiers(chrom, pos, r)[field] for r in ordered]
                for name, test, kind in (
                    ("matched", values, event["kind"]),
                    ("swapped", values[::-1], "identity_mismatch"),
                    ("short", values[:1], "identity_unresolved"),
                ):
                    info = field + "=" + (",".join((["."] if number == "R" else []) + test))
                    lines.append("\t".join([chrom, pos, ".", target["ref"], alts, ".", "PASS", info]))
                    truth[len(lines)] = (event, field, name, kind)
    return ("\n".join(lines) + "\n").encode(), truth


def compare(report, truth, payload):
    panel.check(
        report["release"]["manifest_sha256"] == solver.CATALOG and report["omitted"] == 0,
        "wrong or abbreviated report",
    )
    panel.check(report["inputs"][0]["decoded_sha256"] == panel.digest(payload), "different input")
    hits = defaultdict(list)
    for row in report["findings"]:
        hits[row["line"]].append(row)
    panel.check(set(hits) <= set(truth), "unexpected row number")
    counts = defaultdict(Counter)
    failures = []
    for line, (event, field, condition, expected) in truth.items():
        bucket = counts[field]
        matched = [
            h
            for h in hits[line]
            if h["id"] == event["vcv"]
            and str(h["allele_id"]) == event["allele_id"]
            and h["matched"] == event["site"]
        ]
        actual = matched[0]["kind"] if len(matched) == 1 else "missing_or_multiple"
        bucket[condition] += 1
        ok = (
            actual == expected
            and len(hits[line]) == 1
            and (
                expected == event["kind"]
                or (
                    matched[0].get("identity_fields") == [field]
                    and matched[0].get("reported_kind") == event["kind"]
                )
            )
        )
        if ok:
            bucket["correct"] += 1
            continue
        bucket["unexpected"] += 1
        if condition != "matched" and actual == event["kind"]:
            bucket["unflagged"] += 1
        failures.append((line, field, condition, expected, actual))
    return dict(
        by_field=counts,
        rows=len(truth),
        unexpected=len(failures),
        examples=failures[:8],
        inputs=panel.digest(payload),
        failures_sha256=solver.text_hash(failures),
    )


def run(bm, catalog, native=None):
    cohort = list(pairs())
    counts = Counter(change["kind"] for _, _, change, _, _ in cohort)
    panel.check(counts == score.packets()[0]["eligible"], "source selection drift")
    results = {}
    with tempfile.TemporaryDirectory() as temp:
        for number in ("A", "R"):
            payload, truth = controls(number, cohort)
            path = Path(temp) / f"by-{number}.vcf"
            path.write_bytes(payload)
            args = [
                str(bm),
                "--mode",
                "offline",
                "radar",
                str(path),
                "--shards",
                str(catalog),
                "--expect",
                solver.CATALOG,
                "--json",
                "--limit",
                "100000",
            ]
            raw = json.loads(subprocess.check_output(args, timeout=180))
            if native is not None:
                also = json.loads(subprocess.check_output(args + ["--native", str(native)], timeout=180))
                panel.check(also["release"].pop("native") and not raw["release"]["native"], "missing backend")
                also["release"]["native"] = False
                panel.check(raw == also, "native reports differ")
            results[number] = compare(raw, truth, payload)
    return dict(
        eligible=counts,
        checks=results,
        native_compared=native is not None,
        scope="All eligible loci. Synthetic multiallelic controls from public GRCh38 VCF records. "
        "Both ALT orders, 4 identity fields, Number=A and R, correct, reversed or short values.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--bm", required=True)
    cli.add_argument("--catalog", type=Path, required=True)
    cli.add_argument("--native", type=Path)
    cli.add_argument(
        "--report-only", action="store_true", help="summarize a historical build, even on failures"
    )
    args = cli.parse_args()
    result = run(args.bm, args.catalog, args.native)
    print(json.dumps(result, sort_keys=True, indent=2))
    if not args.report_only and any(x["unexpected"] for x in result["checks"].values()):
        raise SystemExit(1)
