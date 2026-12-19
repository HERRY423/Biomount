"""Recreate the co-located ALT controls from the independently read weekly VCFs."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DESIGN = HERE / "design.json"
PLAN = json.loads(DESIGN.read_bytes())
PANEL = HERE.parents[1] / "weekly-panel.json.gz"
DATES = ("20261208", "20261215")
SKIP = {"VCV000004645", "VCV000001583"}
KINDS = ("new_conflict", "conflict_to_tier", "tier_shift")
BANDS = {
    "B": ("Benign", "Likely_benign", "Benign/Likely_benign"),
    "P": ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"),
    "U": ("Uncertain_significance",),
    "!": ("Conflicting_classifications_of_pathogenicity", "Conflicting_interpretations_of_pathogenicity"),
}
GROUP = {label: k for k, labels in BANDS.items() for label in labels}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def packed(row):
    return json.dumps(row, sort_keys=True, allow_nan=False, separators=(",", ":"))


def digest(data):
    return sha256(data).hexdigest()


def panel():
    check(
        digest(DESIGN.read_bytes()) == "78f6ce230c567b33d2f74fd6e7d714a2ed44e0638e42b8e4e1df5e15415d4b2e",
        "unexpected design",
    )
    data = PANEL.read_bytes()
    check(digest(data) == PLAN["panel_sha256"], "unexpected weekly panel")
    return json.loads(gzip.decompress(data))["reference"]


def targets(reference):
    result = defaultdict(list)
    for record in reference["results"]["GRCh38"]["changes"]:
        chrom, pos, ref, alt = record["site"].split(":")[1].split("-")
        if len(ref) == len(alt) == 1:
            result[f"{chrom}:{pos}"].append(record)
    return {s: r[0] for s, r in result.items() if len(r) == 1 and r[0]["vcv"] not in SKIP}


def extract(folder):
    """One bounded projection per complete source. Preserve physical lines and raw CLNSIG."""
    ref = panel()
    sites = targets(ref)
    wanted = {tuple(k.encode().split(b":")) for k in sites}
    out = {}
    for date in DATES:
        key = "GRCh38-" + date
        src = folder / (key + ".vcf.gz")
        expected = ref["sources"][key]
        with src.open("rb") as stream:
            h = sha256()
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                h.update(chunk)
            check(h.hexdigest() == expected["sha256"], "wrong VCF")
        matches = defaultdict(list)
        with gzip.open(src, "rb") as stream:
            for line, raw in enumerate(stream, 1):
                if raw.startswith(b"#"):
                    continue
                chrom, pos, rest = raw.split(b"\t", 2)
                if (chrom, pos) not in wanted:
                    continue
                var, base, alt, _, _, info = rest.decode().strip().split("\t")
                if len(base) != 1 or len(alt) != 1 or alt not in "ACGT" or base == alt:
                    continue
                fields = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
                locus = (chrom + b":" + pos).decode()
                matches[locus].append(
                    dict(
                        line=line,
                        vcv=f"VCV{int(var):09}",
                        ref=base,
                        alt=alt,
                        allele_id=fields["ALLELEID"],
                        label=fields.get("CLNSIG", "."),
                    )
                )
        check(set(matches) == set(sites), "missing site in projection")
        out[date] = dict(matches)
    return out


def select(data):
    ref = panel()
    sites = targets(ref)
    check(set(data) == set(DATES) and all(set(m) == set(sites) for m in data.values()), "missing loci")
    strata = {kind: [] for kind in KINDS}
    for locus, event in sites.items():
        rows = [data[day][locus] for day in DATES]
        (base, alt) = event["site"].split("-")[-2:]
        linked = []
        for allele in "ACGT":
            records = [[x for x in group if x["ref"] == base and x["alt"] == allele] for group in rows]
            if not all(len(r) == 1 for r in records):
                continue
            a, b = (r[0] for r in records)
            if not all(a[k] == b[k] for k in ("vcv", "allele_id")):
                continue
            if a["label"] not in GROUP or b["label"] not in GROUP:
                continue
            if allele == alt:
                check(
                    (a["line"], b["line"], a["label"], b["label"], a["vcv"], a["allele_id"])
                    == tuple(
                        event[k]
                        for k in ("baseline_line", "current_line", "left", "right", "vcv", "allele_id")
                    ),
                    "wrong labeled row",
                )
            elif a["label"] != b["label"] or a["vcv"] == event["vcv"] or a["allele_id"] == event["allele_id"]:
                continue
            linked.append(
                dict(
                    alt=allele,
                    allele_id=a["allele_id"],
                    vcv=a["vcv"],
                    lines=[a["line"], b["line"]],
                    before=GROUP[a["label"]],
                    after=GROUP[b["label"]],
                )
            )
        changed = [r for r in linked if r["alt"] == alt]
        stable = [r for r in linked if r["alt"] != alt]
        if len(changed) == 1 and stable:
            (item,) = changed
            check(item["before"] != item["after"], "no changed ALT")
            rank = digest(("biomount-pair/v1/" + item["vcv"]).encode())
            strata[event["kind"]].append((rank, dict(locus=locus, ref=base, changed=item, stable=stable[0])))
    for group in strata.values():
        group.sort(reverse=True)
    counts = {k: len(v) for k, v in strata.items()}
    picked = []
    while any(strata.values()) and len(picked) < PLAN["max_loci"]:
        for kind, group in strata.items():
            if group and len(picked) < PLAN["max_loci"]:
                rank, item = group.pop()
                picked.append(dict(kind=kind, rank=rank, **item))
    return dict(snv_loci=len(sites), eligible=counts, selected=picked)


def build(data):
    """Change only the assignment of ALLELEID within each triplet. No answer in the solver packet."""
    summary = select(data)
    queries, gold = {}, {}
    for i, row in enumerate(summary["selected"]):
        target, other = row["changed"], row["stable"]
        pair = (target, other)
        ordered = pair[::-1] if i % 2 else pair
        visible = pair[::-1] if (i // 2) % 2 else pair
        meta = [{k: r[k] for k in ("alt", "allele_id", "before", "after")} for r in visible]
        number = "A" if (i // 4) % 2 == 0 else "R"
        ids = [r["allele_id"] for r in ordered]
        for condition, assigned, action in (
            ("exact", ids, "review"),
            ("swapped", ids[::-1], "block"),
            ("incomplete", ids[:1], "hold"),
        ):
            if number == "R":
                assigned = ["."] + assigned
            q = dict(
                locus=row["locus"],
                ref=row["ref"],
                alt=[r["alt"] for r in ordered],
                number=number,
                ids=assigned,
                table=meta,
            )
            key = digest(packed(q).encode())[:16]
            check(key not in queries, "duplicate trial")
            queries[key] = q
            gold[key] = dict(
                locus=row["locus"],
                condition=condition,
                event=row["kind"],
                answer=[ordered.index(target) + 1, action],
            )
    return summary, dict(sorted(queries.items())), gold


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="complete dated GRCh38 VCFs, matching the weekly panel")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = extract(args.folder)
    with args.out.open("xb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
            z.write((packed(rows) + "\n").encode())
    summary, queries, keys = build(rows)
    print("unique SNV sites", summary["snv_loci"], "eligible", summary["eligible"])
    print("selected", Counter(r["kind"] for r in summary["selected"]), "tasks", len(queries))
    print("archive sha256", digest(args.out.read_bytes()))
