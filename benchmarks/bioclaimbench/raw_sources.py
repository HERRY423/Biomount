"""Reconstruct the panel from the pinned, compressed NCBI monthly exports."""

import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MONTHS = ("2020-12", "2026-12")
COLUMNS = ("#AlleleID", "VariationID", "HGNC_ID", "GeneSymbol", "Assembly", "Chromosome", "PositionVCF",
           "ReferenceAlleleVCF", "AlternateAlleleVCF", "ClinicalSignificance", "ReviewStatus")


def checksum(path):
    h = sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def project(directory, month, out):
    catalog = json.loads((ROOT / "examples/clinvar-months/catalog.json").read_bytes())
    meta = catalog[month]
    path = directory / meta["name"]
    if checksum(path) != meta["sha256"]:
        raise ValueError("NCBI archive pin mismatch")
    with gzip.open(path, "rb") as src, out.open("x", encoding="utf8", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        header = next(src).decode().rstrip().split("\t")
        indexes = [header.index(key) for key in COLUMNS]
        for line in src:
            number = int(line.partition(b"\t")[0])
            if number <= 150000 or 1800000 <= number < 1840000:
                row = line.decode().rstrip("\r\n").split("\t")
                writer.writerow([row[i] for i in indexes])


HGNC = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
HGNC_PIN = "40c6b8be5076a51627fad2ce94a7d3b454d02eeae29a235548b1d73834bca4ea"
GENES = ["hgnc_id", "symbol", "alias_symbol", "prev_symbol", "status"]


def table(path):
    with path.open(encoding="utf8", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def build(work, hgnc, out):
    """Sample distinct SNVs. Preserve both builds, uncollapsed labels and genuine gaps."""
    from collections import defaultdict
    if checksum(hgnc) != HGNC_PIN:
        raise ValueError("HGNC export pin mismatch")
    genes = {r["hgnc_id"]: r for r in table(hgnc) if r["status"] == "Approved"}
    pool = defaultdict(dict)
    ambiguous = set()
    for month in MONTHS:
        for row in table(work / (month + ".tsv")):
            key = row["#AlleleID"]
            k = (month, row["Assembly"])
            if k in pool[key]:
                ambiguous.add(key)
            pool[key][k] = row
    t0, t1 = MONTHS
    quotas = dict(absent=260, conflict=210, changed=260, stable=270)
    selected, renamed = {}, []
    for key in sorted(pool, key=lambda x: sha256(x.encode()).digest()):
        group = pool[key]
        a, b = (group.get((m, "GRCh38")) for m in MONTHS)
        if key in ambiguous or not b or b["HGNC_ID"] not in genes or (t1, "GRCh37") not in group:
            continue
        if not all(b[f] in list("ACGT") for f in COLUMNS[7:9]) or not b["PositionVCF"].isdigit():
            continue
        if a and any(a[k] != b[k] for k in (*COLUMNS[:3], *COLUMNS[5:9])):
            continue
        if not a and (int(key) < 1800000 or (t0, "GRCh37") in group):
            continue
        gene = genes[b["HGNC_ID"]]
        if any(r["GeneSymbol"] not in [gene["symbol"], *gene["prev_symbol"].split("|"),
                                         *gene["alias_symbol"].split("|")] for r in group.values()):
            continue
        outcome = ("absent" if not a else "conflict" if b["ClinicalSignificance"].startswith("Conflicting ")
                   else "changed" if a["ClinicalSignificance"] != b["ClinicalSignificance"] else "stable")
        if any(r["GeneSymbol"] != gene["symbol"] for r in group.values()):
            renamed.append(key)
        if quotas[outcome]:
            selected[key] = group
            quotas[outcome] -= 1
    if any(quotas.values()):
        raise ValueError(quotas)
    for key in renamed[:60]:
        selected[key] = pool[key]
    out.mkdir()
    def write(name, columns, rows):
        with (out / name).open("x", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
    for month in MONTHS:
        write(month + ".tsv", COLUMNS, (r for k in sorted(selected, key=int)
              for (stamp, _), r in selected[k].items() if stamp == month))
    latest = [group[t1, "GRCh38"] for group in selected.values()]
    write("names.tsv", GENES, (genes[k] for k in sorted({r["HGNC_ID"] for r in latest})))
    with (out / "queries.vcf").open("x", encoding="utf8", newline="") as queries:
        queries.write("##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in sorted(latest, key=lambda r: (r["Chromosome"], int(r["PositionVCF"]))):
            queries.write("\t".join([r["Chromosome"],r["PositionVCF"],"A"+r["#AlleleID"],
                                     r["ReferenceAlleleVCF"],r["AlternateAlleleVCF"],".",".","."])+"\n")
    print({f.name: checksum(f) for f in out.iterdir()})


if __name__ == "__main__":
    from argparse import ArgumentParser
    from tempfile import TemporaryDirectory
    parser = ArgumentParser(description=__doc__)
    for key in ("archives", "hgnc", "out"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        for month in MONTHS:
            project(args.archives, month, Path(folder) / (month + ".tsv"))
        build(Path(folder), args.hgnc, args.out)
