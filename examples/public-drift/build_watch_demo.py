"""Rebuild the small, public, offline watch exercise. No local study is read."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.recheck_vcv import COLUMNS, SOURCE, offline_cli

ARCHIVE = ROOT / "benchmarks/results/recheck-vcv-pairs.json"
ARCHIVE_SHA256 = "ea8bd3553638a69b90d8375b5776e0f5a038543e7b1674e6b4f367431a3653d9"
NOTICE = """Source: NCBI ClinVar, https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/
Public VCV records VCV000598618.1, VCV000598618.10 and VCV000587514.5.
The publisher covers only VCV000598618. The example snapshot also contains
VCV000587514. No patient data. Not a current or official advisory.
The frozen manifest includes the source and attribution for MyGene.info.
Source fixture: benchmarks/results/recheck-vcv-pairs.json (SHA-256 %s).
Rebuild with examples/public-drift/build_watch_demo.py. Runtime versions and
code hashes affect snapshot IDs. Review the result before changing either pin.
""" % ARCHIVE_SHA256


def build(work, out, pair_only=False):
    raw = ARCHIVE.read_bytes()
    if sha256(raw).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("unexpected public revision archive")
    pairs = {pair["a"]["id"]: pair for pair in json.loads(raw)["pairs"] if pair["panel_gene"] == "BRAF"}
    project = work / "panel.json"
    project.write_text(json.dumps({"format": "biomount.project.v1", "name": "public-watch-demo",
                                   "assembly": "GRCh38", "genes": ["BRAF"]}), encoding="utf-8")

    def capture(tag, records):
        table = work / (tag + ".tsv")
        with table.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow([*COLUMNS, "VCV"])
            for row in records:
                writer.writerow([row["allele"], row["id"], ";".join(row["genes"]), row["assembly"], row["chrom"],
                                 row["pos"], row["ref"], row["alt"], row["class"], row["review"], row["submitters"],
                                 row["date"], row["accession"]])
        offline_cli(work, "data", "install", "clinvar-variants", "--input", table,
                    "--release", tag, "--source-url", SOURCE)
        info = offline_cli(work, "freeze", "--project", project, "--store", work / "frozen")
        return Path(info["directory"])

    old = capture("publisher-old", [pairs[598618]["a"]])
    new = capture("publisher-new", [pairs[598618]["b"]])
    if pair_only:
        with zipfile.ZipFile(out, "x") as archive:
            archive.writestr(zipfile.ZipInfo("NOTICE.txt"), NOTICE.encode())
            for side, source in (("baseline", old), ("current", new)):
                for path in sorted(source.rglob("*")):
                    if path.is_file():
                        name = side + "/" + path.relative_to(source).as_posix()
                        archive.writestr(zipfile.ZipInfo(name), path.read_bytes(), compress_type=zipfile.ZIP_DEFLATED)
        return {"archive_sha256": sha256(out.read_bytes()).hexdigest(), "baseline": old.name, "current": new.name}
    local = capture("reader", [pairs[587514]["a"], pairs[598618]["a"]])
    published = work / "published"
    info = offline_cli(work, "advisory", "build", "--public", "--source", "clinvar", "--stream",
                       "watch-demo", "--observed", "2026-12-12", "--baseline", old, "--current", new,
                       "--out", published)
    files = {"NOTICE.txt": NOTICE.encode(), "feed.json": (published / "feed.json").read_bytes()}
    for path in sorted(local.rglob("*")):
        if path.is_file():
            files["snapshot/" + path.relative_to(local).as_posix()] = path.read_bytes()
    with zipfile.ZipFile(out, "x") as archive:
        for name, content in files.items():
            archive.writestr(zipfile.ZipInfo(name), content, compress_type=zipfile.ZIP_DEFLATED)
    return {"archive_sha256": sha256(out.read_bytes()).hexdigest(), "feed_id": info["feed_id"],
            "snapshot": local.name, "entries": len(files)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--pair-only", action="store_true", help="build the bm init snapshots")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        print(json.dumps(build(Path(folder), args.out, args.pair_only), indent=2))
