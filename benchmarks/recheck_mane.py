"""Check two operator-supplied MANE summary releases against snapshot drift, entirely offline."""

import argparse
import csv
import gzip
import json
from pathlib import Path

from biomount.config import DEFAULT_GENES

from .recheck_vcv import offline_cli


def selections(path):
    with path.open("rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    records = {}
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["MANE_status"].replace("_", " ") == "MANE Select":
                hgnc = row["HGNC_ID"]
                if hgnc in ("", "-"):
                    continue
                tx = (row["Ensembl_nuc"].split(".")[0], row["RefSeq_nuc"].split(".")[0])
                if hgnc in records and records[hgnc][1] != tx:
                    raise ValueError(f"multiple MANE Select assignments for {hgnc}")
                records[hgnc] = (row["symbol"], tx)
    if not records:
        raise ValueError("no MANE Select records in release")
    return records


def validate(old, new, old_tag, new_tag, out):
    tables = [selections(p) for p in (old, new)]
    a, b = tables
    changed = sorted(hgnc for hgnc in a.keys() & b.keys() if a[hgnc][1] != b[hgnc][1])
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    project = out / "project.json"
    project.write_text(json.dumps({"format": "biomount.project.v1", "name": "mane-panel", "assembly": "GRCh38",
                                   "genes": DEFAULT_GENES}))
    baseline = None
    for path, tag in ((old, old_tag), (new, new_tag)):
        version = tag.removeprefix("v")
        url = f"https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_{version}/MANE.GRCh38.v{version}.summary.txt.gz"
        offline_cli(out, "data", "install", "mane", "--input", path, "--release", tag, "--source-url", url)
        if baseline is None:
            baseline = Path(offline_cli(out, "freeze", "--project", project, "--store", out / "frozen")["directory"])
    directory = out / "drift"
    offline_cli(out, "recheck", baseline, "--against", "current", "--use", "mane=" + new_tag, "--out", directory, codes=(0, 1))
    report = json.loads((directory / "drift.json").read_bytes())
    # Read panel HGNC IDs from the actual frozen identity index to cover HGNC aliases.
    identities = json.loads((baseline / "manifest.json").read_bytes())["entities"]
    panel = {r["hgnc_id"] for r in identities.values() if r.get("hgnc_id")}
    expected = set(changed) & panel
    observed = {r["entity"]["hgnc_id"] for r in report["items"] if r["rule"] == "mane.select.transcript"
                and r["status"] == "IDENTITY_CHANGED" and r["entity"].get("hgnc_id") in a.keys() & b.keys()}
    return {"baseline_release": old_tag, "current_release": new_tag, "scope": "stable MANE Select replacements",
            "all_replacements": [{"hgnc_id": g, "symbol": b[g][0], "from": a[g][1], "to": b[g][1]} for g in changed],
            "expected_panel_hgnc_ids": sorted(expected), "observed_panel_hgnc_ids": sorted(observed),
            "missing": sorted(expected - observed), "unexpected": sorted(observed - expected), "drift_id": report["drift_id"]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--old", type=Path, required=True)
    p.add_argument("--new", type=Path, required=True)
    p.add_argument("--old-release", required=True)
    p.add_argument("--new-release", required=True)
    p.add_argument("--out", type=Path, required=True)
    opts = p.parse_args()
    result = validate(opts.old, opts.new, opts.old_release, opts.new_release, opts.out.resolve())
    print(json.dumps(result, indent=2))
    return int(bool(result["missing"] or result["unexpected"]))


if __name__ == "__main__":
    raise SystemExit(main())
