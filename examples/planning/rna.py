"""Rank the impact of every unavailable adjusted value in a pinned nf-core table."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[2] / "tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv"
PIN = "6a34dc13015c143aa885282024913917736c469e83984f44b867ea218c3c69a1"


def prepare(out, source=SOURCE):
    """Write a recipe and the unmodified source. Keep all 982 rows for verification."""
    raw = source.read_bytes()
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("unexpected nf-core table")
    claims = {}
    for row in csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"):
        if row["padj"] != "NA":
            continue
        name = row["gene_id"]
        test = ["<", ["de", name, "padj"], 0.05]
        effect = ["de", name, "log2FoldChange"]
        for tag, cutoff in (("half", .5), ("one", 1), ("two", 2)):
            claims[name + "-" + tag] = ["all", test, [">", effect, cutoff]]
        claims[name + "-abundant"] = [
            "all", test, [">", effect, 1], [">", ["de", name, "baseMean"], 100]]
    plan = dict(name="missing-adjustments", public=True, claims=claims,
                tables={"de": dict(role="artifact", path="de.tsv", key="gene_id")})
    out.mkdir(parents=True, exist_ok=False)
    (out / "de.tsv").write_bytes(raw)
    (out / "plan.json").write_bytes((json.dumps(plan, indent=2) + "\n").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    prepare(parser.parse_args().out)
