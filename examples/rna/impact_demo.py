"""Four activation events in an isolated registry. All inputs are synthetic."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def prepare(work):
    source = Path(__file__).resolve().parent
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    inputs = work / "inputs"
    inputs.mkdir()
    for f in source.iterdir():
        if f.is_file() and f.suffix in (".json", ".tsv", ".gtf", ".gmt"):
            shutil.copy(f, inputs)
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(work / "data"),
               BIOMOUNT_CACHE_DIR=str(work / "cache"), BIOMOUNT_EGRESS_LEDGER=str(work / "ledger"))

    def cli(*args):
        return json.loads(subprocess.check_output([sys.executable, "-m", "biomount", *map(str, args)], env=env))

    study = json.loads((inputs / "cells.json").read_text())
    study["gsea"] = {"min_size": 2, "max_size": 10, "permutations": 999, "seed": 17}
    project = json.loads((inputs / "project.json").read_text())
    project["transcriptomes"] = ["cells-demo"]
    project["claims"] = [{"id": "cohort-pathways", "axis": "enrichment", "supports": "up",
                          "text": "合成研究的通路证据需在版本变化后重新判读",
                          "evidence": ["transcriptome/cells-demo/record.json"]}]
    (inputs / "project.json").write_text(json.dumps(project))
    matrix = inputs / "cells-counts.tsv"
    rows = [line.split("\t") for line in matrix.read_text().splitlines()]
    # Give Beta a nonconstant ranking without changing any Alpha cell.
    for i in range(1, 9):
        for j, cell in enumerate(rows[0]):
            if cell.endswith("c") and cell[1:3] >= "06":
                rows[i][j] = str(2 * i)

    def install(tag, previous=None):
        matrix.write_text("".join("\t".join(row) + "\n" for row in rows))
        (inputs / "study.json").write_text(json.dumps(study))
        result = cli("data", "import-rna", "--release", tag, "--input", inputs / "study.json",
                     "--source-url", "https://example.org/synthetic-rna", *(["--reuse", previous] if previous else []))
        if previous:
            return result["reuse"]

    install("v1")
    cli("impact", "register", "--name", "rna", "--project", inputs / "project.json",
        "--dependencies", inputs / "impact.json")
    rows[1][2] = "180"
    count_change = install("v2", "v1")
    study["files"]["gmt"] = "current.gmt"
    set_change = install("v3", "v2")
    cli("data", "use", "rna-studies", "v1")
    result = cli("impact", "verify", "--name", "rna")
    first, second, last = result["events"]
    assert count_change["reused_groups"] == {"differential": 1, "gsea": 1}
    assert set_change["reused_groups"] == {"differential": 2}
    assert first["actions"] == {"rerun": 5, "reuse": 2}
    assert second["actions"] == {"rerun": 6, "reuse": 1}
    assert last["actions"] == {"reuse": 7}
    receipts = {"counts": count_change, "gmt": set_change, "head": result["head"]}
    (work / "receipts.json").write_text(json.dumps(receipts, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    print(json.dumps(prepare(parser.parse_args().work.resolve()), indent=2))
