"""Build two offline Visium control snapshots, their review workspace and a cited baseline read."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SOURCE = "https://github.com/HERRY423/Biomount/tree/main/examples/spatial-workflow"
RECORD = "spatial/demo-section/record.json"


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def prepare(work, case="mask"):
    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_CACHE_DIR=str(work / "cache"),
               BIOMOUNT_EGRESS_LEDGER=str(work / "egress.jsonl"))

    def cli(*args):
        return subprocess.check_output([sys.executable, "-m", "biomount", *map(str, args)], env=env)

    def capture(directory, frame, *, include_b=True, include_c=False, reverse=False):
        directory.mkdir(exist_ok=True)
        rows = ["A,1,0,0,10,20", f"B,{int(include_b)},1,1,30,40", f"C,{int(include_c)},2,0,50,20", "D,0,3,1,70,40"]
        if reverse:
            rows.reverse()
        (directory / "positions.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
        write(directory / "scale.json", {"spot_diameter_fullres": 12, "tissue_hires_scalef": 0.5, "tissue_lowres_scalef": 0.1})
        write(directory / "section.json", {"format": "biomount.visium.v1", "id": "demo-section", "assembly": "GRCh38",
              "section_identity": {"namespace": "biomount-fixtures", "accession": "slide-a-section-1"},
              "reference": {"assembly": "GRCh38", "name": "demonstration-reference", "release": "fixture-1"},
              "frame": frame, "pipeline_version": "fixture-1",
              "files": {"positions": "positions.csv", "scalefactors": "scale.json"}})
        cli("data", "import-spatial", "--release", directory.name, "--source-url", SOURCE, "--input", directory / "section.json")
        receipt = json.loads(cli("freeze", "--project", work / "project.json", "--store", work / "snapshots",
                                 "--use", "spatial-references=" + directory.name))
        return Path(receipt["directory"])

    write(work / "project.json", {"format": "biomount.project.v1", "name": "spatial-demo", "assembly": "GRCh38",
                                 "privacy": "offline", "spatial": ["demo-section"]})
    baseline = capture(work / "baseline", "fullres-A")
    current = capture(work / case, "fullres-B" if case == "frame" else "fullres-A",
                      include_b=case != "swap", include_c=case in ("mask", "swap"), reverse=case == "repack")
    workspace = work / ("workspace-" + case)
    cli("workspace", "build", "--baseline", baseline, "--current", current, "--out", workspace)
    # A portable read set may be used by both engines. Rebuilding a demo should yield the same example citations.
    reads = work / ("baseline-" + baseline.name + ".reads.json")
    if not reads.exists():
        cli("evidence", "read", "--snapshot", baseline, "--read-set", reads, "--pointer", "/tissue_spots", RECORD)
    cli("evidence", "cite", "--snapshot", baseline, "--read-set", reads, "--pointer", "/tissue_spots",
        "--claim", "spots-in-tissue", RECORD)
    return {"workspace": str(workspace), "reads": str(reads), "dependencies": str(HERE / "dependencies.json")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--case", choices=["mask", "swap", "frame", "repack"], default="mask")
    args = parser.parse_args()
    print(json.dumps(prepare(args.work.resolve(), args.case), indent=2))
