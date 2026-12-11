"""Offline replay of public HumanPilot section 151673 from checksum-pinned provider exports."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

from prepare import write
import subprocess
import sys

REV = "044446d6bd8fc154aa74f7be62ec67effb1ec376"
SOURCE = f"https://github.com/LieberInstitute/HumanPilot/tree/{REV}/10X/151673"
POSITIONS, SCALES, METRICS = "tissue_positions_list.txt", "scalefactors_json.json", "metrics_summary_csv.csv"
DIGESTS = {POSITIONS: "c1ce0eafc855982bb2a9773f147ce6c5aef68dfd06600caa8a7e7a0e6f7cc5e8",
           SCALES: "91c4beb9ca8145855a6a6df0a00eda6541931fc12d82d09cf8f01c9c15179dbc",
           METRICS: "1a7e180ed06100fc3ee0ad1bbfc6de9a4d1fe764fe9d30e832e27efe5428aba1"}


def replay(source, work):
    for name, expected in DIGESTS.items():
        if hashlib.sha256((source / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"unexpected HumanPilot source bytes for {name}")
    with (source / METRICS).open(newline="") as stream:
        expected_count = int(next(csv.DictReader(stream))["Estimated Number of Spots"].replace(",", ""))
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_CACHE_DIR=str(work / "cache"),
               BIOMOUNT_EGRESS_LEDGER=str(work / "egress.jsonl"))

    def cli(*args):
        return subprocess.check_output([sys.executable, "-m", "biomount", *map(str, args)], env=env)

    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    name = "humanpilot-151673"
    project = work / "project.json"
    write(project, {"format": "biomount.project.v1", "name": name, "assembly": "GRCh38", "spatial": [name], "privacy": "offline"})
    captures = []
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        root = Path(tmp)
        # Reference and pipeline labels are transcribed from the same revision's 151673_web_summary.html.
        write(root / "section.json", {"format": "biomount.visium.v1", "id": name, "assembly": "GRCh38",
              "section_identity": {"namespace": "LieberInstitute/HumanPilot", "accession": "151673"},
              "reference": {"name": "GRCh38", "assembly": "GRCh38", "release": "3.0.0"},
              "frame": "humanpilot-151673-fullres", "pipeline_version": "4509.7.5",
              "files": {"positions": POSITIONS, "scalefactors": SCALES}})
        for filename in (POSITIONS, SCALES):
            shutil.copyfile(source / filename, root / filename)
        for release in ("humanpilot-" + REV[:12], "encoding-control"):
            if release == "encoding-control":
                positions = root / POSITIONS
                header = "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres"
                positions.write_text("\n".join([header, *reversed(positions.read_text().splitlines())]) + "\n")
            cli("data", "import-spatial", "--input", root / "section.json", "--release", release, "--source-url", SOURCE)
            captures.append(Path(json.loads(cli("freeze", "--store", work / "snapshots", "--project", project,
                                                "--use", "spatial-references=" + release))["directory"]))
    workspace = work / "workspace"
    cli("workspace", "build", "--baseline", captures[0], "--current", captures[1], "--out", workspace)
    report = json.loads(cli("read", "--workspace", workspace, "diff/drift.json"))
    section = json.loads(cli("read", "--snapshot", captures[0], f"spatial/{name}/record.json"))
    if not (section["tissue_spots"] == expected_count and report["evidence_equal"] is True
            and report["archive_equal"] is False and report["summary"]["material"] == 0):
        raise ValueError("provider spot count or encoding control differed from expected evidence")
    print(json.dumps({"workspace": str(workspace), "source": SOURCE, "section": name, "total_spots": section["total_spots"],
                      "tissue_spots": section["tissue_spots"], "provider_spots": expected_count,
                      "pixel_bounds_xy": section["pixel_bounds_xy"], "evidence_equal": report["evidence_equal"],
                      "archive_equal": report["archive_equal"], "by_status": report["summary"]["by_status"]}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    replay(args.source.resolve(), args.work.resolve())
