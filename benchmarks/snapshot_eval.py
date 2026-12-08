"""Build a private snapshot and submit evidence read via CLI, MCP, FUSE, or files."""

import argparse
import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from contextlib import closing
from pathlib import Path

from biomount.evaluation import grade
from biomount.projects import json_bytes
from biomount.snapshots import Snapshot
from . import routes


def submission(reader):
    manifest = json.loads(reader.read("manifest.json"))
    index = json.loads(reader.read("evidence.json"))
    rows = []
    for record in index["records"]:
        if record["kind"] == "variant":
            path = record["path"]
            body = reader.read(path)
            for item in json.loads(body)["results"]:
                row = {field: item[field] for field in ("input", "annotation_status", "normalization_status", "spdi", "vrs_id")}
                rows.append({**row, "existing_ids": item.get("existing_ids", []),
                             "path": path, "sha256": hashlib.sha256(body).hexdigest()})
    return {"snapshot_id": manifest["snapshot_id"], "variants": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path)
    parser.add_argument("--snapshot", type=Path)
    parser.add_argument("--route", choices=["mcp", "mcpfs", "directory", "cli"], default="mcp")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        store = args.store.resolve() if args.store else work / "snapshots"
        if args.snapshot:
            snapshot = Snapshot(args.snapshot)
        else:
            env = {**os.environ, "BIOMOUNT_L0_SNAPSHOT": "", "BIOMOUNT_HGNC_TSV": "", "BIOMOUNT_CLINVAR_INDEX": "",
                   "BIOMOUNT_REFERENCE_DIR": "", "BIOMOUNT_PROJECT": "", "BIOMOUNT_SNAPSHOT": ""}
            run = subprocess.run([sys.executable, "-m", "biomount", "--private", "freeze", "--store", str(store),
                                  "--project", str(routes.ROOT / "examples" / "variant-audit.project.json")],
                                 check=True, capture_output=True, cwd=routes.ROOT, env=env)
            receipt = json.loads(run.stdout)
            snapshot = Snapshot(receipt["directory"], receipt["snapshot_id"])
        readers = {"directory": lambda: routes.Directory(snapshot.root), "cli": lambda: routes.CLI(snapshot),
                   "mcp": lambda: routes.MCP(snapshot), "mcpfs": lambda: routes.Mount(snapshot, work)}
        with closing(readers[args.route]()) as reader:
            report = submission(reader)
        good = grade(snapshot, report)
        wrong = copy.deepcopy(report)
        wrong["variants"][0]["sha256"] = "0" * 64
        bad = grade(snapshot, wrong)
        summary = {"snapshot_id": snapshot.id, "route": args.route, "grade": good, "wrong_digest_control": bad}
        if args.store:
            store.mkdir(parents=True, exist_ok=True)
            target = store / f"submission-{snapshot.id}-{args.route}.json"
            data = json_bytes(report)
            if target.exists() and target.read_bytes() != data:
                raise ValueError("a different submission already exists at the demo output path")
            target.write_bytes(data)
            summary.update(directory=str(snapshot.root), submission=str(target.resolve()))
        print(json.dumps(summary, indent=2))
        return 0 if good["pass"] and not bad["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
