"""Build an offline synthetic RNA study pair without touching the user's active data."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def prepare(work):
    source = Path(__file__).resolve().parent
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(work / "data"),
               BIOMOUNT_CACHE_DIR=str(work / "cache"), BIOMOUNT_EGRESS_LEDGER=str(work / "ledger"))

    def cli(*args):
        return subprocess.check_output([sys.executable, "-m", "biomount", *map(str, args)], env=env).decode().strip()

    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    project = source / "project.json"
    captures = []
    for tag, cells in (("baseline", "cells.json"), ("current", "cells-current.json")):
        cli("data", "import-rna", "--release", tag, "--input", source / "bulk.json", "--input", source / cells,
            "--source-url", "https://example.org/synthetic-rna")
        receipt = json.loads(cli("freeze", "--project", project, "--store", work / "snapshots",
                                 "--use", "rna-studies=" + tag))
        captures.append(receipt["directory"])
    view = work / "workspace"
    ident = cli("workspace", "build", "--baseline", captures[0], "--current", captures[1], "--out", view)
    cli("workspace", "verify", view, "--expect", ident, "--replay")
    plan = json.loads(cli("workflow", "plan", "--workspace", view, "--dependencies", source / "dependencies.json"))
    (work / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    return {"workspace_id": ident, "workspace": str(view), "project": str(project), "data_dir": str(work / "data"),
            "actions": {k: v["action"] for k, v in plan["steps"].items()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    print(json.dumps(prepare(parser.parse_args().work.resolve()), indent=2))
