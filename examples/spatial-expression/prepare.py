"""Build a private, offline demo release pair without touching the user's active data."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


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
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        root = Path(tmp)
        spec = json.loads((source / "section.json").read_bytes())
        for filename in spec["files"].values():
            shutil.copyfile(source / filename, root / filename)
        shutil.copyfile(source / "current.mtx", root / "current.mtx")
        for side in ("baseline", "current"):
            spec["files"]["matrix"] = side + ".mtx"
            path = root / "section.json"
            path.write_text(json.dumps(spec))
            cli("data", "import-spatial", "--release", side, "--input", path,
                "--source-url", "https://example.org/visium")
            receipt = json.loads(cli("freeze", "--project", project, "--store", work / "snapshots",
                                     "--use", "spatial-references=" + side))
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
