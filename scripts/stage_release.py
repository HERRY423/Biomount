"""Assemble GitHub release assets from successful main push runs. Never publish."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from io import BytesIO
from pathlib import Path

from . import distribution as dist, stage_replay

WORKFLOWS = ("package", "claim-ci", "fuse-smoke", "egress", "native-parity", "spatial-workflows")


def successful_runs(runs, repo, sha):
    result = {}
    for name in WORKFLOWS:
        run, = [r for r in runs if r["path"] == f".github/workflows/{name}.yml"]
        if (run["head_repository"]["full_name"] != repo or run["head_branch"] != "main"
                or run["head_sha"] != sha or run["event"] != "push" or run["conclusion"] != "success"):
            raise ValueError(f"Missing successful main run for {name}")
        result[name] = run["id"]
    return result


def fetch(repo, run_id, name, folder, files):
    base = f"repos/{repo}/actions"
    items = json.loads(subprocess.check_output(
        ["gh", "api", f"{base}/runs/{run_id}/artifacts?name={name}"]))["artifacts"]
    item, = [a for a in items if a["name"] == name and not a["expired"]]
    data = subprocess.check_output(["gh", "api", f"{base}/artifacts/{item['id']}/zip"])
    if item["digest"] != "sha256:" + dist.sha256(data):
        raise ValueError(f"Wrong archive digest for {name}")
    print(f"Verified {name} from run {run_id}, artifact {item['id']}")
    with zipfile.ZipFile(BytesIO(data)) as archive:
        if sorted(archive.namelist()) != sorted(files):
            raise ValueError(f"Unexpected files in {name}")
        for filename in files:
            target = folder / filename
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(filename) as src, target.open("xb") as dst:
                shutil.copyfileobj(src, dst)


def assemble(version, out, repo, sha):
    source, wheel = dist.paths(version)
    query = f"repos/{repo}/actions/runs?event=push&branch=main&head_sha={sha}"
    runs = successful_runs(json.loads(subprocess.check_output(["gh", "api", query]))["workflow_runs"], repo, sha)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        work = Path(tmp)
        core, assets, action = work / "core", work / "assets", work / "biomount-watch-action"
        fetch(repo, runs["package"], "channel-review", core,
              ["dist/" + wheel, "dist/" + source, dist.RECIPE, "server.json", "SHA256SUMS"])
        result = dist.stage_action(core, action, version)
        if (action / "wheel.sha256").read_bytes() != (dist.ROOT / ".github/actions/biomount-watch/wheel.sha256").read_bytes():
            raise ValueError("The tested wheel differs from the committed watch action pin")
        print("Core manifest", result["manifest_sha256"])
        assets.mkdir()
        for name in ("dist/" + wheel, "dist/" + source, dist.RECIPE, "server.json"):
            shutil.copyfile(core / name, assets / Path(name).name)
        (assets / f"biomount-replay-{version}.pyz").write_bytes(stage_replay.build(assets / wheel))
        with zipfile.ZipFile(assets / f"biomount-watch-action-{version}.zip", "x") as archive:
            for p in sorted(action.iterdir()):
                entry = zipfile.ZipInfo(f"{action.name}/{p.name}")
                entry.external_attr = 0o100644 << 16
                archive.writestr(entry, p.read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
        fetch(repo, runs["claim-ci"], "offline-reviewer", work, ["reviewer.html"])
        (work / "reviewer.html").rename(assets / f"biomount-reviewer-{version}.html")
        prefix = f"biomount_reference_stats-{version}"
        fetch(repo, runs["package"], "reference-stats", assets, [prefix + ext for ext in ("-py3-none-any.whl", ".tar.gz")])
        for arch in ("x86_64", "aarch64"):
            platform = "manylinux_2_28_" + arch
            prefix = f"biomount_mcpfs-{version}"
            names = [f"{prefix}-py3-none-{platform}.whl", f"{prefix}-{platform}.tar.gz"]
            folder = work / arch
            fetch(repo, runs["fuse-smoke"], "mcpfs-" + platform, folder, names + ["SHA256SUMS"])
            if dist.manifest(folder, names) != (folder / "SHA256SUMS").read_bytes():
                raise ValueError(f"Wrong runtime digests for {arch}")
            for name in names:
                (folder / name).rename(assets / name)
        sums = dist.manifest(assets, [p.name for p in assets.iterdir()])
        (assets / "SHA256SUMS").write_bytes(sums)
        print(sums.decode())
        if out.exists():
            raise FileExistsError(out)
        assets.rename(out)


if __name__ == "__main__":
    assemble(sys.argv[1], Path(sys.argv[2]), os.environ["GITHUB_REPOSITORY"], os.environ["GITHUB_SHA"])
