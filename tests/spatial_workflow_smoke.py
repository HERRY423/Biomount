"""Run the real engine on a changed mask, a changed frame and a byte-only repackaging."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "spatial-workflow"
EXPECT = {
    "mask": ("rerun", "reuse", "reuse", "review", "rerun"),
    "swap": ("rerun", "reuse", "reuse", "review", "rerun"),
    "frame": ("review", "review", "rerun", "review", "review"),
    "repack": ("reuse", "reuse", "reuse", "review", "reuse"),
}
STEPS = ("mask-qc", "geometry-qc", "frame-check", "region-review", "section-summary")


def smoke(engine, work):
    work.mkdir(mode=0o700, parents=True, exist_ok=True)
    env = {**os.environ, "NXF_OFFLINE": "true", "NXF_ANSI_LOG": "false", "BIOMOUNT_MODE": "offline"}
    version = subprocess.check_output([engine, "-v" if engine == "nextflow" else "--version"], env=env,
                                      text=True).strip().split()[-1]
    program = str(EXAMPLE / ("main.nf" if engine == "nextflow" else "Snakefile"))
    for case, states in EXPECT.items():
        case_dir = work / case
        cfg = json.loads(subprocess.check_output([sys.executable, str(EXAMPLE / "prepare.py"),
                                                  "--case", case, "--work", str(case_dir / "input")], env=env))
        cfg["outdir"] = str(case_dir / "results")
        if engine == "nextflow":
            command = [engine, "run", str(EXAMPLE / "main.nf")]
            command.extend(arg for k, v in cfg.items() for arg in ("--" + k, v))
        else:
            command = [engine, "--cores", "2", "--snakefile", str(EXAMPLE / "Snakefile"),
                       "--config", *(f"{k}={v}" for k, v in cfg.items())]
        log = case_dir / "engine.log"
        with log.open("wb") as stream:
            result = subprocess.run(command, cwd=case_dir, env=env, stdout=stream, stderr=subprocess.STDOUT)
        print(log.read_text(), flush=True)
        result.check_returncode()
        plan_file, = (case_dir / "results").glob("*/plan.json")
        plan = json.loads(plan_file.read_bytes())
        assert plan_file.parent.name == plan["plan_id"]
        assert [plan["steps"][s]["action"] for s in STEPS] == list(states)
        actual = {p.stem: json.loads(p.read_bytes()) for p in (plan_file.parent / "steps").glob("*.json")}
        assert actual.keys() == {s for s, action in zip(STEPS, states) if action == "rerun"}
        run_dir = str(case_dir / "run")
        bound = ["--workspace", cfg["workspace"], "--program", program, "--log", str(log)]
        receipt = json.loads(subprocess.check_output([
            "biomount", "workflow", "capture", *bound, "--dependencies", cfg["dependencies"], "--read-set", cfg["reads"],
            "--plan", str(plan_file), "--engine", engine, "--engine-version", version,
            "--steps-dir", str(plan_file.parent / "steps"), "--out", run_dir], env=env))
        replay = json.loads(subprocess.check_output([
            "biomount", "workflow", "verify-run", *bound, "--run", run_dir, "--expect", receipt["id"]], env=env))
        assert receipt == replay and receipt["summary"].get("evidence_checked", 0) == len(actual)
        assert receipt["summary"]["review"] == states.count("review")
        for step, result in actual.items():
            expected = subprocess.check_output(["biomount", "workflow", "extract", "--workspace", cfg["workspace"],
                                                "--plan", str(plan_file), "--step", step,
                                                "--parents-dir", str(plan_file.parent / "steps")], env=env)
            assert result == json.loads(expected)
        if case in ("mask", "swap"):
            count, mask = actual["mask-qc"]["observations"]
            assert count["value"] == (3 if case == "mask" else 2)
            assert mask["field"] == "spatial.tissue_mask" and mask["status"] == "CHANGED"
            assert actual["section-summary"]["parent_results_sha256"].keys() == {"mask-qc"}
        if case == "mask":
            if engine == "nextflow":
                command.insert(3, "-resume")
            run = subprocess.run(command, check=True, cwd=case_dir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            print(run.stdout.decode(), flush=True)
            expected = "Cached process > EXTRACT" if engine == "nextflow" else "Nothing to be done"
            assert expected in run.stdout.decode()
        print(engine, case, {s: plan["steps"][s]["action"] for s in STEPS}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=["nextflow", "snakemake"], required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    smoke(args.engine, args.work.resolve())
