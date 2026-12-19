"""Run the DSL2 module inside a prebuilt offline Docker or Apptainer image, including a changed-input control."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

FLOW = Path(__file__).resolve().parent
FILES = ("main.nf", "modules/biomount/verify/main.nf", "subworkflows/utils_biomount/main.nf")
SUMMARY = "1fa31cd390e7cd0ea21e0bb3650c573b76ecf7f99fa9638f7682dca20a4f7fa4"
ARCHIVE = "3a4352ca096d13775850cce0db5cbb0ca6667826a933d18bd5805bf9fc8676b9"
BEFORE = "79247be9625c38f10121c17c048e9b4566102f772994b3e995726e6f8bcc9e7d"
AFTER = "538ed2fd2eeeedefee426201fb272d5fffa618e1e20a8ecb6daf4e13030e31a7"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs(root, fixture):
    before, after = root / BEFORE, root / AFTER
    expected = SUMMARY
    if fixture:
        check(digest(fixture) == ARCHIVE, "expected the reviewed public inputs.zip")
        with zipfile.ZipFile(fixture) as z:
            check(len(z.namelist()) == len(set(z.namelist())) == 425, "unexpected input count")
            z.extractall(root)
    else:
        repo = FLOW.parents[1]
        source = root / "case"
        local = dict(os.environ, PYTHONPATH=str(repo), BIOMOUNT_MODE="offline")
        subprocess.run([sys.executable, "-B", str(repo / "examples/public-drift/claims.py"), "--work", str(source)],
                       cwd=root, check=True, stdout=subprocess.PIPE, timeout=180, env=local)
        # Rebuilding snapshots at a different source revision changes their producer hashes.
        before, = (source / "frozen").glob("[0-9a-f]" + "?" * 63)
        after, = (source / "drift/snapshots").glob("[0-9a-f]" + "?" * 63)
        shutil.copyfile(repo / "examples/pillars/rules.json", root / "rules.json")
        cmd = [sys.executable, "-B", "-m", "biomount", "--mode", "offline", "claim", "--baseline", before,
               "--current", after, "--rules", "rules.json"]
        subprocess.check_output([*cmd, "--out", "host-proof"], cwd=root, env=local, timeout=120)
        summary = subprocess.check_output([*cmd, "--verify", "host-proof"], cwd=root, env=local, timeout=120)
        check(json.loads(summary)["summary"] == dict(still_holds=1, now_false=1, undetermined=1, baseline_false=1),
              "unexpected reference verdicts")
        expected = sha256(summary).hexdigest()
    for name in FILES:
        dest = root / "flow" / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(FLOW / name, dest)
    return before, after, expected, {name: digest(root / "flow" / name) for name in FILES}


def run(root, nextflow, image, fixture, sif=None):
    check(re.fullmatch(r"sha256:[a-f0-9]{64}", image), "require sha256:<64 lowercase hex digits>")
    check(os.getuid() != 0 and os.getgid() != 0, "use an unprivileged local account")
    docker = os.getenv("DOCKER_HOST", "unix:///var/run/docker.sock")
    check(sif is not None or docker.startswith("unix:///"), "use a local socket")
    env = dict(PATH=os.environ["PATH"], HOME=str(root), TMPDIR=str(root), DOCKER_HOST=docker,
               NXF_HOME=str(root / "nxf-home"), NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true",
               NXF_ANSI_LOG="false", BIOMOUNT_MODE="offline",
               NXF_OPTS=f"-Xmx700m -XX:ActiveProcessorCount=2 -Djava.io.tmpdir={root} -Duser.home={root}")
    for key in ("JAVA_HOME", "NXF_SYNTAX_PARSER"):
        if key in os.environ:
            env[key] = os.environ[key]
    if sif is not None:
        check(not any(c.isspace() or c in ",:" for c in str(root)), "choose a simple TMPDIR")
        sif = sif.resolve(strict=True)
        check(sif.is_file() and re.fullmatch(r"/[a-zA-Z0-9_./+-]+\.sif", str(sif)), "require a simple SIF path")
        h = sha256()
        with sif.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                h.update(chunk)
        check("sha256:" + h.hexdigest() == image, "unexpected SIF digest")
        flags = ("--containall --cleanenv --no-home --no-mount cwd,hostfs,bind-paths --net --network none "
                 "--env BIOMOUNT_MODE=offline -B $NXF_TASK_WORKDIR:$NXF_TASK_WORKDIR --pwd $NXF_TASK_WORKDIR")
        config = (f"process.container = '{sif}'\napptainer.enabled = true\napptainer.autoMounts = false\n"
                  f"apptainer.runOptions = '{flags}'\n")
    else:
        actual = subprocess.check_output(["docker", "image", "inspect", image, "--format", "{{.Id}}"], env=env,
                                         text=True, cwd=root, timeout=20).strip()
        check(actual == image, "unexpected local image")
        flags = ("--pull=never --network=none --read-only --cap-drop=ALL --security-opt=no-new-privileges "
                 "--tmpfs=/tmp:rw,nosuid,nodev,noexec,size=128m "
                 f"--user={os.getuid()}:{os.getgid()} -e HOME=/tmp -e BIOMOUNT_MODE=offline")
        config = f"process.container = '{image}'\ndocker.enabled = true\ndocker.runOptions = '{flags}'\n"
    before, after, expected, configs = inputs(root, fixture)
    (root / "test.config").write_text(config)
    report = dict(image=image, engine_sha256=digest(nextflow), flow=configs, options=flags,
                  baseline=before.name, current=after.name, tests={})
    for name in ("local", "export", "changed"):
        if name == "changed":
            with (after / "evidence.json").open("ab") as f:
                f.write(b"\n")
        work = root / name
        command = [str(nextflow), "-C", "test.config", "run", "flow/main.nf", "-work-dir", str(work),
                   "--baseline", str(before), "--current", str(after),
                   "--rules", str(root / "rules.json"), "--export_crate", str(name != "local").lower()]
        task = subprocess.run(command, cwd=root, env=env, capture_output=True, text=True, timeout=300)
        output = task.stdout + task.stderr
        files = list(work.glob("*/*/.command.run"))
        check(len(files) == 1, output[-1800:])
        launcher, = files
        folder = launcher.parent
        if sif is not None:
            line, = [s for s in launcher.read_text().splitlines() if "apptainer exec " in s]
            expected_exec = f"apptainer exec --no-home --pid {flags} {sif} /bin/bash "
            check(expected_exec in line and line.count(" -B ") == 1, "unexpected Apptainer invocation")
        else:
            line, = [s for s in launcher.read_text().splitlines() if "docker run " in s]
            check(flags in line and image in line and line.count(" -v ") == 1
                  and f" -v {folder}:{folder} " in line, "unexpected Docker invocation")
        proof, receipt, summary = (folder / n for n in ("proof", "receipt", "summary.json"))
        if name == "changed":
            check(task.returncode and "snapshot file digest mismatch: evidence.json" in output, output[-1800:])
            check(not any(x.exists() for x in (proof, receipt, summary)), "left a result on failure")
            report["tests"][name] = dict(rejected=True, no_results=True)
            continue
        check(task.returncode == 0 and proof.is_dir() and digest(summary) == expected, output[-1800:])
        check(receipt.exists() == (name == "export"), "unexpected crate status")
        report["tests"][name] = dict(summary_sha256=expected, versions=(folder / "versions.yml").read_text().strip(),
                                     statement_sha256=digest(receipt / "statement.json") if receipt.exists() else None)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("image", help="local Docker image ID or sha256:... of a local SIF")
    p.add_argument("--sif", type=Path, help="use Apptainer with the reviewed local SIF instead of Docker")
    p.add_argument("--nextflow", type=Path, required=True, help="full Nextflow executable")
    p.add_argument("--fixture", type=Path, help="reviewed inputs.zip instead of regenerating the public case")
    options = p.parse_args()
    with tempfile.TemporaryDirectory(prefix="bm-image-") as tmp:
        print(json.dumps(run(Path(tmp).resolve(), options.nextflow.resolve(), options.image, options.fixture, options.sif),
                         indent=2, sort_keys=True))
