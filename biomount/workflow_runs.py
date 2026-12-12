"""Verify evidence returned by a local workflow engine without running its programs."""

from collections import Counter, defaultdict
import csv
import io
import json
from pathlib import Path
import re
import tempfile

from . import execution, impact, impact_report, review, workflow
from .local import _hash, _stamp
from .projects import json_bytes
from .recheck import _safe_output
from .snapshots import digest, safe_path
from .storage import atomic_json
from .workspace import Workspace

FORMAT = "biomount.workflow-run.v1"
ENGINE = {"engine", "engine_version", "exit_code", "program_sha256", "container_sha256", "log_sha256"}


def _fingerprint(path):
    path = Path(path)
    if not path.is_file() or path.is_symlink():
        raise ValueError("a run requires regular program and log files")
    before = _stamp(path)
    value = _hash(path).removeprefix("sha256:")
    if before != _stamp(path):
        raise ValueError("program or log changed while hashing")
    return value


def _runtime(runtime):
    if (set(runtime) != ENGINE or type(runtime["exit_code"]) is not int or not 0 <= runtime["exit_code"] <= 255
            or any(not isinstance(runtime[k], str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+-]{0,95}", runtime[k])
                   for k in ("engine", "engine_version"))
            or not runtime["program_sha256"] or runtime["exit_code"] and not runtime["log_sha256"]):
        raise ValueError("invalid engine metadata. Failed runs must include a log digest")
    for k in ("program_sha256", "container_sha256", "log_sha256"):
        if runtime[k] is not None and not re.fullmatch(r"[0-9a-f]{64}", runtime[k]):
            raise ValueError(f"invalid {k}, expected lowercase SHA-256 hex")
    return runtime


def _bound(view, root):
    """Reproduce a standalone plan or bind to the exact plan inside a sealed impact report."""
    view.verify(replay=True)
    declared = defaultdict(set)
    reads = root / "reads.json"
    if (root / "dependencies.json").is_file():
        spec = impact._json(root / "dependencies.json")
        plan = workflow.plan(view, spec, reads if reads.is_file() else None)
        for step in spec["steps"]:
            for path in step.get("outputs", ()):
                safe_path(root / "outputs", path)
                declared[step["id"]].add(impact_report._label(path, plan["contains_sample_data"]))
        ident = None
    else:
        if not (view.root.parent / "impact.json").is_file() or reads.exists():
            raise ValueError("provide --dependencies and any --read-set for a standalone workspace")
        report = impact.ImpactView(view.root.parent)
        if report.inner.id != view.id:
            raise ValueError("workspace differs from the impact report")
        plan = json.loads(report.read("plan.json")[1])
        for row in csv.DictReader(io.StringIO(report.read("artifacts.tsv")[1].decode()), delimiter="\t"):
            declared[row["step"]].add(row["output"])
        ident = report.id
    if json_bytes(impact._json(root / "plan.json")) != json_bytes(plan):
        raise ValueError("submitted plan differs from sealed or replayed plan")
    return plan, declared, ident


def _name(label, private):
    return label.removeprefix("sha256:") if private else label


def _inventory(root):
    files = set()
    for path in root.rglob("*"):
        if path.is_symlink() or not (path.is_file() or path.is_dir()):
            raise ValueError("workflow run must not contain links or special files")
        if path.is_file():
            files.add(path.relative_to(root).as_posix())
    return files


def _derive(view, root, runtime):
    """Return a deterministic receipt based on the actual output bytes and trusted evidence."""
    _runtime(runtime)
    files = _inventory(root) - {"run.json", "steps.tsv"}
    plan, declared, event_id = _bound(view, root)
    private = plan["contains_sample_data"]
    steps = plan["steps"]
    rerun = {k for k, v in steps.items() if v["action"] == "rerun"}
    failed = runtime["exit_code"] != 0
    completed = {k for k in rerun if f"steps/{k}.json" in files}
    if not failed and completed != rerun:
        raise ValueError("missing expected rerun result")
    expected = workflow.expected_results(view, plan, completed)
    if expected.keys() != completed:
        raise ValueError("missing parent results from this run")
    allowed = {"plan.json"} | ({"dependencies.json", "reads.json"} & files)
    rows = {}
    for key, step in sorted(steps.items()):
        path = f"steps/{key}.json"
        output = {}
        status = step["action"]
        if key in completed:
            if json_bytes(impact._json(root / path)) != json_bytes(expected[key]):
                raise ValueError(f"returned evidence or parent digest differs for {key}")
            allowed.add(path)
            for label in sorted(declared[key]):
                filename = f"outputs/{key}/" + _name(label, private)
                if filename in files:
                    allowed.add(filename)
                    output[label] = impact._file(root, filename)
            if output and (output.keys() != declared[key] or failed):
                raise ValueError("incomplete or failed step may not attest outputs")
            status = "outputs_checked" if output else "evidence_checked"
        elif key in rerun:
            status = "not_returned"
        rows[key] = {"step": key, "action": step["action"], "status": status, "parents": step["after"],
                     "input_sha256": execution.digest([plan["plan_id"], key, step["evidence"], step["after"]]),
                     "result_sha256": digest(json_bytes(expected[key])) if key in completed else None,
                     "parent_results_sha256": expected[key]["parent_results_sha256"] if key in completed else {},
                     "declared_outputs": sorted(declared[key]), "outputs": output}
    if allowed != files:
        raise ValueError("run contains an unexpected file, unbound artifact or unsolicited step")
    fields = ["step", "action", "status", "parents", "input_sha256", "result_sha256", "declared_outputs", "outputs"]
    table = review._tsv(fields, rows.values())
    hashes = {k: impact._file(root, k) for k in sorted(allowed)}
    hashes["steps.tsv"] = digest(table)
    result = {"format": FORMAT, "workspace_id": view.id, "plan_id": plan["plan_id"], "impact_id": event_id,
              "contains_sample_data": private, "runtime": runtime, "steps": rows,
              "summary": dict(Counter(row["status"] for row in rows.values())), "files": hashes}
    return impact._seal(result), table


def verify(view, run, expect=None, program=None, log=None):
    root = Path(run).resolve()
    receipt = impact._open(safe_path(root, "run.json"), FORMAT)
    if expect is not None and receipt["id"] != expect:
        raise ValueError("unexpected workflow run digest")
    for supplied, key in ((program, "program_sha256"), (log, "log_sha256")):
        if supplied is not None and _fingerprint(supplied) != receipt["runtime"][key]:
            raise ValueError(f"run differs from supplied {key}")
    new, table = _derive(view, root, receipt["runtime"])
    if new["id"] != receipt["id"] or (root / "steps.tsv").read_bytes() != table:
        raise ValueError("run differs from evidence replay or returned output digests")
    return receipt


def capture(view, *, plan, steps_dir, engine, engine_version, program, out, dependencies=None, read_set=None,
            log=None, exit_code=0, container_sha256=None, artifact=(), artifacts_root=None):
    """A local engine adapter reports status. Matching observations alone do not prove a figure was regenerated."""
    runtime = _runtime({"engine": engine, "engine_version": engine_version, "exit_code": exit_code,
                        "program_sha256": _fingerprint(program), "log_sha256": _fingerprint(log) if log else None,
                        "container_sha256": container_sha256})
    if bool(artifact) != bool(artifacts_root):
        raise ValueError("provide both --artifacts-root and --artifact STEP=RELATIVE_PATH")
    out = Path(out)
    if out.exists() or out.is_symlink():
        raise ValueError("choose a new workflow run directory")
    out = out.resolve()
    _safe_output(out)
    if any((p / name).is_file() for p in out.parents for name in ("bundle.json", "run.json", "impact.json")):
        raise ValueError("choose a destination outside immutable evidence")
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp) / "run"
        root.mkdir(mode=0o700)
        for path, name in ((plan, "plan.json"), (dependencies, "dependencies.json"), (read_set, "reads.json")):
            if path:
                (root / name).write_bytes(Path(path).read_bytes())
        if steps_dir and Path(steps_dir).exists():
            (root / "steps").mkdir(mode=0o700)
            for path in Path(steps_dir).iterdir():
                if path.is_symlink() or not path.is_file() or not path.name.endswith(".json"):
                    raise ValueError("expected only regular JSON result files in --steps-dir")
                safe_path(root, "steps/" + path.name).write_bytes(path.read_bytes())
        for entry in artifact:
            step, _, name = entry.partition("=")
            step = workflow._step_id(step)
            source = Path(artifacts_root).resolve()
            sha = impact._file(source, name)
            private = view.manifest["contains_sample_data"]
            dest = f"outputs/{step}/" + _name(impact_report._label(name, private), private)
            path = safe_path(root, dest)
            path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            with path.open("xb") as stream:
                stream.write(safe_path(source, name).read_bytes())
            if impact._file(root, dest) != sha:
                raise ValueError("artifact changed during capture")
        receipt, table = _derive(view, root, runtime)
        (root / "steps.tsv").write_bytes(table)
        atomic_json(root / "run.json", receipt)
        if out.exists() or out.is_symlink():
            raise ValueError("run destination already exists")
        root.rename(out)
    return receipt


def options(sub):
    make = sub.add_parser("capture", help="capture and check actual engine results against a verified plan")
    make.add_argument("--engine", required=True)
    make.add_argument("--engine-version", required=True)
    make.add_argument("--program", type=Path, required=True)
    make.add_argument("--container-sha256")
    make.add_argument("--exit-code", type=int, default=0)
    make.add_argument("--plan", type=Path, required=True)
    make.add_argument("--out", type=Path, required=True)
    make.add_argument("--artifact", action="append", default=[], metavar="STEP=RELATIVE_PATH")
    for name in ("dependencies", "read-set", "steps-dir", "artifacts-root"):
        make.add_argument("--" + name, type=Path)
    check = sub.add_parser("verify-run", help="verify a captured run against its original workspace")
    check.add_argument("--run", type=Path, required=True)
    check.add_argument("--expect")
    check.add_argument("--program", type=Path)
    for arg in (make, check):
        arg.add_argument("--workspace", type=Path, required=True)
        arg.add_argument("--log", type=Path)


def command(args):
    options = vars(args).copy()
    view = Workspace(options.pop("workspace"))
    operation = capture if options.pop("verb") == "capture" else verify
    result = operation(view, **options)
    print(json.dumps({k: result[k] for k in ("id", "plan_id", "impact_id", "summary", "runtime", "contains_sample_data")},
                     indent=2, ensure_ascii=False))
    return 0
