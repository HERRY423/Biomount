"""Self-contained, read-only impact handoff. Verification never opens the registry."""

import tempfile
from pathlib import Path
from urllib.parse import quote

from . import impact, review
from .config import msg, render_language
from .impact_storage import Payloads
from .local import updates
from .projects import json_bytes
from .readset import ReadSet
from .recheck import _safe_output
from .snapshots import Snapshot, digest, safe_path
from .storage import atomic_json, locked

FORMAT = "biomount.impact-bundle.v1"


def _outputs(reg):
    return {path: sha for step in reg["bindings"].values() for path, sha in step["outputs"].items()}


def _index(result, artifacts, runs, files):
    lines = [msg("# Research evidence handoff"), "",
             msg("Review the registered baseline, selected evidence, release events and comparison results locally."), "",
             msg("[Baseline](baseline/evidence.json) · [Release history](journal.json) · [Dependencies](registration.json)"), "",
             msg("Registered external outputs are included.") if artifacts else
             msg("External outputs are absent. The workspace still includes tables and figures."), "",
             msg("Run `biomount impact verify --bundle .` offline to replay comparisons and plans. "
                 "Use `--expect` with an independently saved bundle ID. Replay skips external tools and model fitting."), ""]
    if "claim_rules_sha256" in result:
        lines += [msg("**Contains the original rules, claim IDs and research thresholds. Keep this bundle in restricted storage.**"), ""]
    if result["contains_sample_data"]:
        lines += [msg("**Restrict access to this bundle. It contains sample data.**"), ""]
    elif artifacts:
        lines += [msg("## Registered outputs"), ""]
        for path in sorted(artifacts):
            lines.append(msg("- [View original](artifacts/{}) · {}", quote(path), review._md(path, 240)))
        lines.append("")
    lines += [msg("## Release changes and run receipts"), ""]
    for item in result["events"]:
        path = Path(item["directory"]).name
        scope = msg("Project and workflow · ") if "evaluation" in item else ""
        lines.append(msg("- [Activation {}](events/{}/README.md) · {} · {}Claims to review {} · Outputs to review {}",
                         item["sequence"], path, review._md(item["dataset"]), scope,
                         item["affected_claims"], item["affected_outputs"]))
        if "evaluation" in item:
            counts = item["evaluation"]["summary"]
            pending = sum(v for k, v in counts.items() if k != "still_holds")
            lines.append(msg("  - [Additional rules to review · {}](events/{}/evaluation/claims.json)", pending, path))
        if "tracking" in item:
            lines.append(msg("  - [Claims and outputs](events/{}/review/index.tsv) · "
                             "[Unresolved items](events/{}/review/unresolved.tsv) ({})", path, path, item["unresolved"]))
        for ident in sorted(k for k, v in runs.items() if v == item["impact_id"]):
            lines.append(msg("  - [Steps](runs/{}/steps.tsv) · [Receipt and exit codes](runs/{}/run.json)", ident, ident))
            if not result["contains_sample_data"]:
                prefix = f"runs/{ident}/outputs/"
                for name in sorted(k for k in files if k.startswith(prefix)):
                    step, _, label = name[len(prefix):].partition("/")
                    lines.append(msg("  - [View returned output]({}) · {} · {}", quote(name), review._md(step), review._md(label, 240)))
    return ("\n".join(lines) + "\n").encode()


def _resources(root, reg, result):
    yield "registration.json", safe_path(root, "registration.json").read_bytes()
    snap = Snapshot(safe_path(root, "baseline"), reg["baseline"])
    for item in ("manifest.json", *snap.files):
        yield "baseline/" + item, snap.read(item)[1]
    if reg["readset_sha256"]:
        yield "reads.json", safe_path(root, "reads.json").read_bytes()
    for event in result["events"]:
        dest = Path(event["directory"])
        view = impact.ImpactView(dest)
        for name in view.resources:
            yield f"events/{dest.name}/{name}", view.read(name)[1]


def _run(path, result):
    from . import workflow_runs
    receipt = impact._open(safe_path(path, "run.json"), workflow_runs.FORMAT)
    match = next((item for item in result["events"] if item["impact_id"] == receipt["impact_id"]), None)
    if not match:
        raise ValueError("run does not belong to an exported impact event")
    view = impact.ImpactView(match["directory"])
    return workflow_runs.verify(view.inner, path, expect=receipt["id"])


def export(name, out, include_artifacts=False, run=()):
    root = impact._tracker(name)
    out = Path(out)
    if out.is_symlink() or out.exists():
        raise ValueError("choose a new bundle directory")
    out = out.resolve()
    _safe_output(out)
    if impact._root() in out.parents or any((p / "bundle.json").is_file() for p in out.parents):
        raise ValueError("choose an output outside subscriptions and other bundles")
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with locked(root.parent / ("." + root.name + ".lock")), tempfile.TemporaryDirectory(dir=out.parent) as temp:
        reg = impact._open(root / "registration.json", "biomount.subscription.v1")
        if isinstance(reg["external"], str):
            raise ValueError("legacy subscription contains a local path. Re-register using --snapshot and --since to export")
        history = updates.history()
        result = impact._walk(root, history, replay=True)
        if reg["start"]:
            history = history[-len(result["events"])-1:]
        stage = Path(temp) / "bundle"
        stage.mkdir(mode=0o700)
        (stage / "events").mkdir(mode=0o700)
        payloads, files = Payloads(stage), {}

        def write(path, data):
            dest = safe_path(stage, path)
            dest.parent.mkdir(mode=0o700, exist_ok=True, parents=True)
            payloads.write(dest, data)
            files[path] = digest(data)

        for path, data in _resources(root, reg, result):
            write(path, data)
        outputs = _outputs(reg) if include_artifacts and reg["external"] else {}
        if outputs:
            external = impact._external(root, reg)
            for path, expected in outputs.items():
                if impact._file(external, path) != expected:
                    raise ValueError("external artifact differs from the registered baseline")
                write("artifacts/" + path, safe_path(external, path).read_bytes())
        runs = {}
        for source in run:
            source = Path(source).resolve()
            record = _run(source, result)
            ident = record["id"]
            if ident in runs:
                raise ValueError("duplicate workflow run")
            runs[ident] = record["impact_id"]
            for path in ("run.json", *record["files"]):
                write(f"runs/{ident}/{path}", safe_path(source, path).read_bytes())
        write("journal.json", json_bytes(history))
        write("README.md", _index(result, outputs, runs, files))
        bundle = impact._seal({"format": FORMAT, "files": files, "subscription": reg["id"], "head": result["head"],
                               "contains_sample_data": result["contains_sample_data"], "artifacts": outputs, "runs": runs})
        atomic_json(stage / "bundle.json", bundle)
        verify(stage, expect=bundle["id"])
        if out.exists() or out.is_symlink():
            raise ValueError("bundle destination already exists")
        stage.rename(out)
    return {"directory": str(out), "bundle_id": bundle["id"], "head": result["head"], "events": len(result["events"]),
            "files": len(files), "artifacts": len(outputs), "runs": runs, "contains_sample_data": result["contains_sample_data"]}


def verify(directory, expect=None, *, claim=None, output=None):
    if claim is not None and output is not None:
        raise ValueError("choose one claim or output to trace")
    root = Path(directory).resolve()
    bundle = impact._open(safe_path(root, "bundle.json"), FORMAT)
    if expect is not None and expect != bundle["id"]:
        raise ValueError("unexpected impact bundle digest")
    files = bundle["files"]
    actual = set()
    for path in root.rglob("*"):
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError("bundle contains link or special file")
        if path.is_file():
            actual.add(path.relative_to(root).as_posix())
    if actual != files.keys() | {"bundle.json"}:
        raise ValueError("impact bundle file inventory mismatch")
    for path, expected in files.items():
        if impact._file(root, path) != expected:
            raise ValueError("impact bundle file digest mismatch")
    reg = impact._open(root / "registration.json", "biomount.subscription.v1")
    if reg["id"] != bundle["subscription"] or isinstance(reg["external"], str):
        raise ValueError("bundle registration mismatch or local path")
    if reg["readset_sha256"]:
        ReadSet(Snapshot(root / "baseline", reg["baseline"]), root / "reads.json").verified()
    history = impact._json(root / "journal.json")
    if not isinstance(history, list) or (reg["start"] and (not history or history[0]["event_id"] != reg["start"])):
        raise ValueError("unexpected starting activation in bundle")
    result = impact._walk(root, history, replay=True, expect=bundle["head"], claim=claim, output=output)
    artifacts = bundle["artifacts"]
    if artifacts and (not reg["external"] or artifacts != _outputs(reg)):
        raise ValueError("bundle contains unregistered artifacts")
    for path, sha in artifacts.items():
        if files.get("artifacts/" + path) != sha:
            raise ValueError("bundle artifact differs from the registered baseline")
    runs = bundle.get("runs", {})
    # Bundle indexes and event pages can be written in different languages.
    # Select the original rendering, then verify every byte as before.
    with render_language(impact._page_language(root, b"# Research evidence handoff")):
        if (bundle["contains_sample_data"] != result["contains_sample_data"]
                or files["README.md"] != digest(_index(result, artifacts, runs, files))):
            raise ValueError("bundle index or privacy marker mismatch")
    allowed = {"README.md", "journal.json"} | {"artifacts/" + p for p in artifacts}
    for ident, event_id in runs.items():
        record = _run(safe_path(root, f"runs/{ident}"), result)
        if record["id"] != ident or record["impact_id"] != event_id:
            raise ValueError("run digest or linked event mismatch")
        allowed.update(f"runs/{ident}/{p}" for p in ("run.json", *record["files"]))
    allowed.update(path for path, _ in _resources(root, reg, result))
    if files.keys() != allowed:
        raise ValueError("unexpected files in impact bundle")
    return {**result, "bundle_id": bundle["id"], "artifacts": len(artifacts), "files": len(files), "runs": runs}
