"""Offline project subscriptions to the immutable local release activation journal."""

import argparse
import csv
import io
import json
from pathlib import Path
import tempfile

from . import claims, drift, execution, impact_report, impact_views, policy, snapshots, workflow, workspace
from .config import CONFIG, msg, render_language
from .impact_storage import Payloads
from .local import _hash, _stamp, updates
from .projects import Project, json_bytes
from .resources import ResourceNotFound
from .readset import ReadSet
from .snapshots import Snapshot, digest, safe_path
from .storage import atomic_json, locked


def _root():
    return CONFIG.data_dir.resolve() / "impact"


def _tracker(name):
    return safe_path(_root(), workflow._step_id(name))


def _json(path):
    return json.loads(path.read_bytes())


def _seal(value):
    return {**value, "id": execution.digest(value)}


def _open(path, kind):
    record = _json(path)
    if record.get("format") != kind or record != _seal({k: v for k, v in record.items() if k != "id"}):
        raise ValueError("impact record format or digest mismatch")
    return record


class ImpactView(workspace.Workspace):
    """Serve only the sealed report and its two-snapshot workspace, never the registry."""

    def __init__(self, directory):
        self.root = Path(directory).resolve()
        path = safe_path(self.root, "impact.json")
        report = _open(path, "biomount.impact.v1")
        self.raw_manifest = path.read_bytes()
        if json.loads(self.raw_manifest) != report:
            raise ValueError("impact manifest changed while reading")
        self.id = report["id"]
        self.prefix = f"bio://impact/{self.id}/"
        self.entrypoint = "README.md"
        self.manifest = {"skills": [], **report["summary"]}
        self.inner = workspace.Workspace(safe_path(self.root, "workspace"), self.manifest["workspace_id"])
        self.inner.verify()
        if self.inner.manifest["contains_sample_data"] != self.manifest["contains_sample_data"]:
            raise ValueError("impact and workspace privacy markers differ")
        self.resources = {"workspace/" + name: meta for name, meta in self.inner.resources.items()}
        self.resources["impact.json"] = workspace.JSON, len(self.raw_manifest)
        self.views = report["files"]
        required = {"README.md", "steps.tsv", "claims.tsv", "artifacts.tsv", "tables.tsv", "event-drift.json"}
        if "tracking" in report["summary"]:
            required.update(impact_views.FIXED)
        if "evaluation" in report["summary"]:
            names = claims.GRAPH_FILES if "evaluation/dependencies.json" in self.views else claims.FILES
            required.update("evaluation/" + name for name in names)
        if not required <= self.views.keys() or any(not impact_views.PAGES.fullmatch(p)
                                                    for p in self.views.keys() - required - {"plan.json"}):
            raise ValueError("unexpected impact files")
        for name in self.views:
            mime, data = self.read(name)
            self.resources[name] = mime, len(data)
        self._names = sorted(self.resources, key=lambda p: (p != self.entrypoint, p))

    def read(self, path):
        if path.startswith("workspace/"):
            return self.inner.read(path[len("workspace/"):])
        if path == "impact.json":
            return workspace.JSON, self.raw_manifest
        if path not in self.views:
            raise ResourceNotFound(path)
        data = safe_path(self.root, path).read_bytes()
        if digest(data) != self.views[path]:
            raise ValueError("impact file digest mismatch")
        return {".md": "text/markdown", ".tsv": "text/tab-separated-values", ".json": workspace.JSON}[Path(path).suffix], data

    def verify(self, *, replay=False):
        for name in self.views:
            self.read(name)
        return self.inner.verify(replay=replay)


def _retained(project, previous, state):
    """Only carry closed local projections across events with identical direct and derived inputs."""
    if previous is None or previous.read("project.json")[1] != json_bytes(project.spec()):
        return {}
    old = previous.manifest.get("execution", {})
    if old != execution.capture(previous.manifest["release_lock_sha256"], "local-knowledge", True):
        return {}
    before = previous.manifest["release_lock"]["datasets"]
    selected = {}
    for kind, key, _ in project.groups():
        dataset = {"transcriptome": "rna-studies", "spatial": "spatial-references"}.get(kind)
        if not dataset or dataset not in state or state[dataset] != before.get(dataset):
            continue
        path = f"{kind}/{key}/record.json"
        if path not in previous.files:
            continue
        record = json.loads(previous.read(path)[1])
        if record.get("status") == "local_miss":
            continue
        if "derivation" in record:
            d = record["derivation"]
            params = d["recipe"]["parameters"]
            if params["mode"] == "track":
                sources = params["releases"]
                if any(before.get(k) != state.get(k) for k in sources):
                    continue
                # A registration baseline may predate the first candidate comparison.
                if d["status"] == "accepted" and any(state.get(k, {}).get("release") != v for k, v in sources.items()):
                    continue
        selected[path] = previous, []
    return selected


def _freeze(tmp, project, state, *, candidate=False, previous=None):
    from contextlib import nullcontext
    from .local.pathways import candidates
    with policy.mount("offline", project), updates.exact(state), (candidates() if candidate else nullcontext()):
        retained = _retained(project, previous, state) if candidate else {}
        result = snapshots.freeze(tmp, project=project, allow_local_miss=True, data_origin="local-knowledge", _retained=retained)
    snap = Snapshot(result["directory"])
    snap.verify()
    if snap.manifest["release_lock"]["datasets"] != state:
        raise ValueError("snapshot differs from activation lock")
    return snap


def _file(root, relative):
    if not isinstance(relative, str):
        raise ValueError("expected relative output path")
    path = safe_path(root, relative)
    if not path.is_file():
        raise ValueError("missing registered file")
    before = _stamp(path)
    sha = _hash(path).removeprefix("sha256:")
    if before != _stamp(path):
        raise ValueError("output changed while hashing")
    return sha


def _bind(spec, baseline, external):
    if spec is None:
        return None, {}
    table = workflow._table(spec)
    aliases = {name: f"step-{i}" if baseline.contains_sample_data else name for i, name in enumerate(table, 1)}
    graph, bindings, seen = [], {}, set()
    for step in spec["steps"]:
        name = aliases[step["id"]]
        deps, parents = table[step["id"]]
        graph.append({"id": name, "depends": deps, "after": [aliases[p] for p in parents]})
        claims = list(step.get("claims", []))
        claims.extend(d["claim"] for d in deps if isinstance(d, dict) and "claim" in d)
        outputs = {}
        for path in step.get("outputs", []):
            if path in seen:
                raise ValueError("workflow output has multiple producers")
            seen.add(path)
            if external:
                outputs[path] = _file(external, path)
            elif path in baseline.files:
                outputs[path] = baseline.files[path]["sha256"]
            else:
                raise ValueError("output absent from the snapshot. Use --artifacts-root for local files")
        bindings[name] = {"claims": sorted(set(claims)), "outputs": outputs}
        if step.get("claim_text"):
            bindings[name]["claim_text"] = step["claim_text"]
        if step.get("illustrates"):
            bindings[name]["illustrates"] = sorted(step["illustrates"])
    return {"format": workflow.DEPENDENCIES, "steps": graph}, bindings


def _external(root, reg):
    ref = reg["external"]
    if isinstance(ref, str):  # subscriptions registered before portable handoffs
        return Path(ref)
    if ref:
        local = _json(safe_path(root, "artifacts.local.json"))["root"]
        if digest(local.encode()) != ref["path_sha256"] or Path(local).resolve() != Path(local):
            raise ValueError("registered local artifacts root mismatch")
        return Path(local)


def _observed(root, reg, current):
    external = _external(root, reg)
    for binding in reg["bindings"].values():
        for path in binding["outputs"]:
            if not reg["external"]:
                yield path, current.files.get(path, {}).get("sha256")
            else:
                try:
                    sha = _file(external, path)
                except (OSError, ValueError):
                    sha = None
                yield path, sha


def _plan(view, root, reg):
    if reg["graph"] is None:
        return None
    reads = root / "reads.json" if reg["readset_sha256"] else None
    return workflow.plan(view, reg["graph"], reads)


def _copy(source, target):
    source.verify()
    payloads = Payloads(target)
    for path in ("manifest.json", *source.files):
        dest = safe_path(target, path)
        dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        payloads.write(dest, source.read(path)[1])
    return Snapshot(target, source.id)


def register(name, *, project=None, snapshot=None, dependencies=None, read_set=None, artifacts_root=None, since=None,
             rules=None):
    if (project is None) == (snapshot is None):
        raise ValueError("choose one project or existing snapshot")
    root = _tracker(name)
    external = Path(artifacts_root).resolve() if artifacts_root else None
    spec = _json(Path(dependencies)) if dependencies else None
    with locked(root.parent / ("." + root.name + ".lock")), tempfile.TemporaryDirectory(dir=root.parent) as directory:
        if root.exists():
            raise ValueError("impact name already registered. Use a new name for a new baseline")
        tmp = Path(directory)
        stage = tmp / "tracker"
        stage.mkdir(mode=0o700)
        head, state = updates.current()
        if since:
            head = next((r for r in updates.history() if r["event_id"] == since), None)
            if not head:
                raise ValueError("unknown starting activation")
            state = head["state"]
        if snapshot:
            source = Snapshot(snapshot)
            if source.manifest.get("release_lock", {}).get("datasets") != state:
                raise ValueError("baseline releases differ. Use --since with the matching activation ID from impact history")
        else:
            source = _freeze(tmp / "store", Project.load(project), state)
        baseline = _copy(source, stage / "baseline")
        baseline.verify()
        Project.parse(_json(baseline.root / "project.json"), source_root=baseline.root)
        graph, bindings = _bind(spec, baseline, external)
        reads = None
        if read_set:
            data = ReadSet(baseline, read_set).verified()
            reads = digest(json_bytes(data))
            (stage / "reads.json").write_bytes(json_bytes(data))
        if external:
            atomic_json(stage / "artifacts.local.json", {"root": str(external)})
        registration = {"format": "biomount.subscription.v1", "baseline": baseline.id, "graph": graph,
                        "bindings": bindings, "external": {"path_sha256": digest(str(external).encode())} if external else None,
                        "readset_sha256": reads,
                        "start": head["event_id"] if head else None, "contains_sample_data": baseline.contains_sample_data}
        if rules:
            registration["claim_rules"] = claims.read_rules(Path(rules).read_bytes())
        if graph:
            view = workspace.Workspace(tmp / "check", workspace.build(baseline.root, baseline.root, tmp / "check"))
            plan = _plan(view, stage, registration)
            report = view.verify()
            observed = dict(_observed(stage, registration, baseline))
            initial, _, _ = impact_report.lineage(plan, report, bindings, observed, {})
        else:
            initial = {}
        reg = _seal({**registration, "initial": initial})
        atomic_json(stage / "registration.json", reg)
        (stage / "events").mkdir(mode=0o700)
        stage.rename(root)
    return process(name, sync=True)


def _files(root, reg, view, previous, steps, event, observed):
    plan = _plan(view, root, reg)
    current = view.snapshots["current"]
    delta = drift.compare_verified(previous, current)
    summary, rows, files = impact_report.derive(view, previous, steps, plan, reg["bindings"], observed, event, delta,
                                               has_rules="claim_rules" in reg)
    if "claim_rules" in reg:
        spec = claims.read_rules(json_bytes(reg["claim_rules"]))
        report = json.loads(view.read("diff/drift.json")[1])
        evaluation, proofs = claims.evaluate(view.snapshots, report, spec)
        summary["evaluation"] = evaluation
        files.update({"evaluation/" + name: data for name, data in proofs.items()})
        counts = evaluation["summary"]
        detail = "dependencies.json" if "dependencies.json" in proofs else "review.tsv"
        files["README.md"] += (
            "\n" + msg("## Registered research rules") + "\n\n"
            + msg("Still holds {} · Now false {} · Undetermined {} · False at baseline {}. ",
                  counts["still_holds"], counts["now_false"], counts["undetermined"], counts["baseline_false"])
            + msg("Use these results for research review. Clinical interpretation and rerun decisions require separate checks.")
            + "\n\n" + msg("[Review each rule](evaluation/{}) · [Rules and read receipts](evaluation/claims.json)", detail)
            + "\n"
        ).encode()
    files["event-drift.json"] = json_bytes(delta)
    if plan:
        # A stale or deleted external result must block extraction for its descendants.
        for key, row in rows.items():
            if row["action"] != plan["steps"][key]["action"]:
                plan["steps"][key].update(action=row["action"], artifact_review=True)
        plan["execution_groups"] = workflow.execution_groups(plan["steps"])
        plan.pop("plan_id")
        plan["plan_id"] = digest(json_bytes(plan))
        files["plan.json"] = json_bytes(plan)
    return summary, rows, files


def _build(root, reg, baseline, previous, steps, event, parent, dest, payloads):
    project = Project.parse(_json(baseline.root / "project.json"), source_root=baseline.root)
    with tempfile.TemporaryDirectory(dir=root) as directory:
        tmp = Path(directory)
        stage = tmp / "report"
        stage.mkdir(mode=0o700)
        current = _freeze(tmp / "store", project, event["state"], candidate=True, previous=previous)
        for key in ("vep", "clinvar_counts_source_sha256", "fallback_gene_table_sha256"):
            if (key == "vep" and not project.variants) or (key != "vep" and not project.genes):
                continue
            if current.manifest["release_lock"].get(key) != baseline.manifest["release_lock"].get(key):
                raise ValueError(f"unregistered {key} changed. Restore baseline inputs before replay")
        ident = workspace.build(baseline.root, current.root, stage / "workspace", _payloads=payloads)
        view = workspace.Workspace(stage / "workspace", ident)
        (stage / ".biomount-workspace.lock").unlink(missing_ok=True)
        # Compare external files to their registered bytes. A regenerated snapshot
        # table is already a new computation and its hash belongs in tables.tsv.
        observed = dict(_observed(root, reg, baseline))
        summary, rows, files = _files(root, reg, view, previous, steps, event, observed)
        for path, data in files.items():
            target = safe_path(stage, path)
            target.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
            target.write_bytes(data)
        receipt = _seal({"format": "biomount.impact.v1", "parent": parent, "subscription": reg["id"],
                         "summary": summary, "steps": rows, "observed": {
                             impact_report._label(k, reg["contains_sample_data"]): v for k, v in observed.items()},
                         "files": {k: digest(v) for k, v in files.items()}})
        atomic_json(stage / "impact.json", receipt)
        stage.rename(dest)
        return receipt


def _page_language(directory, english_header):
    # Older impact pages have Chinese headings and no locale field.
    with safe_path(directory, "README.md").open("rb") as stream:
        return "en" if stream.read(len(english_header)) == english_header else "zh"


def _check(root, reg, baseline, previous, steps, event, parent, dest, replay):
    receipt = _open(dest / "impact.json", "biomount.impact.v1")
    summary = receipt["summary"]
    if (receipt["parent"] != parent or receipt["subscription"] != reg["id"]
            or summary["event_id"] != event["event_id"] or summary["previous_snapshot"] != previous.id
            or summary["baseline_snapshot"] != baseline.id):
        raise ValueError("impact chain or activation mismatch")
    for path, expected in receipt["files"].items():
        if _file(dest, path) != expected:
            raise ValueError("impact view digest mismatch")
    view = workspace.Workspace(dest / "workspace", summary["workspace_id"])
    now = view.snapshots["current"]
    if (now.id != summary["current_snapshot"] or view.snapshots["baseline"].id != baseline.id
            or now.manifest["release_lock"]["datasets"] != event["state"]):
        raise ValueError("impact workspace lock mismatch")
    if replay:
        view.verify(replay=True)
        observed = {k: receipt["observed"][impact_report._label(k, reg["contains_sample_data"])]
                    for b in reg["bindings"].values() for k in b["outputs"]}
        with render_language(_page_language(dest, b"# Release activation ")):
            fresh, rows, files = _files(root, reg, view, previous, steps, event, observed)
        if (fresh != summary or rows != receipt["steps"] or {k: digest(v) for k, v in files.items()} != receipt["files"]):
            raise ValueError("impact differs from replayed evidence")
    return receipt


def _trace(dest, baseline, claim, output, *, indexed):
    field, key, file = ("claim", claim, "claims.tsv") if claim else ("output", output, "artifacts.tsv")
    private = baseline.contains_sample_data
    labels = {impact_report._label(key, private)}
    if claim and private:
        for i, c in enumerate(_json(baseline.root / "project.json").get("claims", []), 1):
            if c["id"] == claim:
                labels.add(f"claim-{i}")

    def rows(path):
        return csv.DictReader(io.StringIO(safe_path(dest, path).read_text(encoding="utf-8")), delimiter="\t")

    matches = [r for r in rows(file) if r[field] in labels]
    if indexed and matches:
        pages = {(r["label"], r["step"]): r["detail"] for r in rows("review/index.tsv") if r["kind"] == field}
        for row in matches:
            row["detail"] = pages[row[field], row["step"]]
    return matches


def process(name, *, sync=False, replay=False, expect=None, claim=None, output=None):
    root = _tracker(name)
    with locked(root.parent / ("." + root.name + ".lock")):
        return _walk(root, updates.history(), sync=sync, replay=replay, expect=expect, claim=claim, output=output)


def registered_baseline(root):
    """Verify the immutable subscription inputs without advancing any local activation."""
    reg = _open(root / "registration.json", "biomount.subscription.v1")
    baseline = Snapshot(safe_path(root, "baseline"), reg["baseline"])
    baseline.verify()
    if reg["contains_sample_data"] != baseline.contains_sample_data:
        raise ValueError("subscription privacy marker mismatch")
    if reg["readset_sha256"] and _file(root, "reads.json") != reg["readset_sha256"]:
        raise ValueError("baseline citation digest mismatch")
    return reg, baseline


def _walk(root, events, *, sync=False, replay=False, expect=None, claim=None, output=None):
    reg, baseline = registered_baseline(root)
    if reg["start"]:
        index = next((i for i, e in enumerate(events) if e["event_id"] == reg["start"]), None)
        if index is None:
            raise ValueError("registration activation missing from history")
        anchor = updates.checked(events[index])
        if anchor["state"] != baseline.manifest["release_lock"]["datasets"]:
            raise ValueError("registration differs from starting activation")
        sequence = anchor["sequence"]
        events = events[index+1:]
    else:
        sequence = 0
    history = []
    parent, previous, steps = reg["id"], baseline, reg["initial"]
    events_dir = safe_path(root, "events")
    payloads = Payloads(root)
    payloads.remember(baseline)
    last = reg["start"]
    pending = 0
    existing = {p.name for p in events_dir.iterdir()}
    state = baseline.manifest["release_lock"]["datasets"]
    for event in events:
        updates.checked(event)
        name = event["dataset"]
        if (event["previous"] != last or event["sequence"] != sequence + 1 or state.get(name) != event["from"]
                or event["state"] != {**state, name: event["to"]}):
            raise ValueError("activation chain is inconsistent")
        state, last, sequence = event["state"], event["event_id"], event["sequence"]
        key = f'{event["sequence"]:08d}-{event["event_id"]}'
        dest = safe_path(events_dir, key)
        if key in existing:
            existing.remove(key)
            if pending:
                raise ValueError("missing intermediate impact record")
            receipt = _check(root, reg, baseline, previous, steps, event, parent, dest, replay)
        elif sync:
            receipt = _build(root, reg, baseline, previous, steps, event, parent, dest, payloads)
        else:
            pending += 1
            continue
        summary = receipt["summary"]
        steps, parent = receipt["steps"], receipt["id"]
        previous = Snapshot(dest / "workspace/snapshots/current", summary["current_snapshot"])
        if sync:
            payloads.remember(previous)
        result = {**summary, "impact_id": parent, "directory": str(dest)}
        if claim or output:
            result["matches"] = _trace(dest, baseline, claim, output, indexed="tracking" in summary)
        if claim and "claim_rules" in reg:
            rules = reg["claim_rules"]["claims"]
            evaluated = _json(dest / "evaluation/claims.json")["claims"]
            result["evaluation_match"] = next((row for rule, row in zip(rules, evaluated)
                                               if rule["id"] == claim), None)
        history.append(result)
    if existing:
        raise ValueError("unlinked impact events or activation rollback")
    if expect and parent != expect:
        raise ValueError("unexpected impact head")
    if replay and pending:
        raise ValueError("unprocessed activations. Run impact sync")
    from .local.pathways import tracking
    studies = sorted(json.loads(previous.read("project.json")[1]).get("transcriptomes", []))
    statuses = {}
    for i, key in enumerate(studies, 1):
        record = json.loads(previous.read(f"transcriptome/{key}/record.json")[1])
        status = tracking(record, state)
        if status:
            statuses[f"study-{i}" if reg["contains_sample_data"] else key] = status
    return {"subscription": reg["id"], "head": parent, "baseline": baseline.id,
            **({"claim_rules_sha256": execution.digest(reg["claim_rules"])} if "claim_rules" in reg else {}),
            "pending": pending, "events": history, "tracking": statuses,
            "contains_sample_data": reg["contains_sample_data"]}


def sync_all():
    if not _root().exists():
        return []
    receipts = []
    for root in sorted(_root().iterdir()):
        if root.name.startswith(".") or not (root / "registration.json").is_file():
            continue
        try:
            result = process(root.name, sync=True)
            last = result["events"][-1] if result["events"] else None
            receipts.append({"subscription": result["subscription"], "head": result["head"], "latest": last})
        except Exception as error:
            # An activation is already committed. Never lose it or block other projects.
            receipts.append({"status": "pending", "tracker": digest(root.name.encode()),
                             "error": type(error).__name__, "retry": "biomount impact sync"})
    return receipts


def command(argv):
    from . import claim_operations
    if argv and argv[0] in claim_operations.ALL_OPERATIONS:
        return claim_operations.dispatch(argv)
    parser = argparse.ArgumentParser(prog="biomount impact", epilog=claim_operations.HELP,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="verb", required=True)
    claims.options(sub.add_parser("evaluate", allow_abbrev=False, help="re-evaluate claims on frozen evidence",
                                 epilog=claim_operations.HELP, formatter_class=argparse.RawDescriptionHelpFormatter))
    sub.add_parser("history", help="verify and list committed local release activations")
    register_cmd = sub.add_parser("register", help="bind a project or frozen baseline to the activation journal")
    register_cmd.add_argument("--name", required=True)
    select = register_cmd.add_mutually_exclusive_group(required=True)
    select.add_argument("--project", type=Path)
    select.add_argument("--snapshot", type=Path)
    register_cmd.add_argument("--dependencies", type=Path)
    register_cmd.add_argument("--rules", type=Path, help="bind local claim rules for every activation and export")
    register_cmd.add_argument("--read-set", type=Path)
    register_cmd.add_argument("--artifacts-root", type=Path)
    register_cmd.add_argument("--since", help="activation ID for a historical starting point")
    sync = sub.add_parser("sync")
    sync.add_argument("--name")
    check = sub.add_parser("verify")
    check.add_argument("--expect")
    target = check.add_mutually_exclusive_group(required=True)
    target.add_argument("--name")
    target.add_argument("--bundle", type=Path)
    export = sub.add_parser("export", help="export a verified offline subscription without local registry paths")
    export.add_argument("--name", required=True)
    export.add_argument("--out", type=Path, required=True)
    export.add_argument("--include-artifacts", action="store_true", help="also copy verified external baseline output files")
    export.add_argument("--run", action="append", type=Path, default=[], help="include this verified event run and its outputs")
    trace = sub.add_parser("trace")
    locations = trace.add_mutually_exclusive_group(required=True)
    locations.add_argument("--name")
    locations.add_argument("--bundle", type=Path, help="verify and trace a received handoff offline")
    trace.add_argument("--expect", help="expected subscription head or bundle digest")
    filt = trace.add_mutually_exclusive_group()
    filt.add_argument("--claim")
    filt.add_argument("--output")
    from . import attest
    for action in (trace, check):
        attest.verification_options(action)
    args = vars(parser.parse_args(argv))
    verb = args.pop("verb")
    if verb == "evaluate":
        return claims.run(**args)
    bundle = args.pop("bundle", None)
    trust = {key: args.pop(key, None) for key in ("identity", "allowed_signers", "receipt", "timestamp", "tsa_ca")}
    if any(value is not None for value in trust.values()):
        if not bundle:
            raise ValueError("attestation options require --bundle")
        result = attest.verify(bundle.resolve(), **trust, expected=args["expect"],
                               trace={"claim": args.get("claim"), "output": args.get("output")})
    elif verb == "history":
        result = updates.history()
    elif verb == "register":
        result = register(**args)
    elif verb == "sync" and not args["name"]:
        result = sync_all()
    elif verb == "export":
        from .impact_bundle import export
        result = export(**args)
    elif bundle:
        from .impact_bundle import verify
        result = verify(bundle, expect=args["expect"], claim=args.get("claim"), output=args.get("output"))
    else:
        result = process(**args, sync=verb == "sync", replay=verb == "verify")
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return int(isinstance(result, list) and any(r.get("status") == "pending" for r in result))
