"""Portable two-version evidence views, addressed by the snapshots and comparison they contain."""

import argparse
import csv
import io
import json
import tempfile
from pathlib import Path

from . import drift
from .projects import JSON, json_bytes
from .recheck import _safe_output, markdown
from .resources import ResourceNotFound
from .snapshots import FrozenResources, Snapshot, digest, safe_path
from .storage import locked

FORMAT = "biomount.workspace.v1"
SIDES = ("baseline", "current")
BINS = {"changed": {"CHANGED", "CONTRADICTED", "WITHDRAWN_OR_MERGED", "IDENTITY_CHANGED"},
        "contradicted": {"CONTRADICTED"}, "identity_changed": {"IDENTITY_CHANGED"},
        "not_comparable": {"NOT_COMPARABLE"}}


def _coverage_lost(item):
    return (item.get("reason") == "current did not record this field"
            or item.get("coverage_lost") is True)


def _derived(report):
    yield "diff/drift.json", JSON, json_bytes(report)
    yield "diff/report.md", "text/markdown", markdown(report).encode()
    for name in (*BINS, "coverage_lost"):
        out = io.StringIO()
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(("item", "evidence", "status", "baseline_record", "current_record"))
        for i, item in enumerate(report["items"]):
            selected = _coverage_lost(item) if name == "coverage_lost" else item["status"] in BINS[name]
            if selected:
                table.writerow((i, item["evidence"], item["status"], *((item[k] or {}).get("record") for k in
                                                                       ("baseline_ref", "current_ref"))))
        yield f"diff/{name}.tsv", "text/tab-separated-values", out.getvalue().encode()


class Workspace(FrozenResources):
    entrypoint = "workspace.json"

    def __init__(self, directory, expected=None):
        self.root = Path(directory).resolve()
        self.raw_manifest = safe_path(self.root, self.entrypoint).read_bytes()
        self.manifest = json.loads(self.raw_manifest)
        if not isinstance(self.manifest, dict):
            raise ValueError("expected a workspace manifest")
        identity = self.manifest.copy()
        self.id = identity.pop("workspace_id", None)
        if (identity.get("format") != FORMAT or self.id != digest(json_bytes(identity))
                or self.raw_manifest != json_bytes(self.manifest) or (expected is not None and expected != self.id)
                or identity.get("skills") != [] or not isinstance(identity.get("contains_sample_data"), bool)):
            raise ValueError("workspace manifest identity mismatch")
        self.prefix = f"bio://workspace/{self.id}/"
        self.snapshots = {side: Snapshot(safe_path(self.root, f"snapshots/{side}"), identity[side]) for side in SIDES}
        self.views = identity["files"]
        names = {"diff/drift.json", "diff/report.md"} | {f"diff/{k}.tsv" for k in (*BINS, "coverage_lost")}
        if set(self.views) != names:
            raise ValueError("unexpected workspace views")
        self.resources = {p: (m["mime_type"], m["size"]) for p, m in self.views.items()}
        self.resources[self.entrypoint] = JSON, len(self.raw_manifest)
        for side, snapshot in self.snapshots.items():
            for r in snapshot.list_resources():
                self.resources[f"snapshots/{side}/{r['name']}"] = r["mimeType"], r["size"]

    def list_resources(self):
        return [{"uri": self.prefix + p, "name": p, "mimeType": mime, "size": size}
                for p, (mime, size) in sorted(self.resources.items())]

    def read_uri(self, uri):
        if not uri.startswith(self.prefix):
            raise ResourceNotFound(uri)
        return self.read(uri[len(self.prefix):])

    def read(self, path):
        if path not in self.resources:
            raise ResourceNotFound(path)
        if path == self.entrypoint:
            return JSON, self.raw_manifest
        if path.startswith("snapshots/"):
            _, side, tail = path.split("/", 2)
            return self.snapshots[side].read(tail)
        data = safe_path(self.root, path).read_bytes()
        meta = self.views[path]
        if digest(data) != meta["sha256"] or len(data) != meta["size"]:
            raise ValueError(f"workspace view digest mismatch: {path}")
        return meta["mime_type"], data

    def verify(self, *, replay=False):
        for snap in self.snapshots.values():
            snap.verify()
        actual = {p.relative_to(self.root).as_posix() for p in self.root.rglob("*") if p.is_file() or p.is_symlink()}
        if actual != self.resources.keys():
            raise ValueError("workspace file inventory mismatch")
        for path in self.views:
            self.read(path)
        report = json.loads(self.read("diff/drift.json")[1])
        if (any(report[s]["snapshot_id"] != self.snapshots[s].id for s in SIDES)
                or report["drift_id"] != self.manifest["drift_id"]
                or report["contains_sample_data"] != self.manifest["contains_sample_data"]):
            raise ValueError("comparison does not identify the workspace snapshots")
        if replay:
            fresh = drift.compare_verified(*(self.snapshots[s] for s in SIDES))
            for path, mime, body in _derived(fresh):
                if self.read(path) != (mime, body):
                    raise ValueError("workspace comparison differs from current rules or frozen evidence; build a fresh workspace")
        return report


def build(baseline, current, out):
    sources = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
    out = Path(out).resolve()
    _safe_output(out.parent if (out / "workspace.json").is_file() else out)
    if out.exists() and not (out / "workspace.json").is_file():
        raise ValueError("output already exists and is not a Biomount workspace")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "view"
        stage.mkdir(mode=0o700)
        copied = []
        for side, source in sources.items():
            source.verify()
            directory = stage / "snapshots" / side
            for path in ("manifest.json", *source.files):
                dest = safe_path(directory, path)
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(source.read(path)[1])
            copied.append(Snapshot(directory, expected=source.id))
        report = drift.compare(*copied)
        (stage / "diff").mkdir()
        files = {}
        for path, mime, data in _derived(report):
            safe_path(stage, path).write_bytes(data)
            files[path] = {"sha256": digest(data), "size": len(data), "mime_type": mime}
        manifest = {"format": FORMAT, **{s: sources[s].id for s in SIDES}, "drift_id": report["drift_id"],
                    "contains_sample_data": report["contains_sample_data"], "skills": [], "files": files}
        ident = digest(json_bytes(manifest))
        (stage / "workspace.json").write_bytes(json_bytes({**manifest, "workspace_id": ident}))
        with locked(out.parent / ".biomount-workspace.lock"):
            if out.exists():
                Workspace(out, ident).verify()
            else:
                stage.rename(out)
    return ident


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount workspace")
    sub = parser.add_subparsers(dest="verb", required=True)
    make = sub.add_parser("build")
    for k in (*SIDES, "out"):
        make.add_argument("--" + k, type=Path, required=True)
    check = sub.add_parser("verify")
    check.add_argument("directory", type=Path)
    check.add_argument("--expect")
    check.add_argument("--replay", action="store_true", help="also reproduce all views with the installed rules")
    args = parser.parse_args(argv)
    if args.verb == "build":
        print(build(args.baseline, args.current, args.out))
    else:
        workspace = Workspace(args.directory, args.expect)
        workspace.verify(replay=args.replay)
        print(workspace.id)
    return 0
