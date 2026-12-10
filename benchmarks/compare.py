"""Run: python -m benchmarks.compare --output result.json"""

import argparse
import hashlib
import json
import os
import platform
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from contextlib import ExitStack
from datetime import datetime, timezone
from pathlib import Path

from biomount.projects import json_bytes
from biomount.snapshots import Snapshot
from . import fixture, model_trial, routes, task


class Traced:
    def __init__(self, backend):
        self.backend = backend
        self.observed = {}
        self.operations = []

    def list(self):
        self.operations.append({"operation": "list"})
        return sorted(self.backend.list())

    def read(self, path):
        try:
            data = self.backend.read(path)
        except routes.READ_ERRORS as exc:
            self.operations.append({"operation": "read_error", "path": path, "error": type(exc).__name__})
            raise
        self.observed[path] = hashlib.sha256(data).hexdigest()
        self.operations.append({"operation": "read", "path": path, "bytes": len(data), "sha256": self.observed[path]})
        return data


def elapsed(start):
    return round((time.perf_counter() - start) * 1000, 3)


def tree_hash(reader):
    by_name = {path: hashlib.sha256(reader.read(path)).hexdigest() for path in reader.list()}
    return hashlib.sha256(json_bytes(by_name)).hexdigest(), len(by_name)


def compare_peer(result, peer):
    if peer.get("format") != result["format"] or not all(r.get("host", {}).get("label") for r in (result, peer)):
        raise ValueError("peer comparison requires compatible reports and explicit host labels")
    same_id = peer["snapshot_id"] == result["snapshot_id"]
    same_tree = peer["tree_sha256"] == result["tree_sha256"]
    same_archive = same_id and same_tree
    if peer.get("scientific_format") == result["scientific_format"] and peer.get("scientific_content_sha256"):
        same_content = peer["scientific_content_sha256"] == result["scientific_content_sha256"]
    else:
        same_content = True if same_archive else None
    def matching(name):
        key = name + "_digest"
        fmt = name + "_format"
        if result.get(fmt) and result.get(fmt) == peer.get(fmt) and result.get(key) and peer.get(key):
            return result[key] == peer[key]
        return None
    evidence = matching("evidence")
    execution = matching("execution")
    comparable = evidence if evidence is not None else same_content
    if same_id != same_tree or comparable is False or (same_archive and (execution is False or same_content is False)):
        status = "mismatch"
    elif comparable is None:
        status = "not_comparable"
    else:
        status = "same_host_label" if peer["host"]["label"] == result["host"]["label"] else "matched_reported_hosts"
    return {"status": status, "peer": peer["host"], "archive_equal": same_archive,
            "scientific_content_equal": same_content, "evidence_equal": evidence, "execution_equal": execution,
            "equal_evidence": comparable}


def prepare_snapshot(args, work):
    rebuild = None
    if args.snapshot:
        snapshot = Snapshot(args.snapshot)
    else:
        store = args.store or work / "store"
        first = fixture.build(store, work / "first.sqlite")
        second = fixture.build(work / "rebuild", work / "independent.sqlite")
        snapshot = Snapshot(first["directory"], first["snapshot_id"])
        rebuilt = Snapshot(second["directory"], second["snapshot_id"])
        rebuilt.verify()
        rebuild = snapshot.compare_content(rebuilt)
        if not rebuild["scientific_content_equal"]:
            raise ValueError("two independent fixture builds differed in scientific content")
    if snapshot.manifest.get("data_origin") != "synthetic-fixture" or snapshot.manifest["project"] != "hematology-fixture":
        raise ValueError("this benchmark grades the hematology fixture only")
    snapshot.verify()
    copy = work / "transferred"
    shutil.copytree(snapshot.root, copy)
    empty_cache = work / "empty-cache"
    env = {**os.environ, "BIOMOUNT_CACHE_DIR": str(empty_cache)}
    verified = subprocess.check_output([sys.executable, "-m", "biomount", "verify", str(copy), "--expect", snapshot.id],
                                       cwd=routes.ROOT, env=env, timeout=60).decode().strip()
    if verified != snapshot.id or empty_cache.exists():
        raise ValueError("detached copy verification failed")
    return snapshot, rebuild


def run(args, work):
    snapshot, rebuild = prepare_snapshot(args, work)
    expected_tree, file_count = tree_hash(routes.Directory(snapshot.root))
    result = {"format": "biomount.benchmark.v1", "created_at": datetime.now(timezone.utc).isoformat(),
              "host": {"label": args.host_label, "system": platform.system(), "release": platform.release(),
                       "arch": platform.machine(), "python": platform.python_version()},
              **snapshot.identifiers(), "tree_sha256": expected_tree, "file_count": file_count, "data_origin": "synthetic-fixture",
              "independent_rebuild": "not_run_for_supplied_snapshot" if args.snapshot else "pass",
              "rebuild_comparison": rebuild,
              "detached_copy_empty_cache": "pass", "cross_machine": {"status": "not_measured"},
              "human_interventions": {"status": "not_measured", "count": None},
              "model": {"status": "not_run", "reason": "supply a model ID and a chat completions endpoint"},
              "task": task.TASK, "repeats": args.repeats, "order_seed": args.seed, "orders": [], "routes": {}}
    if args.operator_log:
        records = json.loads(args.operator_log.read_text(encoding="utf-8"))
        if not isinstance(records, dict) or not records or not set(records) <= {"cli", "mcp", "mcpfs", "directory"}:
            raise ValueError("operator log needs per-route arrays")
        for events in records.values():
            if not isinstance(events, list) or not all(isinstance(e, str) and e.strip() for e in events):
                raise ValueError("operator events must be nonempty descriptions")
        result["human_interventions"] = {"status": "operator_reported", "events": records,
                                         "counts": {k: len(v) for k, v in records.items()}}
    if args.peer:
        result["cross_machine"] = compare_peer(result, json.loads(args.peer.read_bytes()))
    creators = {"cli": lambda: routes.CLI(snapshot), "mcp": lambda: routes.MCP(snapshot),
                "mcpfs": lambda: routes.Mount(snapshot, work), "directory": lambda: routes.export(snapshot, work / "export")}
    backends = {}
    rng = random.Random(args.seed)
    with ExitStack() as stack:
        for name, create in creators.items():
            start = time.perf_counter()
            try:
                backend = create()
            except routes.Unavailable as exc:
                result["routes"][name] = {"status": "unavailable", "reason": str(exc)}
            except (OSError, RuntimeError, subprocess.SubprocessError) as exc:
                result["routes"][name] = {"status": "failed", "reason": str(exc)}
            else:
                setup_ms = elapsed(start)
                stack.callback(backend.close)
                backends[name] = backend
                result["routes"][name] = {"status": "ok", "setup_ms": setup_ms, "trials": []}
        for _ in range(args.repeats):
            order = list(backends)
            rng.shuffle(order)
            result["orders"].append(order)
            for name in order:
                row = result["routes"][name]
                reader = Traced(backends[name])
                start = time.perf_counter()
                try:
                    report = task.extract(reader)
                    duration = elapsed(start)
                    grade = task.grade(report, reader.observed)
                    row["trials"].append({"milliseconds": duration, "grade": grade, "report": report,
                                          "read_sha256": reader.observed, "operations": reader.operations})
                    if not grade["pass"]:
                        row["status"] = "failed"
                except (OSError, ValueError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
                    row.update(status="failed", reason=str(exc))
        for name, backend in backends.items():
            row = result["routes"][name]
            try:
                sha, count = tree_hash(backend)
                row.update(tree_sha256=sha, file_count=count)
                if sha != expected_tree or count != file_count:
                    row.update(status="failed", reason="catalog or file bytes differ from the frozen snapshot")
            except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
                row.update(status="failed", reason=str(exc))
            if row["trials"]:
                row["median_ms"] = round(statistics.median(t["milliseconds"] for t in row["trials"]), 3)
        if args.model:
            model = {"status": "ok", "requested": args.model, "temperature": 0, "repeats": args.model_repeats,
                     "orders": [], "routes": {}}
            result["model"] = model
            for _ in range(args.model_repeats):
                order = [k for k in backends if result["routes"][k]["status"] == "ok"]
                rng.shuffle(order)
                model["orders"].append(order)
                for name in order:
                    entry = model_trial.trial(Traced(backends[name]), name, snapshot, args.model, args.model_url)
                    model["routes"].setdefault(name, []).append(entry)
                    if entry["stop"].startswith("model_error"):
                        model["status"] = "endpoint_error"
                        return result
            returned = {t["returned_model"] for trials in model["routes"].values() for trial in trials for t in trial["turns"]}
            if len(returned) != 1 or None in returned:
                model["status"] = "unverified_model_identity"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--store", type=Path, help="keep generated synthetic snapshot and receipt")
    inputs.add_argument("--snapshot", type=Path, help="use a previously generated benchmark snapshot")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--host-label")
    parser.add_argument("--peer", type=Path, help="compare to another host's result")
    parser.add_argument("--operator-log", type=Path)
    parser.add_argument("--model")
    parser.add_argument("--model-url", help="explicit OpenAI-compatible chat completions URL")
    parser.add_argument("--model-repeats", type=int, default=3)
    parser.add_argument("--require-all", action="store_true", help="also fail if a transport is unavailable")
    args = parser.parse_args()
    if min(args.repeats, args.model_repeats) < 1 or bool(args.model) != bool(args.model_url):
        parser.error("use positive repeats; --model and --model-url must be supplied together")
    with tempfile.TemporaryDirectory(prefix="biomount-bench-") as temp:
        result = run(args, Path(temp).resolve())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(json_bytes(result))
    print(json.dumps({"snapshot_id": result["snapshot_id"], "routes": {
        route: {k: row[k] for k in ("status", "median_ms", "setup_ms", "reason") if k in row}
        for route, row in result["routes"].items()}, "model": result["model"]["status"]}, indent=2))
    bad = {"failed", "unavailable"} if args.require_all else {"failed"}
    return int(any(r["status"] in bad for r in result["routes"].values())
               or result["cross_machine"]["status"] in ("mismatch", "not_comparable")
               or result["model"]["status"] in ("endpoint_error", "unverified_model_identity"))


if __name__ == "__main__":
    raise SystemExit(main())
