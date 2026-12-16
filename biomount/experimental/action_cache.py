"""A signed, offline result cache for deterministic public claim comparisons."""

import argparse
from collections import Counter
from functools import lru_cache
import json
import os
from pathlib import Path
import platform
import re
import sys
import tempfile
import time

from .. import __version__, advisory_store, attest, claim_signing, claims, drift, execution, policy
from . import action_oci
from ..config import CONFIG
from ..projects import json_bytes
from ..readset import ReadSet
from ..recheck import _atomic, _safe_output
from ..snapshots import Snapshot, digest, safe_path
from ..storage import atomic_json, locked

FORMAT = "biomount.claim-action.v1"
RECEIPT = "biomount.claim-action-receipt.v1"
NAMES = (*claims.FILES, "engine.json", "engine.sig")
# SHA-256 of each full input_sha256 map from the bundled synthetic bulk and cell studies.
SYNTHETIC = {
    "bulk-demo": ("bulk-01", {"08013a544426b9279731a0bcb5e3ea9f52f77e41490ddc8893969f4d8caffe88"}),
    "cells-demo": ("cells-01", {"d4ae2d790f8161a5d427d48b62c4ceaeb826fba5532015a2c65c337687446322",
                                "f3fdcbf7f935a92ea81c97c2819626b4c5fe98b7be5f7b993c13bbecebdb0017"}),
}


def _check_studies(snap, project):
    paths = {path for path in snap.manifest["evidence"] if path.startswith("transcriptome/")}
    if (paths != {f"transcriptome/{name}/record.json" for name in project.get("transcriptomes", [])}
            or (paths and project.get("sample_derived") != [])):
        raise ValueError("RNA cache requires explicitly non-sample synthetic inputs")
    for path in paths:
        record = json.loads(snap.read(path)[1])
        accession, inputs = SYNTHETIC.get(record["id"], (None, set()))
        sources = record["provenance"]["sources"]
        if (path != f'transcriptome/{record["id"]}/record.json'
                or record["study_identity"] != {"namespace": "synthetic", "accession": accession}
                or execution.digest(record["input_sha256"]) not in inputs
                or len(sources) != 1 or sources[0]["dataset"] != "rna-studies"
                or sources[0]["url"] != "https://example.org/synthetic-rna"):
            raise ValueError("RNA cache only accepts the verified synthetic examples/rna inputs")


@lru_cache(maxsize=1)
def _program():
    return digest(Path(sys.executable).read_bytes())


def _engine(container_sha256):
    if container_sha256 is not None and not re.fullmatch("[0-9a-f]{64}", container_sha256):
        raise ValueError("expected a lowercase 64-digit container SHA-256")
    return {"name": platform.python_implementation(), "version": platform.python_version(),
            "program_sha256": _program(), "container_sha256": container_sha256}


def _inputs(baseline, current, rules, container_sha256):
    snaps, settings = {}, {}
    for side, root in (("baseline", baseline), ("current", current)):
        snap = root if isinstance(root, Snapshot) else Snapshot(root)
        snap.verify()
        project = json.loads(snap.read("project.json")[1])
        if (snap.contains_sample_data or project.get("privacy", "open") not in ("open", "offline")
                or any(project.get(k) for k in ("claims", "spatial"))):
            raise ValueError("cache rejects private, sample-derived, spatial and embedded claim inputs")
        _check_studies(snap, project)
        snaps[side] = snap
        settings[side] = execution.options_digest(project)
    spec = claims.read_rules(json_bytes(rules) if isinstance(rules, dict) else Path(rules).read_bytes())
    if any(t["record"].startswith("sha256:") for terms in claims.predicates(spec).values() for t in terms):
        raise ValueError("public cache does not accept masked record references")
    impl = execution.claim_kernel()
    descriptor = {
        "format": FORMAT, "operation": "impact.evaluate", "biomount": __version__,
        "engine": _engine(container_sha256),
        "software_sha256": impl.software_sha256,
        "inputs": {k: snap.id for k, snap in snaps.items()},
        "parameters": {"material_gene_counts": False, "project_settings_sha256": settings},
        "rules": {"format": spec["format"], "sha256": execution.digest(spec),
                  "drift_version": drift.VERSION, "implementation_sha256": impl.rules_sha256},
    }
    return snaps, spec, descriptor


def action_key(baseline, current, rules, *, container_sha256=None):
    """Compute locally after validating both CAS inputs. Accept verified snapshot objects or paths."""
    return execution.digest(_inputs(baseline, current, rules, container_sha256)[2])


def _cpu():
    # Include a completed ssh-keygen child's CPU where the OS reports it.
    t = os.times()
    return time.process_time_ns() + round((t.children_user + t.children_system) * 1_000_000_000)


def _place(path):
    if path.is_symlink():
        raise ValueError("cache and output directories must not be links")
    root = path.resolve()
    _safe_output(root)
    if advisory_store._root() in (root, *root.parents):
        raise ValueError("keep results and cache outside the public advisory store")
    return root


def _write(dest, files):
    if dest.exists() or dest.is_symlink():
        raise ValueError("choose a new result directory or an unused action key")
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "results"
        stage.mkdir(mode=0o700)
        for name, data in files.items():
            _atomic(stage / name, data)
        stage.rename(dest)


def _read(root, key, oci, names=NAMES):
    if oci:
        return action_oci.get(root, key, names)
    folder = safe_path(root, key)
    if not folder.exists():
        return None
    if not folder.is_dir() or {p.name for p in folder.iterdir()} != set(names):
        raise ValueError("incomplete cache entry or unexpected file")
    return {n: action_oci.read(safe_path(folder, n)) for n in names}


def _receipt(action, identity, files, elapsed):
    value = {
        "format": RECEIPT, "action_key": execution.digest(action), "action": action,
        "identity": identity, "compute_cpu_ns": elapsed,
        "files": {k: digest(v) for k, v in files.items()},
    }
    if "claims.json" in files:
        value["evaluation_id"] = json.loads(files["claims.json"])["evaluation_id"]
    else:
        value["result_id"] = execution.digest(value["files"])
    return {**value, "receipt_id": execution.digest(value)}


def _check_results(snaps, spec, action, files):
    """Reconcile signed claims and original deliveries without rerunning drift or inference."""
    raw = files["claims.json"]
    report = json.loads(raw)
    rows = report["claims"]
    if spec["format"] != claims.FORMAT:
        from .. import claim_v3
        if (report["rules_sha256"] != action["rules"]["sha256"] or report["snapshots"] != action["inputs"]
                or report["software_sha256"] != action["software_sha256"]
                or report["semantics"] != execution.CLAIM_SEMANTICS):
            raise ValueError("cached graph differs from requested computation")
        batches = claim_v3.verify(report, files)
        grounded = {r["id"] for r in rows if r["machine_grounded"]}
        for side, snapshot in snaps.items():
            batch = ReadSet(snapshot, None).verified(files[f"{side}.reads.json"], require=grounded)
            if batch != batches[side]:
                raise ValueError("cached graph selection differs from the original snapshot")
        return {k: report[k] for k in ("evaluation_id", "summary")}
    counts = Counter(c["status"] for c in rows)
    if (raw != json_bytes(report) or report["format"] != "biomount.claim-evaluation.v1"
            or report["evaluation_id"] != execution.digest({k: v for k, v in report.items() if k != "evaluation_id"})
            or report["software_sha256"] != action["software_sha256"] or report["snapshots"] != action["inputs"]
            or report["rules_sha256"] != action["rules"]["sha256"]
            or report["review_sha256"] != digest(files["review.tsv"])
            or report["contains_sample_data"] is not False or report["redacted"] is not False
            or counts.keys() - set(claims.STATUSES) or report["summary"] != {s: counts[s] for s in claims.STATUSES}
            or [r["id"] for r in rows] != [c["id"] for c in spec["claims"]]):
        raise ValueError("cached claims differ from requested inputs or result digests")
    for side, snapshot in snaps.items():
        data = files[f"{side}.reads.json"]
        required = {r["id"] for r in rows if r["status"] != "undetermined"}
        reads = ReadSet(snapshot, None).verified(data, require=required)
        if (digest(data) != report["read_sets_sha256"][side] or set(reads["citations"]) != required
                or data != json_bytes(reads)):
            raise ValueError("cached read sets do not match the evaluation")
        for rule, row in zip(spec["claims"], rows):
            terms = row["premises"]
            if len(terms) != len(rule["all"]) or any(
                not term.items() <= proof.items() for term, proof in zip(rule["all"], terms)
            ):
                raise ValueError("cached premises differ from requested rules")
            if row["id"] in required:
                if {k for t in terms for k in claims.receipt_keys(t[side])} != set(reads["citations"][row["id"]]):
                    raise ValueError("cached premise lacks its exact delivered citation")
                for term in terms:
                    part = term[side]
                    desc = reads["reads"][part["receipt"]]["selection"]
                    if (part.get("pointer") != desc["pointer"] or digest(json_bytes(part["actual"])) != desc["payload_sha256"]
                            or (side == "baseline" and desc["path"] != term["record"])):
                        raise ValueError("cached proof differs from cited bytes")
                    if term["field"] in claims.RNA_COLUMNS:
                        column = claims.RNA_COLUMNS[term["field"]]
                        selector = {"field": claims.RNA, "column": column,
                                    "row": {k: term[k] for k in ("cell_type", "feature_id")}}
                        if (desc["selector"] != selector or part["column"] != column
                                or part["table_sha256"] != desc["table_sha256"]):
                            raise ValueError("cached RNA proof differs from the measured row")
                    if "template" in term:
                        context = reads["reads"][part["context_receipt"]]["selection"]
                        if context["pointer"] != "/population_frequency" or context["path"] != desc["path"]:
                            raise ValueError("cached frequency context differs from the measured allele")
    return {k: report[k] for k in ("evaluation_id", "summary")}


def _compute(snaps, spec):
    return claims.evaluate(snaps, drift.compare_verified(**snaps), spec)


def _accounting_folder(root):
    folder = CONFIG.data_dir.resolve() / "claim-cache-usage"
    _safe_output(folder)
    if folder in (root, *root.parents) or root in folder.parents:
        raise ValueError("keep the public cache separate from local accounting")
    return folder


def _usage(root, oci, event=None, saved=0, replay=False):
    # Never send local accounting back with the public artifact or change a read-only cache.
    folder = _accounting_folder(root)
    name = execution.digest([str(root), oci])
    path = safe_path(folder, name + ".json")
    with locked(safe_path(folder, name + ".lock")):
        stats = json.loads(path.read_bytes()) if path.exists() else dict.fromkeys(
            ("builds", "hits", "misses", "replays", "estimated_saved_cpu_ns"), 0)
        if event:
            stats[event] += 1
            stats["replays"] += int(replay)
            stats["estimated_saved_cpu_ns"] += saved
            atomic_json(path, stats)
    calls = stats["hits"] + stats["misses"]
    return {**stats, "hit_rate": stats["hits"] / calls if calls else None,
            "cpu_hours_saved_estimate": stats["estimated_saved_cpu_ns"] / 3.6e12}


def _task(args):
    if args.rna:
        from . import claim_rna_cache

        spec = json.loads(action_oci.read(args.input, 65536), object_pairs_hook=claims._unique)
        return claim_rna_cache.task(args.input, spec, SYNTHETIC, _engine(args.container_sha256))
    snaps, spec, action = _inputs(args.baseline, args.current, args.rules, args.container_sha256)
    outputs = claims.FILES if spec["format"] == claims.FORMAT else claims.GRAPH_FILES
    return (action, outputs, lambda: _compute(snaps, spec)[1],
            lambda files: _check_results(snaps, spec, action, files))


def _run(args):
    if args.operation != "key":
        oci = args.oci_layout is not None
        root = _place(args.oci_layout if oci else args.store)
        _accounting_folder(root)
    if args.operation == "stats":
        return 0, _usage(root, oci)
    action, outputs, compute, check = _task(args)
    key = execution.digest(action)
    if args.operation == "key":
        return 0, {"action_key": key, "action": action}
    started = _cpu()
    if args.operation == "build":
        signing_key = attest._external(root, args.key)
        files = compute()
        elapsed = _cpu() - started
        if set(files) != set(outputs) or any(len(v) > action_oci.MAX for v in files.values()):
            raise ValueError("unexpected or oversized result files")
        result = check(files)
        receipt = _receipt(action, args.identity, files, elapsed)
        files["engine.json"] = json_bytes(receipt)
        files["engine.sig"] = claim_signing.sign("cache", files["engine.json"], args.identity, signing_key)
        lock = safe_path(root.parent, ".bm-cache-" + execution.digest(str(root)) + ".lock")
        with locked(lock):
            if oci:
                action_oci.put(root, key, files)
            else:
                _write(safe_path(root, key), files)
        _usage(root, oci, "builds")
        saved, lookup = 0, None
    else:
        allowed = attest._external(root, args.allowed_signers)
        dest = _place(args.out)
        if root in (dest, *dest.parents) or dest.exists():
            raise ValueError("choose a new output directory outside the cache")
        files = _read(root, key, oci, (*outputs, "engine.json", "engine.sig"))
        if files is None:
            _usage(root, oci, "misses")
            return 1, {"action_key": key, "hit": False}
        signed = files.pop("engine.json")
        claim_signing.verify("cache", signed, args.identity, allowed, files.pop("engine.sig"))
        receipt = json.loads(signed)
        elapsed = receipt["compute_cpu_ns"]
        if (type(elapsed) is not int or not 0 <= elapsed < 2**63
                or signed != json_bytes(_receipt(action, args.identity, files, elapsed))
                or args.expect not in (None, receipt["receipt_id"])):
            raise ValueError("cached result, signed action or receipt pin mismatch")
        result = check(files)
        if args.replay and files != compute():
            raise ValueError("independent full replay disagrees with signed cache entry")
        _write(dest, files)
        lookup = _cpu() - started
        saved = 0 if args.replay else max(0, elapsed - lookup)
        _usage(root, oci, "hits", saved, args.replay)
    return 0, {**result, "action_key": key, "receipt_id": receipt["receipt_id"],
               "hit": args.operation == "use", "replayed": bool(getattr(args, "replay", False)),
               "lookup_cpu_seconds": lookup / 1e9 if lookup is not None else None,
               "compute_cpu_seconds": elapsed / 1e9, "cpu_seconds_saved_estimate": saved / 1e9}


def command(argv):
    rna = bool(argv and argv[0] == "rna")
    if rna:
        argv = argv[1:]
    parser = argparse.ArgumentParser(prog="bm exp cache" + (" rna" if rna else ""),
                                     description=__doc__, allow_abbrev=False,
                                     epilog="Use bm exp cache rna --help for bundled synthetic RNA calculations.")
    parser.set_defaults(rna=rna)
    actions = parser.add_subparsers(dest="operation", required=True)
    for operation in ("key", "build", "use", "stats"):
        p = actions.add_parser(operation, allow_abbrev=False)
        if operation != "key":
            location = p.add_mutually_exclusive_group(required=True)
            location.add_argument("--store", type=Path)
            location.add_argument("--oci-layout", type=Path, help="local OCI image layout, never a registry URL")
        if operation == "stats":
            continue
        p.add_argument("--public", required=True, action="store_true",
                       help="all inputs, labels and results may be redistributed")
        for name in (("input",) if rna else ("baseline", "current", "rules")):
            p.add_argument("--" + name, type=Path, required=True)
        p.add_argument("--container-sha256", help="independently known image digest, lowercase hex")
        if operation == "key":
            continue
        p.add_argument("--identity", required=True)
        if operation == "build":
            p.add_argument("--key", required=True, type=Path)
        else:
            p.add_argument("--allowed-signers", required=True, type=Path)
            p.add_argument("--out", required=True, type=Path)
            p.add_argument("--replay", action="store_true", help="compare a full local recomputation byte for byte")
            p.add_argument("--expect", help="independently pinned receipt ID")
    try:
        with policy.mount("offline"):
            status, result = _run(parser.parse_args(argv))
    except (TypeError, AttributeError, IndexError, KeyError, OverflowError, RecursionError) as exc:
        raise ValueError("malformed claim cache inputs or entry") from exc
    print(json.dumps(result, indent=2))
    return status
