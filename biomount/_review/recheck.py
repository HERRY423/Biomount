"""Local-only recheck CLI and publication of reproducible drift reports."""

import argparse
import json
import os
import re
import shutil
import sqlite3
import sys
import tempfile
from contextlib import ExitStack
import zlib
from collections import defaultdict
from datetime import datetime, timezone
from itertools import groupby
from pathlib import Path
from uuid import uuid4

from .config import msg
from . import policy
from .drift import compare_verified
from .drift_records import body
from .drift_schema import STATUSES
from .fetch import Pending
from .local import _hash, pin_releases, release_overrides
from .local.vep import pin_workers
from .projects import Project, json_bytes
from .snapshots import Snapshot, freeze
from .storage import locked


def release_label(value):
    if isinstance(value, dict) and value.get("release"):
        return str(value["release"])
    if isinstance(value, dict) and value.get("slices"):
        return " / ".join(k + " " + str(v["release"]) for k, v in sorted(value["slices"].items()))
    if isinstance(value, dict) and "cache_version" in value:
        return f"VEP {value.get('version')} / cache {value['cache_version']}"
    return _display(value)


def _display(value):
    if value is None:
        return msg("Unrecorded")
    return json.dumps(value, ensure_ascii=False, sort_keys=True).replace("\n", " ")


def markdown(report):
    a, b = (report[k]["snapshot_id"] for k in ("baseline", "current"))
    lines = [msg("# Evidence drift report"), "", msg("Baseline {} and current snapshot {} contain **{} material changes or items for review**.", a, b, report['summary']['material']),
             "", msg("Report ID {}", report['drift_id'])]
    if report["contains_sample_data"]:
        lines += ["", msg("Includes sample-derived evidence. Find the record digests in each snapshot inventory.")]
    coverage = report["summary"].get("coverage")
    if coverage and any(coverage.values()):
        lines += ["", msg("Coverage was lost for {} fields and gained for {}. Another {} were missing on both "
                          "sides and remain excluded from the change count.", coverage['lost'], coverage['gained'], coverage['missing_both'])]
    transitions = set()
    for item in report["items"]:
        va, vb = item["versions"]["from"], item["versions"]["to"]
        if va != vb and (va is not None or vb is not None):
            transitions.add((item["evidence"].partition(".")[0], release_label(va), release_label(vb)))
    if transitions:
        lines += ["", msg("## Data releases"), ""]
        lines.extend(msg("- {} · {} → {}", source, a, b) for source, a, b in sorted(transitions))
    claims = defaultdict(list)
    for claim in report.get("claims", []):
        claims[claim["item"]].append(f"{claim['id']} {claim['effect']}")
    impacts = []
    for label, effects in report.get("claim_summary", {}).items():
        for effect, indices in effects.items():
            n = sum(report["items"][i]["material"] for i in indices)
            if n:
                impacts.append(msg("- {} · {} · {} observations", label, effect, n))
    if impacts:
        lines += ["", msg("## Project claims"), "", *impacts]
    material = [(i, item) for i, item in enumerate(report["items"]) if item["material"]]
    def entity_key(entry):
        ent = entry[1]["entity"]
        return ent["type"], ent["label"]
    for (kind, label), group in groupby(sorted(material, key=entity_key), key=entity_key):
        lines += ["", f"## {kind} · {label}", ""]
        for i, item in group:
            subject = item.get("variation_id") or item.get("paper") or item.get("stratum") or item.get("transcript")
            suffix = f" ({subject})" if subject else ""
            lines += [msg("- **{}** {}{} · {} → {}", item['status'], item['evidence'], suffix, _display(item['from']), _display(item['to']))]
            if item.get("reason"):
                lines.append(f"  {item['reason']}")
            for side, version, tag in (("baseline_ref", "from", "A"), ("current_ref", "to", "B")):
                ref = item[side]
                if ref:
                    lines.append(msg("  {} · {} · SHA-256 {} · release {}", tag, ref['record'], ref['sha256'], release_label(item['versions'][version])))
            if claims[i]:
                lines.append("  " + msg(", ").join(claims[i]))
    return "\n".join(lines) + "\n"


def _safe_output(out):
    for parent in (out, *out.parents):
        for name, format_name in (("manifest.json", "snapshot|observatory|columnar"), ("workspace.json", "workspace"),
                                  ("feed.json", "drift-feed")):
            path = parent / name
            if path.is_file():
                try:
                    value = json.loads(path.read_bytes())
                except (ValueError, OSError):
                    continue
                match = isinstance(value, dict) and re.fullmatch(
                    rf"biomount\.({format_name})\.v[0-9]+", str(value.get("format")))
                if match:
                    raise ValueError(f"output would modify an immutable {match[1]}")


def _private_output(path):
    """Keep local review products out of public feeds and sealed evaluations."""
    from . import advisory_store
    target = path.resolve()
    _safe_output(target)
    if advisory_store._root() in (target, *target.parents):
        raise ValueError("keep private outputs outside the public feed store")
    if any((p / "claims.json").is_file() and (p / "current.reads.json").is_file()
           for p in target.parents):
        raise ValueError("store outputs outside the immutable evaluation")


def _atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    try:
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def publish(out, report):
    _safe_output(out.resolve())
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    files = ("drift.json", "DRIFT.md")
    generation = out / "reports" / report["drift_id"].split(":")[1]
    with locked(out / ".recheck.lock"):
        for destination in (generation, out / "receipts"):
            _safe_output(destination.resolve())
        generation.parent.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=generation.parent) as tmp:
            stage = Path(tmp) / "report"
            stage.mkdir()
            # A full panel can contain hundreds of thousands of fields. Stream the
            # canonical JSON to disk without constructing a second copy of the report.
            with (stage / "drift.json").open("w", encoding="utf-8", newline="\n") as stream:
                json.dump(report, stream, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)
                stream.write("\n")
            (stage / "DRIFT.md").write_bytes(markdown(report).encode())
            if generation.exists():
                if any(_hash(generation / name) != _hash(stage / name) for name in files):
                    raise ValueError("stored drift generation disagrees with its inputs")
            else:
                stage.rename(generation)
        # On POSIX one rename publishes both views together. Windows can read the
        # immutable pair directly even when the invoking account cannot create links.
        if os.name == "posix":
            with tempfile.TemporaryDirectory(dir=out) as tmp:
                link = Path(tmp) / "generation"
                link.symlink_to(generation.relative_to(out))
                link.replace(out / ".current-report")
                for name in files:
                    target = Path(".current-report") / name
                    dest = out / name
                    if not dest.is_symlink() or Path(os.readlink(dest)) != target:
                        link.symlink_to(target)
                        link.replace(dest)
        else:
            with tempfile.TemporaryDirectory(dir=out) as tmp:
                for name in ("DRIFT.md", "drift.json"):
                    staged = Path(tmp) / name
                    shutil.copyfile(generation / name, staged)
                    staged.replace(out / name)
        receipts = out / "receipts"
        receipts.mkdir(exist_ok=True)
        _atomic(receipts / (uuid4().hex + ".json"), json_bytes({
            "drift_id": report["drift_id"], "completed_at": datetime.now(timezone.utc).isoformat()}))


def run(args):
    p = argparse.ArgumentParser(prog="biomount recheck", allow_abbrev=False)
    select = p.add_mutually_exclusive_group(required=True)
    select.add_argument("baseline", type=Path, nargs="?")
    select.add_argument("--store", type=Path)
    p.add_argument("--against", required=True, help="verified snapshot directory or current")
    p.add_argument("--out", type=Path, default=Path("drift"))
    p.add_argument("--use", action="append", default=[], metavar="DATASET=RELEASE")
    p.add_argument("--only-material", action="store_true", help="omit clean baselines from the batch summary")
    p.add_argument("--material-gene-counts", action="store_true")
    p.add_argument("--fail-on", help="comma-separated statuses or coverage_lost, e.g. identity,contradicted,coverage_lost")
    opts = p.parse_args(args)
    aliases = {"IDENTITY": "IDENTITY_CHANGED", "WITHDRAWN": "WITHDRAWN_OR_MERGED"}
    fail = set(STATUSES)
    if opts.fail_on is not None:
        fail = {aliases.get(k, k) for k in (v.strip().upper() for v in opts.fail_on.split(","))}
        if fail - set(STATUSES) - {"COVERAGE_LOST"}:
            raise ValueError("unknown --fail-on status")
    pins = release_overrides(opts.use)
    if pins and opts.against != "current":
        raise ValueError("--use requires --against current")
    out = opts.out.resolve()
    _safe_output(out)
    if opts.store:
        paths = [p for p in sorted(opts.store.iterdir()) if p.is_dir() and
                 (re.fullmatch("[a-f0-9]{64}", p.name) or (p / "manifest.json").is_file())]
    else:
        paths = [opts.baseline]
    if not paths:
        raise ValueError("no snapshots in the input store")
    baselines = [Snapshot(path) for path in paths]
    if opts.store:
        for snapshot in baselines:
            _safe_output((out / snapshot.id).resolve())
    against = None if opts.against == "current" else Snapshot(opts.against)
    for snap in [*baselines, *([against] if against else [])]:
        snap.verify()
        if out == snap.root or snap.root in out.parents:
            raise ValueError("output would modify an input snapshot")
    frozen, record_cache, summary, blocked = {}, {}, [], False
    contains_sample_data = False
    with policy.mount("offline"), ExitStack() as selections:
        if against is None:
            specs = [body(s, "project.json") for s in baselines]
            selections.enter_context(pin_releases(pins))
            selections.enter_context(pin_workers({spec["assembly"] for spec in specs if spec.get("variants")}))
        for snapshot in baselines:
            current = against
            if current is None:
                if snapshot.manifest.get("sample_inputs_redacted"):
                    raise ValueError("a redacted project cannot be refrozen; supply a second verified snapshot")
                project = Project.parse(body(snapshot, "project.json"), source_root=snapshot.root)
                key = json_bytes(project.spec())
                if key not in frozen:
                    target = out / "snapshots"
                    _safe_output(target.resolve())
                    out.mkdir(mode=0o700, parents=True, exist_ok=True)
                    frozen[key] = Snapshot(freeze(target, project=project, allow_local_miss=True, record_cache=record_cache)["directory"])
                current = frozen[key]
            report = compare_verified(snapshot, current, material_gene_counts=opts.material_gene_counts)
            contains_sample_data |= report["contains_sample_data"]
            directory = out / snapshot.id if opts.store else out
            publish(directory, report)
            if not opts.only_material or report["summary"]["material"] or not opts.store:
                summary.append({"baseline": snapshot.id, "current": current.id, "drift_id": report["drift_id"],
                                "contains_sample_data": report["contains_sample_data"],
                                "archive_equal": report["archive_equal"], "scientific_content_equal": report["scientific_content_equal"],
                                "evidence_equal": report["evidence_equal"], "execution_equal": report["execution_equal"],
                                "material": report["summary"]["material"], "coverage": report["summary"]["coverage"],
                                "directory": str(directory)})
            blocked |= any(i["material"] and (i["status"] in fail or
                           ("COVERAGE_LOST" in fail and i.get("coverage_lost"))) for i in report["items"])
    if opts.store:
        result = {"compared": len(baselines), "reports": summary, "contains_sample_data": contains_sample_data}
        out.mkdir(mode=0o700, parents=True, exist_ok=True)
        _atomic(out / "summary.json", json_bytes(result))
    else:
        result = summary[0]
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))
    return int(blocked)


def command(args):
    try:
        return run(args)
    except Pending:
        print("biomount recheck: evidence is pending", file=sys.stderr)
        return 75
    except policy.PolicyDenied as exc:
        print(str(exc), file=sys.stderr)
        return 77
    except (OSError, ValueError, KeyError, TypeError, AttributeError, sqlite3.Error, zlib.error) as exc:
        print(f"biomount recheck: {exc}", file=sys.stderr)
        return 2
