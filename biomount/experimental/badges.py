"""A signed, time-limited statement about one rule, optionally bound to one figure."""

import argparse
from collections import Counter
from datetime import date, datetime, timedelta, timezone
import json
from pathlib import Path
import re
import tempfile

from .. import advisory_store, attest, claim_signing, claim_v3, claims, drift, execution, impact, policy, workflow
from . import action_cache
from ..projects import json_bytes
from ..recheck import _safe_output
from ..snapshots import Snapshot, digest, safe_path

FORMAT = "biomount.claim-badge.v1"
INDEX = "biomount.badge-index.v1"
FILES = {"badge.svg": 16384, "badge.json": 1024 * 1024, "badge.sig": 65536}
SIDES = ("baseline", "current")
COLORS = {
    "still_holds": ("Condition met", "#0a7054"),
    "now_false": ("Condition no longer met", "#a83232"),
    "baseline_false": ("Baseline condition unmet", "#854813"),
    "undetermined": ("Insufficient evidence", "#49596b"),
}
POINTERS = {
    "clinvar.classification": r"/clinvar_variants/rows/[0-9]+/clnsig_class",
    "clinvar.review_status": r"/clinvar_variants/rows/[0-9]+/stars",
    "clinvar.submitters": r"/clinvar_variants/rows/[0-9]+/submitters",
    "gnomad.af": r"/population_frequency/(exome|genome|combined)/af",
}
HASH = re.compile("[0-9a-f]{64}")
GAPS = {
    *claims.UNAVAILABLE.values(), "engine_mismatch", "unsupported_effect", "missing_engine_provenance",
    "missing_row", "untested_or_undefined", "identity_changed", "ambiguous_field", "missing_field",
    "not_comparable", "missing_or_invalid_counts", "indirect_field", "revision_conflict", "invalid_value",
    "dataset_mismatch", "insufficient_allele_number", "inconsistent_frequency", "missing_or_failed_filters",
}


def _day(raw):
    if not isinstance(raw, str) or not re.fullmatch("[0-9]{4}-[0-9]{2}-[0-9]{2}", raw):
        raise ValueError("expected a UTC date YYYY-MM-DD")
    return date.fromisoformat(raw)


def _today():
    return datetime.now(timezone.utc).date()


def _figure(args, baseline, reads, premises):
    if args.figure is None and args.dependencies is None and args.artifacts_root is None:
        return None
    if not (args.figure and args.dependencies):
        raise ValueError("binding a figure requires --figure and --dependencies")
    spec = json.loads(args.dependencies.read_bytes(), object_pairs_hook=claims._unique)
    graph, bindings = impact._bind(spec, baseline, args.artifacts_root.resolve() if args.artifacts_root else None)
    table = workflow._table(graph)
    order = workflow.step_order(table)
    # Preserve explicit illustrates links even when the figure and decision have
    # different computations. Otherwise require the claim in the producer's DAG.
    related = {}
    selected = None
    fields = {claims.RNA if p["field"] in claims.RNA_COLUMNS else p["field"] for p in premises}
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "baseline.reads.json"
        path.write_bytes(reads)
        selectors = workflow.Selectors(baseline, path)
        for step in order:
            deps, parents = table[step]
            for dep in deps:
                selectors.selectors(dep)
                if dep.get("claim") == args.claim and dep["field"] not in fields:
                    raise ValueError("figure dependency does not match a field of the selected rule")
            binding = bindings[step]
            related[step] = args.claim in binding["claims"] or any(related[p] for p in parents)
            if args.figure in binding["outputs"]:
                labels = binding.get("illustrates")
                if (args.claim in labels if labels else related[step]):
                    selected = binding["outputs"][args.figure]
    if not selected:
        raise ValueError("no declared relationship between the requested figure and rule")
    return {"sha256": selected, "dependencies_sha256": execution.digest(spec)}


def _project(term, reads):
    # Never copy paths, release labels, IDs, values, claim prose or signer names.
    result = {"field": term["field"]}
    if term.get("reason"):
        result["reason"] = term["reason"]
        return result
    for side in SIDES:
        part = term[side]
        choice = reads[side][part["receipt"]]["selection"]
        result[side] = {k: choice[k] for k in ("record_sha256", "versions_sha256")}
        result[side].update({k: part[k] for k in ("pass", "receipt", "context_receipt", "column",
                                                  "table_sha256", "pointer") if k in part})
    return result


def _replay(args, observed, expires):
    if not all((args.baseline, args.current, args.rules, args.claim)):
        raise ValueError("replay requires --baseline, --current, --rules and --claim")
    snaps = {k: Snapshot(getattr(args, k)) for k in SIDES}
    for snap in snaps.values():
        snap.verify()
        spec = json.loads(snap.read("project.json")[1])
        if (snap.contains_sample_data or spec.get("privacy", "open") not in ("open", "offline")
                or any(spec.get(k) for k in ("claims", "spatial"))
                or snap.manifest.get("execution", {}).get("mode") == "private"):
            raise ValueError("public badges reject private, sample-derived and study snapshots")
        action_cache._check_studies(snap, spec)
    spec = claims.read_rules(args.rules.read_bytes())
    selected = [row for row in spec["claims"] if row["id"] == args.claim]
    if len(selected) != 1:
        raise ValueError("select one existing rule")
    graph = spec["format"] == claim_v3.FORMAT
    if any(t["record"].startswith("sha256:") for t in claims.predicates(spec)[args.claim]):
        raise ValueError("public badges reject masked records")
    report = drift.compare_verified(**snaps)
    subset = {"format": spec["format"], "claims": selected}
    if graph:
        plan = claim_v3._plan(spec)
        reach = {selected[0]["root"]}
        for key in reversed(plan):
            if key in reach:
                reach.update(plan[key][1])
        subset["nodes"] = {key: spec["nodes"][key] for key in reach}
    summary, files = claims.evaluate(snaps, report, subset)
    result = json.loads(files["claims.json"])
    if result["redacted"] or result["contains_sample_data"]:
        raise ValueError("cannot issue a public badge for restricted evidence")
    row, = claim_v3.presentation(result) if graph else result["claims"]
    reads = {s: json.loads(files[f"{s}.reads.json"])["reads"] for s in SIDES}
    figure = _figure(args, snaps["baseline"], files["baseline.reads.json"], row["premises"])
    logic = {}
    if graph:
        # Postorder ordinals give verifiers the operators without revealing identifiers.
        program, positions = [], {}
        leaves = {t["node"]: i for i, t in enumerate(row["premises"])}
        for key, (op, children) in claim_v3._plan(subset).items():
            positions[key] = len(program)
            program.append([op, leaves[key]] if op == "predicate" else [op, *[positions[k] for k in children]])
        logic["logic"] = program
    return _render({
        "format": FORMAT, "snapshots": result["snapshots"], **logic,
        "rule_sha256": execution.digest(subset if graph else selected[0]),
        "figure": figure, "evaluation_id": summary["evaluation_id"], "status": row["status"],
        "observed": observed.isoformat(), "expires": expires.isoformat(),
        "premises": [_project(term, reads) for term in row["premises"]],
    })


def _graph_status(program, terms):
    if not isinstance(program, list) or not 1 <= len(program) <= claim_v3.MAX_NODES:
        raise ValueError("invalid badge graph")
    used, leaves, values = set(), set(), []
    for i, step in enumerate(program):
        if (not isinstance(step, list) or len(step) < 2 or step[0] not in ("predicate", "any", "all", "not")
                or any(type(n) is not int or n < 0 for n in step[1:])):
            raise ValueError("invalid badge operation")
        op, *refs = step
        if op == "predicate":
            if len(refs) != 1 or refs[0] >= len(terms) or refs[0] in leaves:
                raise ValueError("invalid badge leaf")
            leaves.update(refs)
            term = terms[refs[0]]
            values.append([term.get(s, {}).get("pass") for s in SIDES])
        else:
            if (op == "not" and len(refs) != 1) or max(refs) >= i or len(set(refs)) != len(refs):
                raise ValueError("invalid badge branch")
            used.update(refs)
            values.append([claim_v3.kleene(op, [values[k][side] for k in refs]) for side in (0, 1)])
    if used != set(range(len(program)-1)) or len(leaves) != len(terms):
        raise ValueError("unreachable badge branch")
    if any("reason" in term for term in terms):
        return "undetermined"
    before, after = values[-1]
    return "baseline_false" if not before else "still_holds" if after else "now_false"


def _validate(data):
    if (not isinstance(data, dict) or set(data) - {"logic"} != {"format", "snapshots", "rule_sha256", "figure",
            "evaluation_id", "observed", "expires", "status", "premises"} or data["format"] != FORMAT
            or not isinstance(data["snapshots"], dict) or set(data["snapshots"]) != set(SIDES)
            or not isinstance(data["premises"], list) or not data["premises"]):
        raise ValueError("invalid badge schema")
    if not _day(data["observed"]) < _day(data["expires"]):
        raise ValueError("invalid badge dates")
    hashes = [data["rule_sha256"], data["evaluation_id"], *data["snapshots"].values()]
    figure = data["figure"]
    if figure is not None:
        if not isinstance(figure, dict) or set(figure) != {"sha256", "dependencies_sha256"}:
            raise ValueError("invalid figure binding")
        hashes.extend(figure.values())
    status = "still_holds"
    for term in data["premises"]:
        if not isinstance(term, dict) or not isinstance(term.get("field"), str):
            raise ValueError("unknown badge evidence field")
        field = term["field"]
        if field not in (*POINTERS, *claims.RNA_COLUMNS, *claims.UNAVAILABLE):
            raise ValueError("unknown badge evidence field")
        if set(term) == {"field", "reason"} and isinstance(term["reason"], str) and term["reason"] in GAPS:
            status = "undetermined"
            continue
        if set(term) != {"field", *SIDES} or field in claims.UNAVAILABLE:
            raise ValueError("invalid badge premise")
        for side in SIDES:
            proof = term[side]
            if not isinstance(proof, dict) or type(proof.get("pass")) is not bool:
                raise ValueError("invalid badge evidence reference")
            keys = {"record_sha256", "versions_sha256", "receipt"}
            if field in claims.RNA_COLUMNS:
                keys.add("table_sha256")
                if set(proof) != keys | {"pass", "column"} or proof["column"] != claims.RNA_COLUMNS[field]:
                    raise ValueError("invalid badge table reference")
            else:
                if field == claims.AF and "context_receipt" in proof:
                    keys.add("context_receipt")
                if (set(proof) != keys | {"pass", "pointer"} or not isinstance(proof["pointer"], str)
                        or not re.fullmatch(POINTERS[field], proof["pointer"])):
                    raise ValueError("invalid badge evidence pointer")
            hashes.extend(proof[key] for key in keys)
            if not proof["pass"] and status not in ("undetermined", "baseline_false"):
                status = "baseline_false" if side == "baseline" else "now_false"
    if "logic" in data:
        status = _graph_status(data["logic"], data["premises"])
    if data["status"] != status or not all(isinstance(h, str) and HASH.fullmatch(h) for h in hashes):
        raise ValueError("badge status or digest disagrees with evidence")


def _render(data):
    _validate(data)
    subject = execution.digest({"baseline": data["snapshots"]["baseline"], "rule": data["rule_sha256"],
                                "figure": data["figure"]})
    label, color = COLORS[data["status"]]
    # Only validated UTC dates, a digest and fixed labels enter markup.
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="380" height="58" viewBox="0 0 380 58" role="img">
<title>One rule {subject[:12]} · {label} as of {data["observed"]} · expires {data["expires"]} UTC</title>
<rect width="380" height="58" rx="8" fill="#14283a"/>
<rect x="7" y="7" width="366" height="25" rx="4" fill="{color}"/>
<g fill="white" font-family="DejaVu Sans,Arial,sans-serif" font-size="13">
<text x="16" y="24" font-weight="bold">One rule · {label}</text>
<text x="364" y="24" text-anchor="end" font-family="monospace">{subject[:10]}</text>
<text x="16" y="49" font-size="12">As of {data["observed"]} · Expires {data["expires"]} UTC</text>
</g></svg>
'''.encode()
    raw = json_bytes({**data, "subject_id": subject, "svg_sha256": digest(svg)})
    if len(raw) > FILES["badge.json"]:
        raise ValueError("badge exceeds size limit")
    return {"badge.json": raw, "badge.svg": svg}


def _write(path, files):
    dest = path.resolve()
    _safe_output(dest)
    if (dest.exists() or path.is_symlink() or advisory_store._root() in (dest, *dest.parents)
            or any((p / "badge.json").is_file() for p in dest.parents)):
        raise ValueError("choose a new output directory outside evidence and feed stores")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "public"
        for name, raw in files.items():
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(raw)
        stage.rename(dest)


def _check(directory, args):
    root = directory.resolve()
    if directory.is_symlink() or {p.name for p in root.iterdir()} != FILES.keys():
        raise ValueError("unexpected badge directory contents")
    files = {}
    for name, limit in FILES.items():
        path = safe_path(root, name)
        if not path.is_file() or path.stat().st_size > limit:
            raise ValueError("invalid badge file")
        files[name] = path.read_bytes()
    raw = files["badge.json"]
    claim_signing.verify("badge", raw, args.identity, attest._external(root, args.allowed_signers), files["badge.sig"])
    data = json.loads(raw)
    if not isinstance(data, dict):
        raise ValueError("invalid badge manifest")
    data.pop("subject_id", None)
    data.pop("svg_sha256", None)
    if any(files[name] != value for name, value in _render(data).items()):
        raise ValueError("badge bytes differ from signed projection")
    return files


def _summary(files, day):
    data = json.loads(files["badge.json"])
    state = ("future" if day < _day(data["observed"]) else
             "expired" if day >= _day(data["expires"]) else data["status"])
    return {**{k: data[k] for k in ("subject_id", "observed", "expires", "status", "figure")},
            ("false_predicates" if "logic" in data else "failed_premises"): [i for i, p in enumerate(data["premises"], 1)
                                if "current" in p and not p["current"]["pass"]],
            "unresolved_premises": [i for i, p in enumerate(data["premises"], 1) if "reason" in p],
            "badge_id": digest(files["badge.json"]), "state": state}


def _subscribe(args, day):
    expected = set(args.subject)
    if not all(HASH.fullmatch(k) for k in expected):
        raise ValueError("pinned subjects require full SHA-256 digests")
    history = {}
    for path in args.directories:
        files = _check(path, args)
        row = _summary(files, day)
        subject = row["subject_id"]
        if expected and subject not in expected:
            raise ValueError("unexpected badge subject")
        revisions = history.setdefault(subject, {})
        if row["observed"] in revisions and revisions[row["observed"]][0] != row:
            raise ValueError("conflicting signed observations on the same day")
        revisions[row["observed"]] = row, files
    entries, assets = [], {}
    for subject in sorted(expected or history):
        revisions = history.get(subject, {})
        observed = max((s for s in revisions if s <= day.isoformat()), default=None)
        if not observed:
            entries.append({"subject_id": subject, "state": "future" if revisions else "missing"})
            continue
        row, files = revisions[observed]
        entries.append(row)
        # Never fall back to an older green badge when the newest has expired.
        if row["state"] != "expired":
            assets.update({subject + "/" + name: value for name, value in files.items()})
    index = {"format": INDEX, "as_of": day.isoformat(), "entries": entries,
             "summary": dict(Counter(row["state"] for row in entries))}
    if args.out:
        _write(args.out, {"index.json": json_bytes(index), **assets})
    return index


def command(argv):
    parser = argparse.ArgumentParser(prog="bm exp badge", description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    build = sub.add_parser("build", allow_abbrev=False)
    build.add_argument("--public", action="store_true", required=True,
                       help="confirm public reference snapshots, rule and optional figure")
    build.add_argument("--key", required=True, type=Path)
    build.add_argument("--observed", required=True, type=_day)
    build.add_argument("--valid-days", default=7, type=int)
    verify = sub.add_parser("verify", allow_abbrev=False)
    verify.add_argument("directory", type=Path)
    verify.add_argument("--expect", help="independent pin of badge.json SHA-256")
    subscribe = sub.add_parser("subscribe", allow_abbrev=False)
    subscribe.add_argument("directories", type=Path, nargs="+")
    subscribe.add_argument("--subject", action="append", default=[], help="expected subject digest, repeatable")
    for action in (build, verify, subscribe):
        action.add_argument("--identity", required=True)
        if action != verify:
            action.add_argument("--out", type=Path, required=action == build)
        if action != subscribe:
            for name in ("baseline", "current", "rules", "claim"):
                action.add_argument("--" + name, type=str if name == "claim" else Path, required=action == build)
            action.add_argument("--dependencies", type=Path)
            action.add_argument("--artifacts-root", type=Path)
            action.add_argument("--figure", help="relative path of a declared output")
        if action != build:
            action.add_argument("--allowed-signers", required=True, type=Path)
            action.add_argument("--as-of", type=_day, default=_today())
    args = parser.parse_args(argv)
    with policy.mount("offline"):
        if args.action == "build":
            if args.observed > _today() or not 1 <= args.valid_days <= (date.max - args.observed).days:
                raise ValueError("expected an observation through today and a positive validity period")
            files = _replay(args, args.observed, args.observed + timedelta(days=args.valid_days))
            key = attest._external(args.out.resolve(), args.key)
            for root in (args.baseline, args.current):
                attest._external(root.resolve(), key)
            files["badge.sig"] = claim_signing.sign("badge", files["badge.json"], args.identity, key)
            _write(args.out, files)
            result = _summary(files, _today())
        elif args.action == "verify":
            files = _check(args.directory, args)
            result = _summary(files, args.as_of)
            if args.expect is not None and args.expect != result["badge_id"]:
                raise ValueError("badge differs from trusted digest")
            replay = any(value is not None for value in (args.baseline, args.current, args.rules,
                         args.claim, args.figure, args.dependencies, args.artifacts_root))
            if replay:
                expected = _replay(args, _day(result["observed"]), _day(result["expires"]))
                if any(files[name] != data for name, data in expected.items()):
                    raise ValueError("badge differs from replay")
            result["replayed"] = replay
        else:
            result = _subscribe(args, args.as_of)
    print(json.dumps(result, indent=2))
    states = result["summary"] if args.action == "subscribe" else [result["state"]]
    return int(any(k in ("expired", "future", "missing") for k in states))
