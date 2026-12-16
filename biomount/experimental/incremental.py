"""Preview flat rules with Rust or propagate graph changes locally. Only full replay issues evidence proofs."""

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import tempfile

from .. import advisory_store, claim_fields, claim_v3, claims, drift, execution, policy
from ..projects import json_bytes
from ..recheck import _atomic, _safe_output
from ..snapshots import Snapshot, digest

FORMAT = "biomount.incremental.v1"
CATEGORIES = tuple(sorted({*claims.CLASSES.values(), "conflicting"}))


def _scalar(field, value):
    if field in claims.RNA_COLUMNS:
        return "r" + repr(float(value) or 0.0)
    if field in (claims.AF, claims.POPMAX):
        # Rust and Python agree that signed zero is a single value.
        return "f" + repr(float(value) or 0.0)
    if field == claims.CLASS:
        value = CATEGORIES.index(value)
    if value >= 2**64:
        raise ValueError("integer outside the native engine range")
    return "i" + str(value)


def _compile(spec):
    """Replace paths, identifiers and class labels with batch-local ordinals."""
    indexes, selectors, rules = {}, [], []
    for claim in spec["claims"]:
        terms = []
        for term in claim["all"]:
            field, op = term["field"], term.get("op", "==")
            key = tuple(sorted((k, v) for k, v in term.items() if k not in ("op", "value")))
            if key not in indexes:
                indexes[key] = len(selectors)
                selectors.append(term)
            # Unsupported criteria always receive a missing observation. The native
            # predicate has no effect until an actual source is implemented.
            targets = term["value"] if op == "in" else [term.get("value", 1)]
            terms.append((indexes[key], op, ",".join(_scalar(field, v) for v in targets)))
        rules.append(terms)
    return selectors, rules


def _observe(snaps, report, selectors):
    """Read each unique observation once. Never reuse a proof across releases."""
    comparison = claims._Comparison(snaps, report)
    required = {side: {} for side in snaps}
    values = []
    for i, term in enumerate(selectors):
        key = f"observation-{i}"
        pair = comparison.observation(term, key)
        if "reason" in pair:
            values.append("?")
            continue
        for side in snaps:
            required[side][key] = claims.receipt_keys(pair[side])
        values.append(_scalar(term["field"], pair["current"]["actual"]))
    for side, reads in comparison.reads.items():
        reads.finish(required[side])
    return values, comparison.private


def _native(binary, rules, initial, patches):
    lines = [FORMAT, *initial, "rules"]
    lines.extend(" ".join(f"{i} {op} {target}" for i, op, target in rule) for rule in rules)
    lines.append("start")
    for changes in patches:
        lines.extend(f"{i} {value}" for i, value in changes.items())
        lines.append("apply")
    lines.append("end")
    raw = ("\n".join(lines) + "\n").encode("ascii")
    try:
        with tempfile.TemporaryDirectory() as tmp:
            result = subprocess.run([binary], cwd=tmp, env={}, input=raw, stdout=subprocess.PIPE,
                                    stderr=subprocess.DEVNULL, timeout=120)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError("unable to run local Rust claim engine") from exc
    if result.returncode:
        raise ValueError("local Rust claim engine rejected the batch")
    try:
        lines = iter(result.stdout.decode("ascii").splitlines())
        baseline = next(lines)
        if len(baseline) != len(rules) or set(baseline) - set("01?"):
            raise ValueError
        batches = []
        for _ in patches:
            count = int(next(lines))
            if not 0 <= count <= len(rules):
                raise ValueError
            changed = {}
            for _ in range(count):
                pos, state = next(lines).split()
                i = int(pos)
                if not 0 <= i < len(rules) or i in changed or state not in ("0", "1", "?"):
                    raise ValueError
                changed[i] = state
            batches.append(changed)
        if next(lines, None) is not None:
            raise ValueError
        return baseline, batches
    except (ValueError, StopIteration) as exc:
        raise ValueError("invalid response from local Rust claim engine") from exc


def _prediction(before, after):
    if "?" in (before, after):
        return None, None, "undetermined"
    status = "baseline_false" if before == "0" else "still_holds" if after == "1" else "now_false"
    return before == "1", after == "1", status


def _check(spec, baseline, current, rules, patch, changed, initial, states):
    """Optional expensive parity check of exact dependency sets and every rule outcome."""
    expected = {i for i, terms in enumerate(rules) if any(k in patch for k, _, _ in terms)}
    if expected != changed.keys():
        raise ValueError("native dependency set differs from full scan")
    snaps = {"baseline": baseline, "current": current}
    summary, files = claims.evaluate(snaps, drift.compare(**snaps), spec)
    rows = json.loads(files["claims.json"])["claims"]
    if len(rows) != len(states) or any(
        _prediction(initial[i], states[i]) != (row["baseline"], row["current"], row["status"])
        for i, row in enumerate(rows)
    ):
        raise ValueError("native results differ from full Python evaluation")
    return summary["evaluation_id"]


def _graph_preview(spec, args):
    """Read every fresh input. Propagate only changed leaves through the shared graph."""
    if args.engine:
        raise ValueError("graph preview uses Python. Omit the flat-rule --engine")
    plan = claim_v3._plan(spec)
    baseline = Snapshot(args.baseline)
    previous, values, results = {}, {}, []
    private = False
    for path in [None, *args.current]:
        current = Snapshot(path) if path else baseline
        snaps = {"baseline": baseline, "current": current}
        comparison = drift.compare(**snaps)
        reader = claim_fields.Comparison(snaps, comparison)
        private |= reader.private
        required = {s: {} for s in snaps}
        changes, dirty = 0, set()
        for key, (op, children) in plan.items():
            if op == "predicate":
                term = spec["nodes"][key]
                fact = reader.observation(term, key)
                gap = bool(fact.get("reason"))
                if not gap:
                    for side in snaps:
                        required[side][key] = claim_v3._receipts(fact[side])
                state = fact.get("reason") if gap else tuple(fact[s]["actual"] for s in snaps)
                if previous.get(key) == state:
                    continue
                previous[key] = state
                changes += 1
                values[key] = ((None, None, True) if gap else
                               (*[claim_fields.truth(term, v) for v in state], False))
            else:
                if dirty.isdisjoint(children):
                    continue
                values[key] = (claim_v3.kleene(op, [values[c][0] for c in children]),
                               claim_v3.kleene(op, [values[c][1] for c in children]),
                               any(values[c][2] for c in children))
            dirty.add(key)
        for side, reads in reader.reads.items():
            reads.finish(required[side])
        if not path:
            continue
        categories, affected = [], []
        for ordinal, rule in enumerate(spec["claims"]):
            before, after, gap = values[rule["root"]]
            status = ("undetermined" if gap else "baseline_false" if not before else
                      "still_holds" if after else "now_false")
            categories.append(status)
            if rule["root"] in dirty:
                affected.append({"id": ordinal, "prediction": status})
        counts = Counter(categories)
        entry = {"snapshot": current.id, "changed_observations": changes, "rechecked": len(affected),
                 "predictions": {k: counts[k] for k in claims.STATUSES}, "affected": affected}
        if args.check_full:
            summary, files = claims.evaluate(snaps, comparison, spec)
            if [r["status"] for r in json.loads(files["claims.json"])["claims"]] != categories:
                raise ValueError("graph preview differs from full replay")
            entry["checked_evaluation_id"] = summary["evaluation_id"]
        results.append(entry)
    # The most restrictive input governs labels across the entire history.
    for entry in results:
        for item in entry["affected"]:
            i = item["id"]
            item["id"] = f"claim-{i+1}" if private else spec["claims"][i]["id"]
    return {"format": FORMAT, "preview_only": True, "redacted": private, "baseline": baseline.id,
            "rules_sha256": execution.digest(spec), "engine": "python-graph",
            "engine_sha256": execution.claim_kernel().software_sha256, "rules": len(spec["claims"]),
            "observations": len(previous), "batches": results}


def _preview(args):
    spec = claims.read_rules(args.rules.read_bytes())
    if spec["format"] == claim_v3.FORMAT:
        return _graph_preview(spec, args)
    if not args.engine:
        raise ValueError("flat preview requires --engine")
    selectors, rules = _compile(spec)
    baseline = Snapshot(args.baseline)
    snaps = {"baseline": baseline, "current": baseline}
    initial, private = _observe(snaps, drift.compare(**snaps), selectors)
    old, patches, snapshots = initial, [], []
    for path in args.current:
        current = Snapshot(path)
        snaps = {"baseline": baseline, "current": current}
        new, sensitive = _observe(snaps, drift.compare(**snaps), selectors)
        private |= sensitive
        patches.append({i: x for i, x in enumerate(new) if x != old[i]})
        snapshots.append(current)
        old = new
    binary = args.engine.resolve(strict=True)
    if not binary.is_file():
        raise ValueError("expected a local Rust claim engine executable")
    engine_sha = digest(binary.read_bytes())
    start, batches = _native(binary, rules, initial, patches)
    if digest(binary.read_bytes()) != engine_sha:
        raise ValueError("native executable changed during evaluation")
    states, counts, results = list(start), Counter(_prediction(s, s)[2] for s in start), []
    for current, changes, changed in zip(snapshots, patches, batches):
        affected = []
        for i, value in changed.items():
            counts[_prediction(start[i], states[i])[2]] -= 1
            states[i] = value
            category = _prediction(start[i], value)[2]
            counts[category] += 1
            name = f"claim-{i + 1}" if private else spec["claims"][i]["id"]
            affected.append({"id": name, "prediction": category})
        entry = {"snapshot": current.id, "changed_observations": len(changes), "rechecked": len(changed),
                 "predictions": {k: counts[k] for k in claims.STATUSES}, "affected": affected}
        if args.check_full:
            entry["checked_evaluation_id"] = _check(spec, baseline, current, rules, changes, changed, start, states)
        results.append(entry)
    return {"format": FORMAT, "preview_only": True, "redacted": private, "baseline": baseline.id,
            "rules_sha256": execution.digest(spec), "engine_sha256": engine_sha, "rules": len(rules),
            "observations": len(selectors), "batches": results}


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount incremental", description=__doc__, allow_abbrev=False)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--current", type=Path, required=True, action="append", help="snapshot, repeat in order")
    parser.add_argument("--rules", type=Path, required=True)
    parser.add_argument("--engine", type=Path, help="trusted local biomount-claim-engine binary for flat rules only")
    parser.add_argument("--check-full", action="store_true", help="compare every result with Python proof replay")
    parser.add_argument("--out", type=Path, help="new private directory for the preview")
    args = parser.parse_args(argv)
    with policy.mount("offline"):
        if args.out:
            out = args.out.resolve()
            _safe_output(out)
            if args.out.is_symlink() or out.exists() or advisory_store._root() in (out, *out.parents):
                raise ValueError("choose a new private output directory outside the public feed store")
        data = _preview(args)
        if args.out:
            out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
                stage = Path(tmp) / "preview"
                stage.mkdir(mode=0o700)
                _atomic(stage / "incremental.json", json_bytes(data))
                stage.rename(out)
    for batch in data["batches"]:
        del batch["affected"]
    print(json.dumps(data, indent=2))
    return 0
