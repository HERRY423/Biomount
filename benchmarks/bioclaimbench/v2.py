"""BioClaimBench 2.0. Export inputs separately from the code and the answer key."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from biomount.predicate_core import _decode
from . import history, method_cases
from .history import rate

DEFAULT_SEED = 4025


def method_items(seed, *, challenge=False):
    if challenge:
        from . import challenge as transfer
        return transfer.cases(seed)
    return method_cases.cases(seed)


def encoded(obj):
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False, sort_keys=True).encode()


def digest(obj):
    return sha256(encoded(obj)).hexdigest()


def read(path):
    with Path(path).open("rb") as stream:
        while True:
            line = stream.readline(1 << 20)
            if not line:
                break
            if len(line) >= 1 << 20:
                raise ValueError("oversize response")
            yield _decode(line)


def packet(task, arm):
    if arm == "raw":
        return task
    if arm != "assisted":
        raise ValueError("unknown trial arm")
    from .kernel_control import inspect
    return dict(task, kernel=inspect(task))


def export(items, dest, arm):
    with dest.open("xb") as out:
        for task, _ in items:
            out.write(encoded(packet(task, arm)) + b"\n")


def score(items, calls):
    lookup = {task["id"]: (task, key) for task, key in items}
    if not lookup or len(items) != len(lookup):
        raise ValueError("expected unique cases")
    counts, correct, verdict, contrasts = Counter(), Counter(), Counter(), defaultdict(list)
    witness, numeric, attempted = 0, 0, 0
    seen = set()
    for call in calls:
        if (not isinstance(call, dict) or set(call) != {"id", "verdict", "value", "witness"}
                or not isinstance(call["id"], str) or call["id"] not in lookup or call["id"] in seen
                or not isinstance(call["verdict"], str) or not call["verdict"]
                or type(call["value"]) is not int or not isinstance(call["witness"], list)
                or any(not isinstance(x, str) for x in call["witness"])):
            raise ValueError("unknown, duplicate or malformed method answer")
        q = call["id"]
        seen.add(q)
        task, gold = lookup[q]
        w = call["witness"]
        if len(set(w)) != len(w) or not set(w) <= {r["row"] for r in task["rows"]}:
            raise ValueError("duplicate or foreign witness")
        if call["verdict"] == "abstain" and (w or call["value"]):
            raise ValueError("abstain with [] and 0")
        label_ok = call["verdict"] == gold["verdict"]
        # Empty evidence and zero are valid answers on some tasks.
        # Never reward an abstention for coinciding with those values.
        submitted = call["verdict"] != "abstain"
        witness_ok = submitted and sorted(w) == gold["witness"]
        value_ok = submitted and call["value"] == gold["value"]
        attempted += submitted
        witness += witness_ok
        numeric += value_ok
        exact = label_ok and witness_ok and value_ok
        family = task["family"]
        counts[family] += 1
        verdict[family] += label_ok
        correct[family] += exact
        contrasts[gold["group"]].append(exact)
    if seen != lookup.keys():
        raise ValueError("one method answer per query required")
    return {"grounded": rate(sum(correct.values()), len(items)),
            "witness_only": rate(witness, len(items)), "value_only": rate(numeric, len(items)),
            "attempted": rate(attempted, len(items)),
            "verdict_only": rate(sum(verdict.values()), len(items)),
            "all_contrasts_correct": rate(sum(map(all, contrasts.values())), len(contrasts)),
            "family": {k: {"grounded": rate(correct[k], n), "verdict_only": rate(verdict[k], n)}
                       for k, n in sorted(counts.items())}}


def controls(items):
    from biomount import radar_records
    from .kernel_control import decide
    from .shortcut import decide as shortcut
    answers = history.truth()
    kernel, naive = [], []
    for row in answers.values():
        # Give both comparisons the same correct source links to isolate the change rule.
        current = {k: v for k, v in row.items() if k not in ("legacy", "transition")}
        kernel.append(dict(current, transition=radar_records.clinical_change(row["old"], row["new"])))
        naive.append(dict(current, transition={"stable": "stable", "conflicted": "new_conflict",
                                               "undetermined": "comparison_missing", "changed": "tier_shift"
                                               }[row["legacy"]]))
    reports = [decide(task) for task, _ in items]
    # Negative control with perfect verdicts but missing all supporting witnesses.
    labels = [dict(r, witness=[], value=0) for r in reports]
    return {"scope": "Software controls. History controls share reference joins. No model calls.",
            "vcf_screen": history.screen(),
            "history_text_rule": history.score(answers, naive),
            "history_kernel": history.score(answers, kernel),
            "method_shortcut": score(items, [shortcut(t) for t, _ in items]),
            "method_kernel": score(items, reports), "method_without_support": score(items, labels)}


def transfer_test(seed, repetitions=100):
    """Probe fixed-template reuse across adjacent seeds. Report attempts as well as successes."""
    from .challenge import cases, reuse
    from .kernel_control import decide
    from .shortcut import decide as shortcut

    def measure(items, calls):
        result = score(items, calls)
        return [result[k]["n"] for k in ("attempted", "grounded", "all_contrasts_correct")]

    def transfer(train, items):
        return measure(items, reuse(train, (t for t, _ in items)))

    train = method_cases.cases(seed)
    train_new = cases(seed)
    rows = []
    for i in range(seed+1, seed+repetitions+1):
        public, fresh = method_cases.cases(i), cases(i)
        rows.append(dict(seed=i, copy_original=transfer(train, public), copy_to_new=transfer(train, fresh),
                         copy_within_new=transfer(train_new, fresh),
                         rules=measure(fresh, (shortcut(t) for t, _ in fresh)),
                         kernel=measure(fresh, (decide(t) for t, _ in fresh))))
    return dict(train_seed=seed, columns=["attempted", "joint_correct", "all_contrasts_correct"], observations=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("audit", "export", "score", "controls", "transfer"))
    p.add_argument("path", nargs="?", type=Path)
    p.add_argument("--track", choices=("history", "method"), default="method")
    p.add_argument("--seed", type=int, default=DEFAULT_SEED)
    p.add_argument("--challenge", action="store_true", help="use separate method transfer cases")
    p.add_argument("--assisted", action="store_true", help="include kernel observations in method packets")
    args = p.parse_args()
    if (args.action in ("export", "score")) != bool(args.path):
        p.error("a path is required only for export or score")
    if args.assisted and (args.action != "export" or args.track != "method"):
        p.error("--assisted is only for method export")
    if args.challenge and (args.track != "method" or args.action in ("audit", "transfer")):
        p.error("--challenge applies to method controls, exports and scoring")
    if args.track == "history" and args.action == "transfer":
        p.error("the transfer comparison requires methods")
    try:
        if args.action == "audit":
            result = history.audit(history.truth())
        elif args.action == "transfer":
            result = transfer_test(args.seed)
        elif args.action == "controls":
            result = controls(method_items(args.seed, challenge=args.challenge))
            result.update(suite="challenge" if args.challenge else "public", seed=args.seed)
        elif args.track == "history":
            if args.action == "export":
                return history.export(args.path)
            result = history.score(history.truth(), read(args.path))
        else:
            items = method_items(args.seed, challenge=args.challenge)
            if args.action == "export":
                return export(items, args.path, "assisted" if args.assisted else "raw")
            result = score(items, read(args.path))
    except (ValueError, OSError, TypeError) as exc:
        p.error(str(exc))
    print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
