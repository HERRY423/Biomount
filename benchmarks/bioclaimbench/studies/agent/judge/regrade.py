"""Check SDK and MCP evidence against frozen inputs. Standard library only."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
SOLVER = BASE / "solver"
PLAN = "44b42cef34684b8533f1a9d73e3515b30be108a9917041f292863691d8513900"


def check(valid, reason):
    if not valid:
        raise ValueError(reason)


def verify(file, expected):
    check(sha256(file.read_bytes()).hexdigest() == expected, "changed " + file.name)


def canonical(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def digest(obj):
    return sha256(canonical(obj).encode()).hexdigest()


def positive(value):
    return type(value) is int and value > 0


def reference():
    plan = json.loads((BASE / "plan.json").read_bytes())
    check(plan["sha256"] == digest(plan["plan"]) == PLAN, "different protocol")
    spec = plan["plan"]
    for name, d in spec["runner"].items():
        verify(SOLVER / name, d)
    for name, d in spec["data"].items():
        verify(SOLVER / "panel" / name, d)
    verify(HERE / "keys.json", "55ce462fb2e52d8f420010902bac092d9bb8e6c65cb3d7fe70e518af54728d30")
    verify(HERE / "screen-summaries.json", "fa8aaea2c2daa0b567658aaacbd8916792cbbfb8bed0fa1103bb26fd415bb41f")
    sys.path.insert(0, str(SOLVER))
    import prompts as p

    check(Path(p.__file__).resolve() == SOLVER / "prompts.py", "wrong prompt module")
    data = json.loads((HERE / "screen-summaries.json").read_bytes())
    cases = [json.loads(line) for line in (SOLVER / "cases.jsonl").read_bytes().splitlines()]
    key = json.loads((HERE / "keys.json").read_bytes())
    check(
        len(cases) == spec["tasks"] == len(key) == 20 and {q["id"] for q in cases} == key.keys(),
        "incomplete questions",
    )
    check(sum(v is None for v in key.values()) == 4 and set(data) == set(p.NAMES), "wrong evidence count")
    screens = {n: p.subset(x) for n, x in data.items()}
    for name, answer in key.items():
        if answer is None:
            continue
        report, path, value = answer
        measured = screens[report]
        for field in path.split("."):
            measured = measured[field]
        check(canonical(value) == canonical(measured), "key not supported by report for " + name)
    smoke = json.loads((BASE / "smoke.json").read_bytes())
    check(
        smoke["model_calls"] == 0
        and smoke["overrides_denied"] == 3
        and smoke["view"] == screens
        and smoke["plan"] == spec,
        "different mount control",
    )
    return p, cases, key, data


def result(raw, gold, names):
    try:
        parsed = json.loads(raw, parse_constant=lambda s: int(s))
    except ValueError:
        return "invalid"
    if parsed is None:
        return "correct_withheld" if gold is None else "abstain"
    if type(parsed) is not list or len(parsed) != 3 or not all(type(x) is str for x in parsed[:2]):
        return "invalid"
    if gold is None:
        return "unsupported"
    if parsed[0] not in names or parsed[0] != gold[0]:
        return "wrong_source"
    if parsed[1] != gold[1]:
        return "wrong_field"
    if canonical(parsed[2]) != canonical(gold[2]):
        return "wrong_value"
    return "correct_field"


def grade(directory):
    p, cases, key, data = reference()
    scores = {}
    outcomes = {}
    answers = {}
    traces = {}
    common = set()
    for arm in ("bulk", "select"):
        stats = Counter()
        categories = Counter()
        totals = []
        decisions = Counter()
        answers[arm] = []
        outcomes[arm] = []
        loads = []
        for repeat in (0, 1):
            trace = directory / f"{arm}-{repeat}.jsonl"
            traces[trace.name] = p.file_hash(trace)
            head, *rows = [json.loads(r) for r in trace.read_bytes().splitlines()]
            check(
                head["plan_sha256"] == PLAN
                and head["server"] == "0.4.1"
                and head["arm"] == arm
                and head["repeat"] == repeat
                and len(rows) == len(cases),
                "unexpected run",
            )
            check(positive(head["load_ns"]) and positive(head["startup_ns"]), "missing startup")
            loads.append(head["load_ns"])
            common.add(head["startup_ns"])
            for q, row in zip(cases, rows):
                check(row["id"] == q["id"], "omitted or shuffled question")
                gold = key[q["id"]]
                steps = row["steps"]
                check(len(steps) == (1 if arm == "bulk" else 2), "unexpected model run count")
                if arm == "select":
                    chosen = json.loads(steps[0]["raw"])
                    check(chosen in p.NAMES, "foreign tool call")
                    names = [chosen]
                    decisions[chosen] += 1
                    if gold:
                        stats["correct_selection"] += int(chosen == gold[0])
                        stats["eligible_selections"] += 1
                else:
                    names = list(p.NAMES)
                read = row["read"]
                response = {"results": [data[n] for n in names]}
                shown = {n: p.subset(data[n]) for n in names}
                check(
                    read["names"] == names
                    and read["visible_sha256"] == digest(shown)
                    and read["structured_sha256"] == digest(response)
                    and read["structured_bytes"] == len(canonical(response).encode()),
                    "MCP result mismatch",
                )
                check(
                    positive(read["wall_ns"])
                    and positive(row["wall_ns"])
                    and read["wall_ns"] + sum(t["wall_ns"] for t in steps) <= row["wall_ns"],
                    "inconsistent timing",
                )
                for idx, step in enumerate(steps):
                    route = idx + 1 != len(steps)
                    prompt = p.chat(q["question"], None if route else shown)
                    check(
                        step["route"] is route and step["prompt_sha256"] == sha256(prompt.encode()).hexdigest(),
                        "different prompt",
                    )
                    n, m = step["input_tokens"], step["output_tokens"]
                    check(
                        positive(step["wall_ns"])
                        and positive(n)
                        and 0 < m <= p.CFG["max_tokens"]
                        and positive(m)
                        and n + p.CFG["max_tokens"] <= p.CFG["context"],
                        "invalid usage",
                    )
                    stats.update(input_tokens=n, output_tokens=m, total_tokens=n + m, model_calls=1)
                    if route:
                        stats["route_tokens"] += n + m
                stats.update(
                    mcp_structured_bytes=read["structured_bytes"],
                    mcp_calls=1,
                    mcp_ns=read["wall_ns"],
                    wall_ns=row["wall_ns"],
                )
                totals.append(row["wall_ns"])
                raw = steps[-1]["raw"]
                verdict = result(raw, gold, names)
                categories[verdict] += 1
                outcomes[arm].append(verdict.startswith("correct_"))
                answers[arm].append(canonical(json.loads(raw)) if verdict != "invalid" else None)
        valid = outcomes[arm]
        parsed = answers[arm]
        scores[arm] = dict(
            stats,
            outcomes=categories,
            attempts=len(valid),
            correct=sum(valid),
            exact_fields=categories["correct_field"],
            fields_requested=32,
            withheld=8,
            repeat_agreement=sum(a == b and a is not None for a, b in zip(parsed[:20], parsed[20:])),
            repeat_correct=sum(a and b for a, b in zip(valid[:20], valid[20:])),
            median_task_ns=median(totals),
            load_ns=loads,
            selections=decisions,
        )
    check(len(common) == 1 and len(set(traces.values())) == 4, "wrong process count or copied traces")
    pairs = list(zip(outcomes["bulk"], outcomes["select"]))
    return dict(
        plan_sha256=PLAN,
        mount_ns=common.pop(),
        trace_sha256=traces,
        arms=scores,
        paired=dict(
            both=pairs.count((True, True)),
            neither=pairs.count((False, False)),
            gained=pairs.count((False, True)),
            lost=pairs.count((True, False)),
        ),
        scope="Local SDK on fixed screen summaries. Repeated questions, no frontier service or independent users.",
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("trace_dir", type=Path)
    a = arg.parse_args()
    print(json.dumps(grade(a.trace_dir), indent=2, sort_keys=True))
