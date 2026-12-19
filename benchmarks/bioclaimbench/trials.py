"""Verify paired model runs against independently reconstructed public task packets."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from math import fsum
from pathlib import Path
import re
from statistics import median

from . import external_trial, local_gguf, v2
from .history import rate

TARGETS = ("GPT", "Claude", "Gemini", "DeepSeek", "Biomni + model", "BioMCP + model")
ARMS = ("raw", "assisted")


def require(ok):
    if not ok:
        raise ValueError("incomplete, duplicate, inconsistent or malformed trial")


def count(value, *, optional=False):
    require(optional and value is None or type(value) is int and 0 <= value < 2**63)


def read_run(path, items, *, projected=None):
    lines = v2.read(path)
    head = next(lines, None)
    require(isinstance(head, dict) and set(head) == {"model", "revision", "config", "arm", "repeat",
                                                    "run_id", "load_ns", "packets_sha256"})
    for k in ("model", "revision", "run_id"):
        require(isinstance(head[k], str) and 1 <= len(head[k]) <= 200 and head[k].isprintable())
    count(head["repeat"])
    count(head["load_ns"], optional=True)
    arm, config = head["arm"], head["config"]
    require(arm in ARMS and isinstance(config, dict) and config.get("runner") in ("local_gguf", "external_trial")
            and isinstance(config.get("engine"), str) and 1 <= len(config["engine"]) <= 200
            and config["engine"].isprintable())
    local = config["runner"] == "local_gguf"
    if local:
        require(re.fullmatch("[a-f0-9]{64}", head["revision"])
                and re.fullmatch("[a-f0-9]{32}", head["run_id"]) and head["load_ns"]
                and config.get("runner_sha256") == local_gguf.file_hash(Path(local_gguf.__file__))
                and type(config.get("qwen3")) is bool and type(config.get("threads")) is int
                and config["threads"] > 0 and set(config) == {"context", "engine", "max_tokens", "qwen3",
                                                               "runner", "runner_sha256", "seed", "temperature", "threads"}
                and all(type(config[k]) is int and config[k] == v for k, v in
                        dict(seed=0, temperature=0, context=2048, max_tokens=80).items()))
    else:
        require(set(config) == {"runner", "runner_sha256", "engine", "adapter_sha256", "timeout"}
                and config["runner_sha256"] == external_trial.file_hash(external_trial.__file__)
                and isinstance(config["adapter_sha256"], str) and re.fullmatch("[a-f0-9]{64}", config["adapter_sha256"])
                and type(config["timeout"]) is int and config["timeout"] > 0 and head["load_ns"] is None)
    if projected is not None:
        require(local and arm == "assisted")
        tasks = projected
    else:
        tasks = [v2.packet(t, arm) for t, _ in items]
    require(head["packets_sha256"] == sha256(b"".join(v2.encoded(t) + b"\n" for t in tasks)).hexdigest())
    records = []
    for task in tasks:
        rec = next(lines, None)
        require(isinstance(rec, dict) and set(rec) == {"packet_sha256", "prompt_sha256", "raw", "input_tokens",
                                                      "output_tokens", "wall_ns", "answer", "error"})
        require(rec["packet_sha256"] == v2.digest(task) and isinstance(rec["answer"], dict)
                and rec["answer"].get("id") == task["id"] and isinstance(rec["raw"], str)
                and isinstance(rec["prompt_sha256"], str) and re.fullmatch("[a-f0-9]{64}", rec["prompt_sha256"]))
        count(rec["wall_ns"])
        require(rec["wall_ns"] > 0)
        for k in ("input_tokens", "output_tokens"):
            count(rec[k], optional=True)
        if local:
            prompt, _, aliases = local_gguf.prepare(task, qwen3=config["qwen3"])
            require(sha256(prompt.encode()).hexdigest() == rec["prompt_sha256"])
            parsed, error = local_gguf.parse(task, aliases, rec["raw"])
            require(v2.encoded(rec["answer"]) == v2.encoded(parsed) and rec["error"] == error
                    and rec["input_tokens"] and rec["output_tokens"] is not None
                    and (not rec["raw"] or rec["output_tokens"] > 0)
                    and rec["output_tokens"] <= config["max_tokens"]
                    and rec["input_tokens"] + rec["output_tokens"] <= config["context"])
        else:
            require(rec["prompt_sha256"] == rec["packet_sha256"])
            if rec["error"] in external_trial.FAILURES:
                require(not rec["raw"] and rec["input_tokens"] is None and rec["output_tokens"] is None)
                parsed = external_trial.abstain(task)
            else:
                parsed, error = external_trial.parse(task, rec["raw"])
                require(rec["error"] == error)
            require(v2.encoded(rec["answer"]) == v2.encoded(parsed))
        records.append(rec)
    sentinel = object()
    require(next(lines, sentinel) is sentinel)
    result = v2.score(items, [r["answer"] for r in records])
    return head, records, result


def _same(rows):
    return all(r["error"] is None for r in rows) and len({
        v2.digest(dict(r["answer"], witness=sorted(r["answer"]["witness"]))) for r in rows}) == 1


def _cost(records, name):
    values = [r[name] for r in records]
    return sum(values) if None not in values else None


def _outcome(row, gold):
    """One category per attempt. Distinguish execution failures from a valid abstention."""
    if row["error"] is not None:
        return "adapter_failure" if row["error"] in external_trial.FAILURES else row["error"]
    answer = row["answer"]
    if answer["verdict"] == "abstain":
        return "abstain"
    if answer["verdict"] != gold["verdict"]:
        return "wrong_verdict"
    evidence = sorted(answer["witness"]) == gold["witness"]
    value = answer["value"] == gold["value"]
    if evidence:
        return "correct" if value else "wrong_value"
    return "wrong_witness" if value else "wrong_witness_and_value"


def _transitions(before, after):
    """Rows identify original outcomes, columns identify outcomes after assistance."""
    require(len(before) == len(after))
    changes = {}
    for old, new in zip(before, after):
        row = changes.setdefault(old, {})
        row[new] = row.get(new, 0) + 1
    return changes


def _breakdown(scores, rows):
    result = {}
    for key in ("witness_only", "value_only", "attempted", "all_contrasts_correct"):
        result[key] = rate(sum(s[key]["n"] for s in scores), sum(s[key]["denominator"] for s in scores))
    result["by_family"] = {
        family: rate(sum(s["family"][family]["grounded"]["n"] for s in scores),
                     sum(s["family"][family]["grounded"]["denominator"] for s in scores))
        for family in scores[0]["family"]
    }
    result["explicit_abstentions"] = sum(r["answer"]["verdict"] == "abstain" and r["error"] is None for r in rows)
    result["failure_counts"] = dict(Counter(r["error"] for r in rows if r["error"] is not None))
    result["usage_coverage"] = rate(sum(None not in (r["input_tokens"], r["output_tokens"]) for r in rows), len(rows))
    result["total_tokens"] = (None if any(None in (r["input_tokens"], r["output_tokens"]) for r in rows)
                              else sum(r["input_tokens"] + r["output_tokens"] for r in rows))
    return result


def _group_sensitivity(pairs):
    """Flip each whole contrast group once, including all repeated responses.

    The tail count describes this fixed panel. A randomized inference would
    additionally require exchangeability of both arms within each group.
    """
    effects = [d for d, _ in pairs if d]
    observed = abs(sum(effects))
    totals = Counter({0: 1})
    for d in effects:
        expanded = Counter()
        for value, n in totals.items():
            expanded[value + d] += n
            expanded[value - d] += n
        totals = expanded
    tail = sum(n for value, n in totals.items() if abs(value) >= observed)
    return dict(improved=sum(d > 0 for d in effects), declined=sum(d < 0 for d in effects),
                tied=len(pairs) - len(effects),
                equal_group_difference=fsum(d / n for d, n in pairs) / len(pairs),
                sign_reversals=dict(at_least_as_extreme=tail, assignments=1 << len(effects)))


def _paired(items, runs, repeats):
    """Pair both arms by item within repetition. Perturb one whole contrast group at a time."""
    groups = {}
    for i, (_, gold) in enumerate(items):
        group = groups.setdefault(gold["group"], [0, 0])
        for repeat in range(repeats):
            raw, assisted = (_correct(runs[a][repeat][1][i]["answer"], gold) for a in ARMS)
            group[0] += int(assisted) - int(raw)
            group[1] += 1
    delta, count = map(sum, zip(*groups.values()))
    sensitivity = [(delta - d) / (count - n) for d, n in groups.values() if count > n]
    return dict(groups=len(groups), tasks=len(items), repeats=repeats, net_correct=delta,
                accuracy_difference=delta / count,
                group_sensitivity=_group_sensitivity(groups.values()),
                leave_one_group_out=[min(sensitivity), max(sensitivity)] if sensitivity else None)


def _completion(step, prompt, limit, context):
    require(isinstance(step, dict) and set(step) == {"prompt_sha256", "raw", "input_tokens", "output_tokens"}
            and isinstance(step["raw"], str) and step["prompt_sha256"] == sha256(prompt.encode()).hexdigest())
    for key in ("input_tokens", "output_tokens"):
        count(step[key])
    require(step["input_tokens"] > 0 and step["output_tokens"] <= limit
            and (not step["raw"] or step["output_tokens"] > 0)
            and step["input_tokens"] + step["output_tokens"] <= context)
    return step["input_tokens"], step["output_tokens"]


def _route(task, row, cfg):
    from . import graph_trial as graph
    require(isinstance(row, dict) and set(row) == {"route", "decision", "response", "answer", "error",
            "packet_sha256", "tool_sha256", "wall_ns", "tool_ns"} and row["packet_sha256"] == v2.digest(task))
    for key in ("wall_ns", "tool_ns"):
        count(row[key])
    require(0 <= row["tool_ns"] < row["wall_ns"])
    text, menu = graph.router(task, cfg["qwen3"])
    n_in, n_out = _completion(row["decision"], text, 2, cfg["context"])
    choice = menu.get(row["decision"]["raw"], "invalid")
    require(row["route"] == choice and bool(row["tool_ns"]) == (choice == "inspect"))
    if choice == "invalid":
        require(row["response"] is None and row["tool_sha256"] is None)
        answer, error = external_trial.abstain(task), "invalid_route"
    else:
        selected, pin = graph.select(task, choice)
        require(pin == row["tool_sha256"])
        prompt, _, keys = local_gguf.prepare(selected, qwen3=cfg["qwen3"])
        x, y = _completion(row["response"], prompt, cfg["max_tokens"], cfg["context"])
        n_in += x
        n_out += y
        answer, error = local_gguf.parse(task, keys, row["response"]["raw"])
    require(row["error"] == error and v2.encoded(row["answer"]) == v2.encoded(answer))
    return dict(row, input_tokens=n_in, output_tokens=n_out, prompt_sha256=row["decision"]["prompt_sha256"])


def _graph_runs(root, reference, items, identifiers, traces):
    """Validate an additional arm. Every item must start from the original raw packet."""
    from . import graph_trial as graph
    expected = reference[0][0]
    require(expected["config"]["runner"] == "local_gguf")
    agent, hashes, version = {}, {}, None
    for path in sorted(Path(root).glob("*.jsonl")):
        rows = v2.read(path)
        head = next(rows, None)
        require(isinstance(head, dict) and head.keys() == expected.keys() and head["arm"] == "routed"
                and all(head[k] == expected[k] for k in ("model", "revision", "packets_sha256")))
        count(head["repeat"])
        count(head["load_ns"])
        repeat, cfg = head["repeat"], head["config"]
        require(head["load_ns"] and isinstance(cfg, dict) and isinstance(cfg.get("langgraph"), str)
                and re.fullmatch(r"\d{1,4}(?:\.\d{1,4}){2}", cfg["langgraph"])
                and (version is None or version == cfg["langgraph"])
                and isinstance(head["run_id"], str) and re.fullmatch("[0-9a-f]{32}", head["run_id"])
                and repeat in reference and repeat not in agent and head["run_id"] not in identifiers)
        version = cfg["langgraph"]
        settings = dict(expected["config"], runner="graph_trial", runner_sha256=local_gguf.file_hash(Path(graph.__file__)),
                        langgraph=version, route_limit=2, sources=graph.sources())
        require(v2.encoded(cfg) == v2.encoded(settings))
        records = [_route(t, next(rows, None), cfg) for t, _ in items]
        sentinel = object()
        trace = v2.digest(records)
        require(next(rows, sentinel) is sentinel and trace not in traces)
        traces.add(trace)
        identifiers.add(head["run_id"])
        agent[repeat] = (head, records, v2.score(items, [r["answer"] for r in records]))
        hashes[path.name] = local_gguf.file_hash(path)
    require(agent.keys() == reference.keys())
    by_repeat = [agent[i][1] for i in range(len(agent))]
    flat = [r for runs in by_repeat for r in runs]
    report = dict(config=agent[0][0]["config"], sha256=hashes, routes=dict(Counter(r["route"] for r in flat)),
                  decision_tokens=sum(r["decision"]["input_tokens"] + r["decision"]["output_tokens"] for r in flat),
                  tool_ns=sum(r["tool_ns"] for r in flat),
                  same_choice=rate(sum(len({r["route"] for r in series}) == 1 and series[0]["route"] != "invalid"
                                       for series in zip(*by_repeat)), len(items)),
                  scope="Optional LangGraph arm. Totals include route selection, live checks and final answers.")
    report["by_route"] = {}
    for route in sorted(report["routes"]):
        pairs = [(row, gold) for batch in by_repeat for row, (_, gold) in zip(batch, items)
                 if row["route"] == route]
        report["by_route"][route] = dict(
            grounded=rate(sum(_correct(r["answer"], g) for r, g in pairs), len(pairs)),
            tokens=sum(r["input_tokens"] + r["output_tokens"] for r, _ in pairs),
            wall_ns=sum(r["wall_ns"] for r, _ in pairs),
        )
    return agent, report


def _compact_runs(root, reference, items, identifiers, traces):
    """Reconstruct the fixed tool branch independently of the model's choices."""
    from . import compact_trial
    root = Path(root)
    tasks = [task for task, _ in items]
    projected = compact_trial.project(tasks)
    expected = compact_trial.manifest(tasks, projected)
    runs, timings, hashes = {}, [], {}
    for rep, (base, _, _) in sorted(reference.items()):
        log, proof = root / f"assisted-{rep}.jsonl", root / f"projection-{rep}.json"
        head, records, score = read_run(log, items, projected=projected)
        trace = v2.digest(records)
        require(head["repeat"] == rep and head["run_id"] not in identifiers and trace not in traces
                and all(v2.encoded(head[k]) == v2.encoded(base[k]) for k in ("config", "model", "revision")))
        for file in (log, proof):
            hashes[file.name] = local_gguf.file_hash(file)
        receipt, = v2.read(proof)
        require(isinstance(receipt, dict))
        duration = receipt.get("projection_ns")
        count(duration)
        require(duration > 0 and v2.encoded(receipt) == v2.encoded(dict(
            expected, repeat=rep, projection_ns=duration, trace_sha256=hashes[log.name])))
        identifiers.add(head["run_id"])
        traces.add(trace)
        runs[rep] = head, records, score
        timings.append(duration)
    require(set(hashes) == {p.name for p in root.glob("*.json*")})
    return runs, dict(expected, sha256=hashes, projection_ns=timings,
                      scope="Separate fixed intervention. Add projection time to answer time. No menu or model choice.")


def compare(root, seed=v2.DEFAULT_SEED, *, graph=None, challenge=False, compact=None):
    items = v2.method_items(seed, challenge=challenge)
    runs = {k: {} for k in ARMS}
    identifiers, traces, binding, artifacts = set(), set(), None, {}
    for path in sorted(Path(root).glob("*.jsonl")):
        head, records, score = read_run(path, items)
        arm, repeat = head["arm"], head["repeat"]
        catalog = {k: head[k] for k in ("model", "revision", "config")}
        trace = v2.digest(records)
        require((binding is None or v2.encoded(binding) == v2.encoded(catalog))
                and head["run_id"] not in identifiers and repeat not in runs[arm] and trace not in traces)
        binding = catalog
        identifiers.add(head["run_id"])
        traces.add(trace)
        runs[arm][repeat] = (head, records, score)
        artifacts[path.name] = local_gguf.file_hash(path)
    n = len(runs["raw"])
    require(n >= 2 and all(arm.keys() == set(range(n)) for arm in runs.values()))
    result = dict(binding, repeats=n, seed=seed, tasks=len(items), sha256=artifacts,
                  scope="Paired method tasks. Tokens and timings reported by the runner. No attestation.")
    if binding["config"]["runner"] == "external_trial":
        batches = {arm: [v2.packet(task, arm) for task, _ in items] for arm in ARMS}
        result["plan_sha256"] = external_trial.plan(**binding, batches=batches, repeats=n)["plan_sha256"]
    if challenge:
        result["suite"] = "challenge"
    if graph is not None:
        runs["routed"], result["routing"] = _graph_runs(graph, runs["raw"], items, identifiers, traces)
        for other in ARMS:
            result["routing"]["vs_" + other] = _paired(items, {"raw": runs[other], "assisted": runs["routed"]}, n)
    if compact is not None:
        runs["compact"], result["projection"] = _compact_runs(compact, runs["raw"], items, identifiers, traces)
        for other in runs:
            if other != "compact":
                result["projection"]["vs_" + other] = _paired(items, {"raw": runs[other], "assisted": runs["compact"]}, n)
    first, outcomes = {}, {}
    for arm, all_runs in runs.items():
        rows = [all_runs[i][1] for i in range(n)]
        by_task = list(zip(*rows))
        require(all(len({r["prompt_sha256"] for r in group}) == 1 for group in by_task))
        flat = [record for batch in rows for record in batch]
        first[arm] = [r["answer"] for r in rows[0]]
        scores = [all_runs[i][2] for i in range(n)]
        full = sum(s["grounded"]["n"] for s in scores)
        agree = [_same(group) for group in by_task]
        outcomes[arm] = [_outcome(record, gold) for batch in rows for record, (_, gold) in zip(batch, items)]
        require(len(outcomes[arm]) == len(flat) and outcomes[arm].count("correct") == full)
        result[arm] = {
            **_breakdown(scores, flat),
            "outcomes": dict(Counter(outcomes[arm])),
            "first": scores[0], "per_repeat": [s["grounded"] for s in scores],
            "grounded": rate(full, len(flat)),
            "verdict_only": rate(sum(s["verdict_only"]["n"] for s in scores), len(flat)),
            "reproducible": rate(sum(agree), len(items)),
            "reproducibly_correct": rate(sum(ok and _correct(a, gold)
                                              for ok, a, (_, gold) in zip(agree, first[arm], items)), len(items)),
            "errors": sum(r["error"] is not None for r in flat),
            "abstentions": sum(r["answer"]["verdict"] == "abstain" for r in flat),
            "input_tokens": _cost(flat, "input_tokens"), "output_tokens": _cost(flat, "output_tokens"),
            "load_ns": [all_runs[i][0]["load_ns"] for i in range(n)], "wall_ns": _cost(flat, "wall_ns"),
            "median_task_ns": median(r["wall_ns"] for r in flat),
        }
    require(all(a["prompt_sha256"] != b["prompt_sha256"]
                for a, b in zip(runs["raw"][0][1], runs["assisted"][0][1])))
    pairs = [(_correct(a, gold), _correct(b, gold)) for a, b, (_, gold) in zip(first["raw"], first["assisted"], items)]
    result["paired_first"] = dict(both_correct=pairs.count((True, True)), gained=pairs.count((False, True)),
                                  lost=pairs.count((True, False)), both_wrong=pairs.count((False, False)))
    result["paired_repeats"] = _paired(items, runs, n)
    result["paired_outcomes"] = _transitions(outcomes["raw"], outcomes["assisted"])
    if graph is not None:
        result["routing"]["paired_outcomes"] = {
            k: _transitions(outcomes[k], outcomes["routed"]) for k in ARMS
        }
    if compact is not None:
        result["projection"]["paired_outcomes"] = {
            k: _transitions(outcomes[k], outcomes["compact"]) for k in outcomes if k != "compact"
        }
    return result


def _correct(item, gold):
    return all(item[k] == gold[k] for k in ("verdict", "value")) and sorted(item["witness"]) == gold["witness"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directories", nargs="+", type=Path)
    p.add_argument("--seed", type=int, default=v2.DEFAULT_SEED)
    p.add_argument("--challenge", action="store_true", help="grade the separate transfer cases")
    p.add_argument("--graph", type=Path, help="routed arm for one local paired run")
    p.add_argument("--compact", type=Path, help="fixed inspection follow-up for one local paired run")
    a = p.parse_args()
    if (a.graph is not None or a.compact is not None) and len(a.directories) != 1:
        p.error("pair an additional arm with one baseline model")
    try:
        results = [compare(d, a.seed, graph=a.graph, challenge=a.challenge, compact=a.compact) for d in a.directories]
        require(len({v2.digest([r["model"], r["revision"], r["config"]]) for r in results}) == len(results))
    except (KeyError, TypeError, ValueError, OSError) as exc:
        p.error(str(exc))
    print(json.dumps(results, sort_keys=True, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
