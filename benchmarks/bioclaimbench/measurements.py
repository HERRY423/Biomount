"""Regrade archived local CPU traces. No inference engine, weights or network required."""

import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import tempfile
import zipfile

from . import trials

ARCHIVE = Path(__file__).with_name("cpu-traces.zip")
ARCHIVE_SHA256 = "30d34d6d1b2d771777640452fc8530b181436fbe8f768ae471da947013c669eb"
MANE_TRACE_SHA256 = "001203650ae52d056f959fedcc1c568b2cb3b2a063c9472ff69dc8aa4809f94c"
ORDER_TRACE_SHA256 = "02b2a911d6ae0a28fb5ec5b3a1817c7eaf912d8344409f29bce8fe45814f4269"
TRANSFER_PLAN_SHA256 = "a764693bc63e528f720b88371cece54175bc3f119128bc86d0df34bc254f443c"
COMPACT_PLAN_SHA256 = "7ea2adc2be13f2807cab7d3e9ae415db0e280ba66e52fd96df00d2f5df245e51"
MODELS = ("SmolLM2-135M-Instruct", "SmolLM2-360M-Instruct", "Qwen2-0.5B-Instruct",
          "Qwen2.5-0.5B-Instruct", "Qwen3-0.6B", "Qwen3-4B-Instruct-2507")


def regrade(*, challenge=False):
    """Only fixed names and the byte-pinned archive are allowed. No code runs from it."""
    raw = ARCHIVE.read_bytes()
    trials.require(sha256(raw).hexdigest() == ARCHIVE_SHA256)
    reports = []
    with zipfile.ZipFile(BytesIO(raw)) as z, tempfile.TemporaryDirectory() as scratch:
        env = json.loads(z.read("environment.json"))
        manifest = env["files"]
        trials.require(len(z.namelist()) == len(manifest)+1 == 44
                       and set(z.namelist()) == set(manifest) | {"environment.json"})
        for key, value in manifest.items():
            trials.require(sha256(z.read(key)).hexdigest() == value)
        pins = json.loads(z.read("weights.json"))
        trials.require(set(pins) == set(MODELS))
        prefix = "transfer/" if challenge else ""
        seed = env["second_suite_seed" if challenge else "seed_for_items"]
        trials.require(manifest["transfer/trial-plan.json"] == TRANSFER_PLAN_SHA256)
        trials.require(manifest["compact/plan.json"] == COMPACT_PLAN_SHA256)
        plan = json.loads(z.read("transfer/trial-plan.json"))
        follow_up = json.loads(z.read("compact/plan.json"))
        label = "alternate" if challenge else "primary"
        trials.require(follow_up["question_seeds"][int(challenge)] == seed
                       and follow_up["model"] == MODELS[-1] and follow_up["model_sha256"] == pins[MODELS[-1]]["sha256"]
                       and all(manifest["routed/"+k] == v for k, v in follow_up["original_route_sha256"].items()))
        if challenge:
            trials.require(plan["seed"] == seed and plan["model"] == MODELS[-1]
                           and plan["model_sha256"] == pins[MODELS[-1]]["sha256"])
            for name in ("challenge.py", "challenge.json", "challenge_sources.json", "challenge_sources.py"):
                trials.require(sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                               == plan["generator_sha256"][name])
        for model in MODELS[-1:] if challenge else MODELS:
            paired = Path(scratch) / model
            routed = Path(scratch) / "routed" if model == MODELS[-1] else None
            arms = (*trials.ARMS, "routed") if routed else trials.ARMS
            for arm in arms:
                directory = routed if arm == "routed" else paired
                directory.mkdir(exist_ok=True)
                for rep in range(2):
                    name = f"{arm}-{rep}.jsonl"
                    content = z.read(f"{prefix}{directory.name}/{name}")
                    header = json.loads(content.splitlines()[0])
                    trials.require(header["arm"] == arm and header["repeat"] == rep)
                    if challenge and arm != "routed":
                        trials.require(header["packets_sha256"] == plan["packet_sha256"][arm+".jsonl"])
                    (directory / name).write_bytes(content)
            compact = None
            if routed:
                compact = Path(scratch) / "compact"
                compact.mkdir()
                for name in ("projection-0.json", "projection-1.json", "assisted-0.jsonl", "assisted-1.jsonl"):
                    (compact / name).write_bytes(z.read(f"compact/{label}/{name}"))
            result = trials.compare(paired, seed, graph=routed, challenge=challenge, compact=compact)
            trials.require(result["model"] == model and result["revision"] == pins[model]["sha256"])
            if compact:
                trials.require(all(result["projection"][k] == v for k, v in follow_up[label].items())
                               and all(result["config"][k] == follow_up[k] for k in ("seed", "temperature"))
                               and result["config"]["threads"] == follow_up["cpu_threads"])
            if challenge:
                cfg = result["routing"]["config"]
                trials.require(cfg["runner_sha256"] == plan["graph_sha256"] and cfg["sources"] == plan["sources"]
                               and cfg["threads"] == plan["cpu_threads"] and cfg["temperature"] == plan["temperature"]
                               and result["tasks"] == plan["questions"] and result["repeats"] == 2
                               and len(result["routed"]["by_family"]) == plan["topics"]
                               and result["paired_repeats"]["groups"] == plan["contrasts"])
            reports.append(result)
    return reports


def action_errors(react, name, arm):
    """Post hoc diagnostics for the already graded records. A block differs from a hold."""
    _, queries, _ = react.packets()
    matrix = {k: Counter() for k in ("review", "hold", "block")}
    ordinals = {"1": Counter(), "2": Counter()}
    for i in range(2):
        path = react.HERE / "traces" / f"{name}-{i}.jsonl"
        for line in path.read_bytes().splitlines()[1:]:
            record = json.loads(line)
            position, action = react.baseline(queries[record["key"]])
            predicted, response = json.loads(record["answer"])
            matrix[action][response] += 1
            ordinals[str(position)][str(predicted)] += 1
    trials.require(sum(sum(c.values()) for c in matrix.values()) == arm["n"]
                   and sum(c[k] for k, c in matrix.items()) == arm["action"]
                   and sum(c[k] for k, c in ordinals.items()) == arm["ordinal"]
                   and matrix["hold"]["review"] + matrix["block"]["review"] == arm["false_clearance"])
    return {"expected_action_to_answer": matrix, "expected_position_to_answer": ordinals}


def overview():
    """Recompute each study with its own judge. Keep the units and denominators separate."""
    from . import agent_studies, article_order
    from .studies.biomni import score as react
    from .studies.mane import score as mane

    rows = []

    def add(study, arm, result, n, correct, agree, both, model=MODELS[-1]):
        trials.require(n > 0 and n % 2 == 0 and 0 <= agree <= n // 2
                       and 0 <= 2 * both <= correct <= n)
        rows.append(dict(study=study, model=model, arm=arm, attempts=n, correct=correct,
                         questions=n // 2, agree=agree, correct_twice=both,
                         input_tokens=result["input_tokens"], output_tokens=result["output_tokens"],
                         wall_ns=result["wall_ns"]))

    for challenge in (False, True):
        for r in regrade(challenge=challenge):
            for name in ("raw", "assisted", "routed", "compact"):
                if name in r:
                    arm = r[name]
                    add("Transfer" if challenge else "Methods", name, arm, arm["grounded"]["denominator"],
                        arm["grounded"]["n"], arm["reproducible"]["n"], arm["reproducibly_correct"]["n"],
                        r["model"])
    reports = agent_studies.regrade()
    for name in ("bulk", "select"):
        arm = reports["agent"]["arms"][name]
        add("SDK", name, arm, arm["attempts"], arm["correct"], arm["repeat_agreement"], arm["repeat_correct"])
    trials.require(sha256((article_order.HERE / "traces.zip").read_bytes()).hexdigest() == ORDER_TRACE_SHA256)
    for study, evidence in (("BioMCP", reports["link-agent"]), ("BioMCP reversed", article_order.execute())):
        for name in article_order.ARMS:
            arm = evidence["model"]["arms"][name]
            add(study, name, arm, arm["questions"], arm.get("both_verified", 0),
                arm["repeat_agreement"], arm["repeat_verified_both"])
    report = react.grade(react.HERE / "traces")
    trials.require(report == json.loads((react.HERE / "score.json").read_bytes()))
    for name in react.ARMS:
        arm = report["arms"][name]
        add("Biomni", name, arm, arm["n"], arm["correct"], arm["repeat_agreement"], arm["repeat_correct"])
        rows[-1]["post_hoc"] = action_errors(react, name, arm)
    trials.require(sha256((mane.HERE / "traces.zip").read_bytes()).hexdigest() == MANE_TRACE_SHA256)
    for name, arm in mane.regrade()["arms"].items():
        add("MANE", name, arm, arm["n"], arm["correct"], arm["repeat_agreement"], arm["repeat_correct"])
    return rows


def render(rows):
    """Markdown rows used in the results page. Timing follows each study's declared scope."""
    yield "| Study | Model | Arm | Correct | Input | Output | Seconds | Agree | Correct twice |"
    yield "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |"
    for r in rows:
        yield (f"| {r['study']} | {r['model']} | {r['arm']} | {r['correct']}/{r['attempts']} | "
               f"{r['input_tokens']:,} | {r['output_tokens']:,} | {r['wall_ns']/1e9:,.1f} | "
               f"{r['agree']}/{r['questions']} | {r['correct_twice']}/{r['questions']} |")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--json", action="store_true", help="include family results, costs, failures and matched differences")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--challenge", action="store_true", help="regrade the separate 4B transfer experiment")
    mode.add_argument("--overview", action="store_true", help="regrade every study in separate rows")
    args = p.parse_args()
    if args.overview:
        rows = overview()
        print(json.dumps(rows, allow_nan=False, indent=2) if args.json else "\n".join(render(rows)))
        return
    reports = regrade(challenge=args.challenge)
    if args.json:
        print(json.dumps(reports, allow_nan=False, sort_keys=True, indent=2))
        return
    suite = "transfer" if args.challenge else "original"
    print(f"Local CPU, 50 {suite} questions twice. Correct = verdict + rows + number. Timing excludes model load.")
    print("model\tarm\tcorrect/100\tall_contrasts/34\ttokens\tseconds\tagree/50\trepeated_correct/50\terrors")
    for report in reports:
        for arm in ("raw", "assisted", "routed", "compact"):
            if arm in report:
                m = report[arm]
                print(report["model"], arm, m["grounded"]["n"], m["all_contrasts_correct"]["n"], m["total_tokens"],
                      round(m["wall_ns"] / 1e9, 1), m["reproducible"]["n"], m["reproducibly_correct"]["n"],
                      m["errors"], sep="\t")


if __name__ == "__main__":
    main()
