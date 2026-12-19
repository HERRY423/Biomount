"""Optional LangGraph comparison. Copy with local_gguf.py and kernel_observations.py.

The graph starts from the raw packet. Only the model selects whether to read the
original rows or invoke the fixed, local observation tool. No executable model
output, answer key, judge, credentials, network or model-written tool arguments.
"""

import argparse
from contextlib import closing
from hashlib import sha256
import importlib.metadata
import json
import os
from pathlib import Path
import time
from typing import TypedDict
from uuid import uuid4

if __package__:
    from . import kernel_observations as tool, local_gguf as base
else:
    import kernel_observations as tool
    import local_gguf as base


def pin(text):
    return sha256(text.encode()).hexdigest()


def sources():
    modules = [base, tool, tool.advisory_audit, tool.belnap, tool.methodology, tool.observatory_sources,
               tool.svi_adapter]
    return {Path(m.__file__).name: base.file_hash(Path(m.__file__)) for m in modules}


def router(task, qwen3):
    # Counterbalance the menu independently of any answers. Both repetitions
    # see the same menu for the same opaque task ID.
    keys = ["records", "inspect"]
    if int(pin(task["id"])[0], 16) % 2:
        keys.reverse()
    menu = dict(zip(("A", "B"), keys))
    options = dict(records="Read all original records and reason directly.",
                   inspect="Call the local audit tool for computed checks and row handles in place of raw records.")
    question = (f"Choose one evidence source for a {task['family']} audit with {len(task['rows'])} rows. "
                "You will need a verdict, row citations and an integer. Reply with A or B.\n"
                + "\n".join(k + ". " + options[v] for k, v in menu.items()))
    text = "<|im_start|>user\n" + question + "<|im_end|>\n<|im_start|>assistant\n"
    return text + ("<think>\n\n</think>\n\n" if qwen3 else ""), menu


def select(task, route):
    if route == "records":
        return task, None
    if route != "inspect" or "kernel" in task:
        raise ValueError("invalid evidence source")
    observation = tool.inspect(task)
    packet = dict(task, kernel=observation, rows=[{"row": row["row"]} for row in task["rows"]])
    return packet, pin(base.canonical(observation))


class State(TypedDict, total=False):
    task: dict
    route: str
    decision: dict
    packet: dict
    tool_sha256: str
    tool_ns: int
    result: dict


def workflow(complete, qwen3):
    from langgraph.graph import END, START, StateGraph

    def choose(state):
        prompt, menu = router(state["task"], qwen3)
        decision = complete(prompt, 'root ::= "A" | "B"\n', 2)
        return dict(decision=decision, route=menu.get(decision["raw"], "invalid"))

    def inspect(state):
        start = time.perf_counter_ns()
        packet, digest = select(state["task"], "inspect")
        return dict(packet=packet, tool_sha256=digest, tool_ns=time.perf_counter_ns()-start)

    def answer(state):
        prompt, grammar, _ = base.prepare(state.get("packet", state["task"]), qwen3=qwen3)
        return dict(result=complete(prompt, grammar, 80))

    graph = StateGraph(State)
    graph.add_node("choose", choose)
    graph.add_node("inspect", inspect)
    graph.add_node("answer", answer)
    graph.add_edge(START, "choose")
    graph.add_conditional_edges("choose", lambda state: state["route"],
                                {"inspect": "inspect", "records": "answer", "invalid": END})
    graph.add_edge("inspect", "answer")
    graph.add_edge("answer", END)
    return graph.compile()


def record(graph, task):
    start = time.perf_counter_ns()
    state = graph.invoke(dict(task=task))
    route, decision = state["route"], state["decision"]
    result = state.get("result")
    keys = {chr(65 + i): r["row"] for i, r in enumerate(task["rows"])}
    parsed, error = base.parse(task, keys, result["raw"] if result else "")
    return dict(packet_sha256=pin(base.canonical(task)), route=route, decision=decision,
                tool_sha256=state.get("tool_sha256"), tool_ns=state.get("tool_ns", 0),
                response=result, answer=parsed, error=error if result else "invalid_route",
                wall_ns=time.perf_counter_ns()-start)


def trial(options, repeat):
    import llama_cpp

    packets = options.inputs / "raw.jsonl"
    tasks = [json.loads(line) for line in packets.read_bytes().splitlines()]
    if not tasks or any("kernel" in task for task in tasks):
        raise ValueError("routing must start from raw packets")
    config = dict(runner="graph_trial", engine=llama_cpp.__version__, threads=options.threads,
                  seed=0, temperature=0, context=2048, max_tokens=80, qwen3=options.qwen3,
                  runner_sha256=base.file_hash(Path(__file__)), sources=sources(), route_limit=2,
                  langgraph=importlib.metadata.version("langgraph"))
    path = options.graph_out / f"routed-{repeat}.jsonl"
    begin = time.perf_counter_ns()
    model = llama_cpp.Llama(model_path=str(options.weights), n_ctx=2048, n_batch=1024, n_threads=options.threads,
                            n_threads_batch=options.threads, n_gpu_layers=0, verbose=False, seed=0)
    with closing(model) as llm, path.open("x", encoding="utf-8") as log:
        def complete(prompt, grammar, limit):
            llm.reset()
            tokens = llm.tokenize(prompt.encode(), add_bos=False, special=True)
            output = llm.create_completion(prompt=tokens, max_tokens=limit, temperature=0,
                                           seed=0, repeat_penalty=1., echo=False,
                                           grammar=llama_cpp.LlamaGrammar.from_string(grammar, verbose=False))
            usage = output["usage"]
            return dict(prompt_sha256=pin(prompt), raw=output["choices"][0]["text"],
                        input_tokens=usage["prompt_tokens"], output_tokens=usage["completion_tokens"])

        graph = workflow(complete, options.qwen3)
        head = dict(model=options.name, revision=options.sha256, config=config, arm="routed", repeat=repeat,
                    run_id=uuid4().hex, load_ns=time.perf_counter_ns()-begin, packets_sha256=base.file_hash(packets))
        print(base.canonical(head), file=log, flush=True)
        for task in tasks:
            print(base.canonical(record(graph, task)), file=log, flush=True)
    print(path.name, (time.perf_counter_ns() - begin) / 1e9, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("weights", type=Path)
    p.add_argument("--name", required=True)
    p.add_argument("--sha256", required=True)
    p.add_argument("--out", type=Path, required=True, help="new directory for the two standard arms")
    p.add_argument("--graph-out", type=Path, required=True, help="new directory for routing traces")
    p.add_argument("--qwen3", action="store_true")
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--repeats", type=int, default=2)
    args = p.parse_args()
    if (args.out.exists() or args.graph_out.exists() or args.graph_out.resolve() == args.out.resolve()
            or args.threads < 1 or args.repeats < 2 or base.file_hash(args.weights) != args.sha256):
        p.error("check output directories, threads, repetition count and weight digest")
    for key in ("LANGCHAIN_TRACING", "LANGCHAIN_TRACING_V2", "LANGSMITH_TRACING"):
        os.environ[key] = "false"
    args.out.mkdir()
    args.graph_out.mkdir()
    for repeat in range(args.repeats):
        arms = ("raw", "assisted", "routed")
        for arm in (arms if repeat % 2 == 0 else reversed(arms)):
            if arm == "routed":
                trial(args, repeat)
            else:
                base.trial(args, arm, repeat, args.sha256)


if __name__ == "__main__":
    main()
