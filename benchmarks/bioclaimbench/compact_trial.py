"""Follow-up control. Always use the router's inspected packet, with no choice prompt.

Run alongside graph_trial.py, local_gguf.py and kernel_observations.py. No
reference or scorer is imported. Each projection starts from the raw export.
"""

from argparse import ArgumentParser, Namespace
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time

if __package__:
    from . import graph_trial as graph, local_gguf as runner
else:
    import graph_trial as graph
    import local_gguf as runner


def project(tasks):
    """Keep the original query, instruction and row handles, replacing record fields."""
    if not tasks or any("kernel" in task for task in tasks):
        raise ValueError("expected a nonempty raw stream")
    return [graph.select(task, "inspect")[0] for task in tasks]


def stream(tasks):
    return "".join(runner.canonical(t) + "\n" for t in tasks)


def manifest(tasks, projected):
    return dict(raw_sha256=graph.pin(stream(tasks)), packets_sha256=graph.pin(stream(projected)),
                projection_sha256=runner.file_hash(Path(__file__)), graph_sha256=runner.file_hash(Path(graph.__file__)),
                sources=graph.sources(), tasks=len(tasks))


def run(raw, dest, options, repeat):
    data = (raw / "raw.jsonl").read_bytes()
    tasks = [json.loads(line) for line in data.splitlines()]
    if data != stream(tasks).encode():
        raise ValueError("use a canonical raw export")
    start = time.perf_counter_ns()
    projected = project(tasks)
    elapsed = time.perf_counter_ns() - start
    receipt = dict(manifest(tasks, projected), projection_ns=elapsed, repeat=repeat)
    with TemporaryDirectory() as d:
        (Path(d) / "assisted.jsonl").write_bytes(stream(projected).encode())
        args = Namespace(**dict(vars(options), out=dest, inputs=Path(d)))
        runner.trial(args, "assisted", repeat, args.sha256)
    # Retain the original runner header and filename. The receipt binds its distinct packet digest.
    receipt["trace_sha256"] = runner.file_hash(dest / f"assisted-{repeat}.jsonl")
    with (dest / f"projection-{repeat}.json").open("xb") as log:
        log.write((runner.canonical(receipt)+"\n").encode())


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("weights", type=Path)
    p.add_argument("--also", type=Path, help="alternate a second packet directory in reverse order")
    p.add_argument("--name", required=True)
    p.add_argument("--sha256", required=True)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--qwen3", action="store_true")
    args = p.parse_args()
    if args.threads < 1 or runner.file_hash(args.weights) != args.sha256:
        p.error("check thread count and weights")
    suites = [(args.inputs, args.out/"primary")]
    if args.also:
        suites.append((args.also, args.out/"alternate"))
    for src, _ in suites:
        if not (src/"raw.jsonl").is_file():
            p.error("expected raw.jsonl")
    args.out.mkdir()
    for _, dest in suites:
        dest.mkdir()
    for repeat, sequence in enumerate((suites, reversed(suites))):
        for raw, dest in sequence:
            run(raw, dest, args, repeat)


if __name__ == "__main__":
    main()
