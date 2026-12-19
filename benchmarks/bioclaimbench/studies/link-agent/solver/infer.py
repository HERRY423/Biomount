"""Run both blinded metadata views without the join keys, grading code or service access."""

import argparse
from contextlib import closing
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter_ns
from uuid import uuid4

ORDER = (("article", 0), ("paired", 0), ("paired", 1), ("article", 1))
WEIGHTS = "3605803b982cb64aead44f6c1b2ae36e3acdb41d8e46c8a94c6533bc4c67e597"
CONFIG = dict(seed=0, temperature=0, context=2048, threads=3, n_batch=1024, max_tokens=12)
GRAMMAR = "root ::= [PR-] [PR-]"
RULE = """Which original works have an explicit retraction cue in these public metadata?
Return two characters in order A then B. For each work use P if the publication type says retracted publication or the opening title marker explicitly names a retraction or withdrawal. Use R if its listing in the review screen has category retraction. Either source suffices. Use - when neither is present. Missing data, direction checks, temporary removals and mixed histories alone give no cue.
Use only the fields supplied here. The two works can have the same or different outcomes.
"""


def pack(x):
    return json.dumps(x, ensure_ascii=True, allow_nan=False, separators=(",", ":"), sort_keys=True)


def digest(v):
    return sha256(v).hexdigest()


def prompt(row):
    return (
        "<|im_start|>user\n"
        + RULE
        + pack({k: row[k] for k in "AB"})
        + "<|im_end|>\n<|im_start|>assistant\n"
    )


def plan(root):
    out = {}
    for arm in ("article", "paired"):
        packets = (root / (arm + ".jsonl")).read_bytes()
        rows = [json.loads(line) for line in packets.splitlines()]
        if len(rows) != 80 or len({q["key"] for q in rows}) != 80:
            raise ValueError("need 80 unique questions")
        for q in rows:
            if set(q) != {"key", "A", "B"}:
                raise ValueError("unapproved field")
            for k in "AB":
                fields = {"publication_type", "opening_marker", "available"} | (
                    {"screen"} if arm == "paired" else set()
                )
                if set(q[k]) != fields:
                    raise ValueError("unexpected evidence")
        out[arm] = dict(packets=digest(packets), prompts=digest(pack([prompt(q) for q in rows]).encode()))
    return dict(
        views=out,
        order=[list(x) for x in ORDER],
        engine="0.3.19",
        weights=WEIGHTS,
        settings=CONFIG,
        runner=digest(Path(__file__).read_bytes()),
        grammar=GRAMMAR,
        requests=320,
    )


def run(root, weights, out, expected):
    import llama_cpp

    planned = plan(root)
    if digest(pack(planned).encode()) != expected or llama_cpp.__version__ != planned["engine"]:
        raise ValueError("unexpected protocol")
    h = sha256()
    with weights.open("rb") as f:
        for piece in iter(lambda: f.read(1 << 20), b""):
            h.update(piece)
    if h.hexdigest() != WEIGHTS:
        raise ValueError("wrong model bytes")
    out.mkdir(exist_ok=False)
    for arm, repeat in ORDER:
        raw = (root / (arm + ".jsonl")).read_bytes()
        if digest(raw) != planned["views"][arm]["packets"]:
            raise ValueError("view changed")
        rows = [json.loads(v) for v in raw.splitlines()]
        t = perf_counter_ns()
        model = llama_cpp.Llama(
            model_path=str(weights),
            n_ctx=CONFIG["context"],
            n_batch=CONFIG["n_batch"],
            n_threads=3,
            n_threads_batch=3,
            n_gpu_layers=0,
            seed=0,
            verbose=False,
        )
        dest = out / f"{arm}-{repeat}.jsonl"
        with closing(model) as m, dest.open("x") as log:
            print(
                pack(
                    dict(
                        arm=arm,
                        repeat=repeat,
                        plan=expected,
                        load_ns=perf_counter_ns() - t,
                        run=uuid4().hex,
                    )
                ),
                file=log,
                flush=True,
            )
            for row in rows:
                before = perf_counter_ns()
                message = prompt(row).encode()
                m.reset()
                tokens = m.tokenize(message, add_bos=False, special=True)
                res = m.create_completion(
                    prompt=tokens,
                    max_tokens=CONFIG["max_tokens"],
                    temperature=0,
                    seed=0,
                    repeat_penalty=1.0,
                    echo=False,
                    grammar=llama_cpp.LlamaGrammar.from_string(GRAMMAR, verbose=False),
                )
                raw = res["choices"][0]["text"]
                usage = res["usage"]
                if usage["prompt_tokens"] != len(tokens):
                    raise ValueError("token discrepancy")
                print(
                    pack(
                        dict(
                            key=row["key"],
                            answer=raw,
                            prompt=digest(message),
                            packet=digest(pack(row).encode()),
                            input_tokens=len(tokens),
                            output_tokens=usage["completion_tokens"],
                            wall_ns=perf_counter_ns() - before,
                        )
                    ),
                    file=log,
                    flush=True,
                )
        print(dest.name, round((perf_counter_ns() - t) / 1e9, 3), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan", action="store_true")
    p.add_argument("--weights", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--expect")
    args = p.parse_args()
    here = Path(__file__).resolve().parent
    if args.plan:
        proposal = plan(here)
        print(pack(dict(plan=proposal, sha256=digest(pack(proposal).encode()))))
    elif args.weights and args.out and args.expect:
        run(here, args.weights, args.out, args.expect)
    else:
        p.error("choose --plan or supply --weights --out --expect")
