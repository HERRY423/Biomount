"""Run sealed batches with local_gguf.py. This directory needs no judge or answer key."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import local_gguf

BASE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("weights", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--expect", required=True, help="independently checked SHA-256 of plan.json")
    p.add_argument("--batch", type=int, choices=range(8), help="one whole batch in the fixed order")
    args = p.parse_args()
    data = (BASE / "plan.json").read_bytes()
    if sha256(data).hexdigest() != args.expect:
        p.error("wrong plan")
    plan = json.loads(data)
    for name, digest in plan["solver"].items():
        if local_gguf.file_hash(BASE / name) != digest:
            p.error("wrong solver or input bytes")
    if local_gguf.file_hash(args.weights) != plan["weights"]:
        p.error("wrong model")
    for i, key in enumerate(plan["order"]):
        if args.batch is not None and args.batch != i:
            continue
        arm = plan["arms"][key]
        dest = args.out / key
        dest.mkdir(parents=True, exist_ok=True)
        options = argparse.Namespace(out=dest, weights=args.weights, inputs=BASE / key,
                                     name=plan["model"], qwen3=False, threads=plan["threads"])
        local_gguf.trial(options, arm, int(i >= 4), plan["weights"])


if __name__ == "__main__":
    main()
