"""Run two blind packet sets through a trusted, digest-pinned Python adapter.

Copy only this file and raw.jsonl + assisted.jsonl to a clean runner. For each
request the adapter gets MODEL REVISION as argv, and one canonical packet on
stdin. Emit an object with revision, raw (text), input_tokens and output_tokens
(integer or null). Keep connection details and secrets out of both streams.
"""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import time
from uuid import uuid4

LIMIT = 128 << 10
FAILURES = ("adapter_error", "adapter_timeout", "adapter_oversize", "invalid_envelope")


def canonical(data):
    return json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False, sort_keys=True).encode()


def decode(data):
    def unique(pairs):
        if len(pairs) != len(dict(pairs)):
            raise ValueError("duplicate field")
        return dict(pairs)
    try:
        obj = json.loads(data, object_pairs_hook=unique)
        canonical(obj)
        return obj
    except RecursionError as exc:
        raise ValueError("nested response") from exc


def file_hash(file):
    return sha256(Path(file).read_bytes()).hexdigest()


def abstain(task):
    return dict(id=task["id"], verdict="abstain", value=0, witness=[])


def parse(task, raw):
    """Validate syntax without access to an answer key or other questions."""
    try:
        answer = decode(raw)
        if (isinstance(answer, dict) and set(answer) == {"id", "value", "witness", "verdict"}
                and answer["id"] == task["id"] and type(answer["value"]) is int
                and isinstance(answer["verdict"], str) and answer["verdict"].isprintable()
                and 0 < len(answer["verdict"]) <= 128 and isinstance(answer["witness"], list)
                and all(isinstance(w, str) for w in answer["witness"])
                and set(answer["witness"]) <= {r["row"] for r in task["rows"]}
                and len(set(answer["witness"])) == len(answer["witness"])
                and (answer["verdict"] != "abstain" or answer == abstain(task))):
            return answer, None
    except ValueError:
        pass
    return abstain(task), "invalid_output"


def envelope(data, revision):
    try:
        doc = decode(data)
        if (isinstance(doc, dict) and set(doc) == {"revision", "raw", "input_tokens", "output_tokens"}
                and doc["revision"] == revision and isinstance(doc["raw"], str)
                and all(v is None or type(v) is int and 0 <= v < 2**63
                        for v in (doc["input_tokens"], doc["output_tokens"]))):
            return doc["raw"], doc["input_tokens"], doc["output_tokens"], None
    except ValueError:
        pass
    return "", None, None, "invalid_envelope"


def invoke(args, payload):
    # Run only the adapter explicitly supplied by the operator. No commands
    # come from packets. This is a size/time bound, not a sandbox for adapters.
    if file_hash(args.adapter) != args.adapter_sha256:
        raise ValueError("adapter digest changed")
    cmd = [sys.executable, "-I", str(args.adapter), args.model, args.revision]
    env = os.environ.copy()
    env.pop("BM_TRIAL_PACKET_SHA256", None)
    if getattr(args, "expect_plan", None) is not None:
        env["BM_TRIAL_PACKET_SHA256"] = sha256(payload).hexdigest()
    with tempfile.TemporaryFile() as source:
        source.write(payload + b"\n")
        source.seek(0)
        with subprocess.Popen(cmd, stdin=source, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              bufsize=0, env=env) as p:
            output = bytearray()

            def drain():
                while len(output) <= LIMIT:
                    chunk = p.stdout.read(min(8192, LIMIT + 1 - len(output)))
                    if not chunk:
                        return
                    output.extend(chunk)
                if p.poll() is None:
                    p.kill()

            deadline = time.monotonic() + args.timeout
            reader = threading.Thread(target=drain, daemon=True)
            reader.start()
            try:
                p.wait(timeout=args.timeout)
            except subprocess.TimeoutExpired:
                p.kill()
                return "", None, None, "adapter_timeout"
            reader.join(max(0., deadline - time.monotonic()))
            if reader.is_alive():
                return "", None, None, "adapter_timeout"
    if len(output) > LIMIT:
        return "", None, None, "adapter_oversize"
    if p.returncode == 78:
        raise ValueError("adapter stopped the trial. Check the plan, credentials, quota and returned model revision")
    if p.returncode:
        return "", None, None, "adapter_error"
    return envelope(output, args.revision)


def packets(folder):
    batches = {}
    for arm in ("raw", "assisted"):
        data = (folder / (arm + ".jsonl")).read_bytes()
        tasks = [decode(row) for row in data.splitlines()]
        if (not tasks or len({t["id"] for t in tasks}) != len(tasks)
                or any(("kernel" in t) != (arm == "assisted") for t in tasks)
                or data != b"".join(canonical(t) + b"\n" for t in tasks)):
            raise ValueError("require canonical exported packets")
        batches[arm] = tasks
    if canonical(batches["raw"]) != canonical([
            {k: v for k, v in task.items() if k != "kernel"} for task in batches["assisted"]]):
        raise ValueError("unpaired packet sets")
    return batches


def plan(model, revision, config, batches, repeats):
    """Commit the exact pair of prompt streams, transport code and maximum number of calls."""
    streams = {}
    for arm, items in batches.items():
        blob = b"".join(canonical(t) + b"\n" for t in items)
        streams[arm] = dict(count=len(items), bytes=len(blob), sha256=sha256(blob).hexdigest())
    body = dict(model=model, revision=revision, config=config, repeats=repeats, streams=streams,
                max_adapter_calls=repeats * sum(v["count"] for v in streams.values()))
    return dict(body, plan_sha256=sha256(canonical(body)).hexdigest())


def run(args):
    config = dict(runner="external_trial", runner_sha256=file_hash(__file__), engine=args.engine,
                  adapter_sha256=args.adapter_sha256, timeout=args.timeout)
    if (args.repeats < 2 or args.timeout < 1 or file_hash(args.adapter) != args.adapter_sha256
            or any(not v.isprintable() or not 1 <= len(v) <= 200 for v in (args.model, args.engine, args.revision))):
        raise ValueError("check run labels, adapter digest, timeout and repeats")
    batches = packets(args.inputs)
    reviewed = plan(args.model, args.revision, config, batches, args.repeats)
    if getattr(args, "plan", False):
        print(json.dumps(reviewed, sort_keys=True, indent=2))
        return
    if getattr(args, "expect_plan", None) not in (None, reviewed["plan_sha256"]):
        raise ValueError("different trial plan")
    if args.out is None:
        raise ValueError("use --out to name a new trace directory")
    args.out.mkdir()
    for repeat in range(args.repeats):
        for arm in (("raw", "assisted") if repeat % 2 == 0 else ("assisted", "raw")):
            tasks = batches[arm]
            digest = reviewed["streams"][arm]["sha256"]
            head = dict(model=args.model, revision=args.revision, config=config, arm=arm, repeat=repeat,
                        run_id=uuid4().hex, load_ns=None, packets_sha256=digest)
            with (args.out / f"{arm}-{repeat}.jsonl").open("xb") as log:
                log.write(canonical(head) + b"\n")
                for task in tasks:
                    payload = canonical(task)
                    start = time.perf_counter_ns()
                    raw, n_in, n_out, error = invoke(args, payload)
                    if error:
                        answer = abstain(task)
                    else:
                        answer, error = parse(task, raw)
                    elapsed = time.perf_counter_ns() - start
                    pin = sha256(payload).hexdigest()
                    record = dict(packet_sha256=pin, prompt_sha256=pin, input_tokens=n_in, output_tokens=n_out,
                                  raw=raw, answer=answer, wall_ns=elapsed, error=error)
                    log.write(canonical(record) + b"\n")
                    log.flush()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("--adapter", required=True, type=Path)
    for option in ("model", "revision", "engine", "adapter-sha256"):
        p.add_argument("--" + option, required=True)
    p.add_argument("--out", type=Path)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--plan", action="store_true", help="print the run commitment without invoking the adapter")
    group.add_argument("--expect-plan", help="check a reviewed plan SHA-256 before starting a trial")
    p.add_argument("--timeout", type=int, default=120)
    p.add_argument("--repeats", type=int, default=2)
    try:
        run(p.parse_args())
    except (ValueError, KeyError, TypeError, OSError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
