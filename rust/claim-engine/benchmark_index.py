"""Offline synthetic parity benchmark. Timings are dependency lookup, not proof replay."""

import argparse
import gc
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from biomount import claim_index as ci  # noqa: E402


def timed(call, expected, repeat):
    samples = []
    for _ in range(repeat):
        start = time.perf_counter_ns()
        actual = call()
        samples.append((time.perf_counter_ns() - start) / 1_000)
        if actual != expected:
            raise ValueError("affected ordinals disagree with full scan")
    return round(statistics.median(samples), 2)


def run(args, path):
    count = args.claims
    if not 1000 <= count <= 1_000_000:
        raise ValueError("use 1000..1000000 synthetic claims")
    # Two keys per claim with reproducible overlap, no private input.
    keys = [f"source-{i}" for i in range(count // 10)]
    rows = ((f"rule-{i}", (keys[i % len(keys)], keys[(i * 31 + 1) % len(keys)]))
            for i in range(count))
    graph = ci.manifest("a" * 64, "b" * 64, rows)
    changed = keys[:8]
    changed_set = set(changed)

    def scan():
        return [i for i, row in enumerate(graph["claims"])
                if not changed_set.isdisjoint(row["dependencies"])]

    expected = scan()
    full = timed(scan, expected, 5)
    start = time.perf_counter_ns()
    meta = ci.build(graph, path)
    build_ms = round((time.perf_counter_ns() - start) / 1e6, 1)
    del graph
    gc.collect()
    result = {"claims": count, "keys": meta["keys"], "edges": meta["edges"],
              "changed": len(changed), "matched": len(expected), "index_bytes": path.stat().st_size,
              "build_ms": build_ms, "full_scan_median_us": full}
    implementations = {"python": {}}
    if args.native:
        implementations["rust"] = {"native": args.native.resolve(), "native_sha256": args.native_sha256}
    for name, kwargs in implementations.items():
        pin = meta["index_sha256"]

        def load():
            return ci.Index(path, pin, **kwargs)

        opened = timed(lambda: load().query(changed), expected, 5)
        reader = load()
        warm = timed(lambda: reader.query(changed), expected, 201)
        command = [sys.executable, "-m", "biomount.brief_cli", "claim", "index", "query",
                   "--index", str(path), "--expect", pin]
        for key in changed:
            command.extend(("--changed", key))
        if kwargs:
            command.extend(("--native", str(kwargs["native"]), "--native-sha256", kwargs["native_sha256"]))
        fresh = timed(lambda: json.loads(subprocess.check_output(command, cwd=ROOT, timeout=60))["affected_ordinals"],
                      expected, 3)
        result[name] = {"open_query_median_us": opened, "warm_query_median_us": warm,
                        "new_cli_median_us": fresh}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--claims", type=int, default=100_000)
    parser.add_argument("--native", type=Path)
    parser.add_argument("--native-sha256")
    options = parser.parse_args()
    if bool(options.native) != bool(options.native_sha256):
        parser.error("pin the selected library with --native and --native-sha256")
    with tempfile.TemporaryDirectory() as tmp:
        print(json.dumps(run(options, Path(tmp) / "benchmark.idx"), indent=2))
