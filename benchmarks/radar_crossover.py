"""Alternate two trusted wheels on isolated indexes. Planning and regrading never execute the wheels."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
from statistics import median
import subprocess
from tempfile import TemporaryDirectory

from . import radar_index, radar_startup

RATES = (0, 25, 20, 16)
REPEATS = 60
DELAY_MS = 100
NAMES = ("reference", "trial")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def schedule():
    """Rotate starting rates. Each wheel goes first 30 times at each rate."""
    for i in range(REPEATS):
        j = i % len(RATES)
        for rate in RATES[j:] + RATES[:j]:
            for name in NAMES if i % 2 == 0 else reversed(NAMES):
                yield i, rate, name


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def make_plan(root, wheels, screen):
    radar_startup.check_text(screen.read_bytes())
    args = radar_startup.sample(root)
    sources = [Path(x) for x in (__file__, radar_index.__file__, radar_startup.__file__)]
    return dict(
        scope="Post hoc comparison on a shared host. Each local uvx run gets a fresh home. Python and uv are installed.",
        command=["uvx", "biomount", "radar", *args],
        inputs={arg: digest(root / arg) for arg in args}, stdout=digest(screen),
        wheels={name: dict(filename=w.name, sha256=digest(w), size=w.stat().st_size) for name, w in wheels.items()},
        programs={p.name: digest(p) for p in sources},
        primary="Trial completions strictly below 5 seconds at 20 Mbit/s with 100 ms before each response.",
        schedule="Rotate [0,25,20,16] left by repetition. Alternate first wheel every repetition.",
        rates=list(RATES), repeats=REPEATS, delay_ms=DELAY_MS,
    )


def requests(wheels):
    return {name: [["GET", k, len(blob)] for k, (_, blob) in radar_index._files(wheel).items()]
            for name, wheel in wheels.items()}


def fingerprint(plan):
    return sha256(json.dumps(plan, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def record(out, root, wheels, screen, plan):
    expected = screen.read_bytes()
    check(sha256(expected).hexdigest() == plan["stdout"], "changed first screen")
    with out.open("x", encoding="utf-8") as dest:
        header = dict(plan=fingerprint(plan), python=platform.python_version(), platform=platform.system(),
                      machine=platform.machine(), uv=subprocess.check_output(["uv", "--version"]).decode().strip())
        print(json.dumps(header, sort_keys=True), file=dest, flush=True)
        for rep, rate, arm in schedule():
            receipt = radar_index.launches(wheels[arm], root, plan["command"][2:], expected,
                                           [rate], 1, radar_startup.stats, DELAY_MS)
            check(receipt["command"] == plan["command"], "different launch command")
            row, = receipt["runs"]
            print(json.dumps(dict(row, arm=arm, repeat=rep), sort_keys=True), file=dest, flush=True)
            check(all(digest(root / k) == v for k, v in plan["inputs"].items()), "input changed during scan")


def summarize(plan, log, expected):
    header, *rows = [json.loads(line) for line in log.read_bytes().splitlines()]
    check(header["plan"] == fingerprint(plan), "wrong run plan")
    check(len(rows) == REPEATS * len(RATES) * 2, "incomplete crossover")
    groups = {rate: {arm: [] for arm in NAMES} for rate in RATES}
    for spec, row in zip(schedule(), rows):
        _, rate, arm = spec
        check((row["repeat"], row["mbps"], row["arm"]) == spec, "unexpected run order")
        check(row["requests"] == expected[arm] and row["bytes"] == sum(v[2] for v in expected[arm]),
              "missing or different transfer")
        floor = DELAY_MS * 1_000_000 + (plan["wheels"][arm]["size"] * 8000 // rate if rate else 0)
        check(type(row["wall_ns"]) is int and row["wall_ns"] >= floor, "below transfer floor")
        groups[rate][arm].append(row["wall_ns"])
    outcomes = {}
    for rate, timing in groups.items():
        outcome = {}
        for arm in NAMES:
            item = radar_startup.stats(timing[arm])
            item.pop("times_ns")
            outcome[arm] = item
        diffs = [a - b for a, b in zip(timing["reference"], timing["trial"])]
        outcome["median_paired_saving_ns"] = median(diffs)
        outcome["trial_faster"] = sum(v > 0 for v in diffs)
        outcomes[str(rate)] = outcome
    return dict(header=header, receipt_sha256=digest(log), launches=len(rows), results=outcomes)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("reference", "trial", "screen"):
        p.add_argument(arg, type=Path)
    p.add_argument("--expect", help="reviewed plan hash required to run")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--run", type=Path, help="execute both trusted packages and create a new JSONL")
    mode.add_argument("--regrade", type=Path, help="check existing measurements without executing either wheel")
    args = p.parse_args()
    wheels = dict(reference=args.reference.resolve(), trial=args.trial.resolve())
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        plan = make_plan(root, wheels, args.screen)
        pin = fingerprint(plan)
        if args.plan:
            return dict(plan=plan, sha256=pin)
        check(args.expect == pin, "inspect the plan and provide its exact hash")
        if args.run:
            record(args.run, root, wheels, args.screen, plan)
            check(all(digest(p) == plan["wheels"][arm]["sha256"] for arm, p in wheels.items()), "changed wheel")
        return summarize(plan, args.run or args.regrade, requests(wheels))


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
