"""Measure a three-file radar launch, optionally including a fresh local index install."""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
COUNTS = dict(tier_shift=34, new_conflict=105, conflict_to_tier=34, other_change=15, classification_availability=48,
              renamed=2, retraction=1, raw_and_adjusted_missing=22)


def sample(root):
    (root / "paper.bib").write_bytes(b"@article{notice, doi={10.1002/jcp.22146}, title={SEPT9 and PARK2}}\n")
    shutil.copyfile(ROOT / "benchmarks/bioclaimbench/blind/queries.vcf", root / "cohort.vcf")
    shutil.copyfile(ROOT / "tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv", root / "deseq2.tsv")
    return ["paper.bib", "cohort.vcf", "deseq2.tsv"]


def stats(ns):
    return dict(times_ns=ns, median_ns=statistics.median(ns), p95_ns=sorted(ns)[math.ceil(.95 * len(ns)) - 1],
                under_five_seconds=sum(t < 5_000_000_000 for t in ns))


def check_text(raw):
    """Require the actual first page to expose a follow-up in all three input families."""
    text = raw.decode("utf-8")
    counts = "  ".join(f"{n} {name.replace('_', ' ')}" for name, n in sorted(COUNTS.items()))
    if counts not in text.splitlines() or not all(fragment in text for fragment in (
        f"{sum(COUNTS.values())} findings", "#1 L1  retraction", "https://doi.org/10.1002/jcp.24594",
        "#2 L11  new conflict", "236/1056 literal alleles matched", "960/982 tested",
        "#3 L2  raw and adjusted missing", "251 more findings",
    )):
        raise ValueError("expected the reviewed first page with locations and coverage")


def measure(wheel, count, root, rates=None, *, text=False, delay_ms=0):
    files = sample(root)
    env = dict(os.environ, UV_PYTHON_DOWNLOADS="never", UV_OFFLINE="1", UV_NO_CONFIG="1",
               UV_CACHE_DIR=str(root / "cache"), UV_TOOL_DIR=str(root / "tools"),
               UV_TOOL_BIN_DIR=str(root / "bin"), BIOMOUNT_MODE="offline", NO_COLOR="1")
    for key in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV", "UV_PROJECT_ENVIRONMENT"):
        env.pop(key, None)

    def run(cmd):
        return subprocess.run(cmd, cwd=root, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              timeout=120).stdout

    run(["uv", "venv", "--no-project", "--python", sys.executable, "installed"])
    installed = root / "installed" / ("Scripts" if os.name == "nt" else "bin")
    run(["uv", "pip", "install", "--offline", "--no-cache", "--no-deps", "--python", str(installed / "python"),
         str(wheel)])
    options = ["radar", *files]
    if not text:
        options.append("--json")
    commands = dict(fresh=["uvx", "--offline", "--no-cache", "--python", sys.executable,
                           "--from", str(wheel), "biomount", *options],
                    installed=[str(installed / "bm"), *options])
    timings = {k: [] for k in commands}
    reference = None
    for i in range(count):
        for name in (list(commands) if i % 2 == 0 else reversed(commands)):
            start = time.perf_counter_ns()
            raw = run(commands[name])
            timings[name].append(time.perf_counter_ns() - start)
            if text:
                check_text(raw)
            elif json.loads(raw)["counts"] != COUNTS:
                raise ValueError("changed radar counts")
            if reference is not None and raw != reference:
                raise ValueError("startup commands disagree with expected output")
            reference = raw
    report = json.loads(run([str(installed / "bm"), "radar", *files, "--json"])) if text else json.loads(reference)
    if report["counts"] != COUNTS:
        raise ValueError("unexpected full report")
    extra = {}
    if rates:
        from .radar_index import launches
        extra["loopback"] = launches(wheel, root, options, reference, rates, count, stats, delay_ms)
    return dict(method="Local wheel, fresh uvx environment vs preinstalled bm. OS file cache may be warm.",
                output="text" if text else "json",
                wheel_sha256=sha256(wheel.read_bytes()).hexdigest(), bytes=wheel.stat().st_size,
                python=platform.python_version(), platform=platform.system(), machine=platform.machine(),
                uv=run(["uv", "--version"]).decode().strip(), repeats=count,
                files={k: sha256((root / k).read_bytes()).hexdigest() for k in files},
                counts=report["counts"], release=report["release"], stdout_sha256=sha256(reference).hexdigest(),
                **{k: stats(v) for k, v in timings.items()}, **extra)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("wheel", type=Path, help="reviewed local candidate")
    p.add_argument("--repeats", type=int, default=11)
    p.add_argument("--text", action="store_true", help="time the exact bare radar command and check its first page")
    p.add_argument("--index-mbps", type=int, nargs="+", help="also install over loopback at these Mbit/s, 0 for uncapped")
    p.add_argument("--index-delay-ms", type=int, default=0, help="delay each loopback response by 0 to 2000 ms")
    p.add_argument("--server", type=Path, help="check a matching MCP server.json via a separate local index launch")
    args = p.parse_args()
    if not args.wheel.is_file() or not args.wheel.name.endswith(".whl") or args.repeats < 1:
        p.error("supply a local wheel and a positive repeat count")
    rates = args.index_mbps or []
    if not 0 <= args.index_delay_ms <= 2000 or (args.index_delay_ms and not rates):
        p.error("delays require --index-mbps and 0 to 2000 ms")
    if len(set(rates)) != len(rates) or any(r != 0 and not 5 <= r <= 10000 for r in rates):
        p.error("use different rates, each 0 or from 5 to 10000 Mbit/s")
    try:
        with tempfile.TemporaryDirectory() as tmp:
            result = measure(args.wheel.resolve(), args.repeats, Path(tmp), rates,
                             text=args.text, delay_ms=args.index_delay_ms)
        if args.server:
            from .radar_index import registry_launch
            result["mcp"] = registry_launch(args.wheel.resolve(), args.server)
    except subprocess.CalledProcessError as exc:
        p.error(exc.stderr.decode(errors="replace"))
    except (ValueError, OSError, KeyError, IndexError, TypeError, subprocess.TimeoutExpired) as exc:
        p.error(str(exc))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
