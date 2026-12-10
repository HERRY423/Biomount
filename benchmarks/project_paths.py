"""Time live Project._read dispatch on synthetic PMIDs with acquisition and rendering stubbed."""

import argparse
import json
import platform
from pathlib import Path
from statistics import median
from time import perf_counter_ns
from types import SimpleNamespace
from unittest.mock import patch

from biomount.local import catalog, literature  # load the normal dispatch dependencies before timing
from biomount.projects import PROJECT_FORMAT, Project


def measure(sizes, repeats):
    ctx = SimpleNamespace(provenance=dict)
    results = []
    with patch("biomount.projects.acquire", new=lambda *_: {}), patch("biomount.projects.render", new=lambda *_: b"{}"):
        for size in sizes:
            spec = {"format": PROJECT_FORMAT, "name": "papers", "assembly": "GRCh38",
                    "papers": [str(10_000_000 + i) for i in range(size)]}
            cold, sweep = [], []
            for _ in range(repeats):
                project = Project.parse(spec)
                uris = [project.prefix + f"paper/{key}/record.json" for key in project.papers]
                start = perf_counter_ns()
                index = getattr(project, "path_index", None)  # the historical implementation has no index
                built = perf_counter_ns()
                for uri in uris:
                    project._read(uri, ctx)
                done = perf_counter_ns()
                if index is not None and len(index) != size + 4:
                    raise ValueError("incomplete live project path index")
                if index is not None:
                    cold.append((built - start) / 1e6)
                sweep.append((done - built) / 1e6)
            results.append({"papers": size, "cold_index_ms": round(median(cold), 3) if cold else None,
                            "warm_full_sweep_ms": round(median(sweep), 3),
                            "warm_us_per_path": round(1000 * median(sweep) / size, 3)})
    return {"format": "biomount.project-path-benchmark.v1", "system": platform.system(),
            "machine": platform.machine(), "python": platform.python_version(), "repeats": repeats,
            "measurement": "median live Project._read dispatch; acquisition and rendering stubbed", "results": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--repeats", type=int, default=9)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    result = json.dumps(measure([1000, 2000, 4000, 8000], args.repeats), indent=2) + "\n"
    if args.output:
        args.output.write_text(result, encoding="utf-8")
    else:
        print(result, end="")
