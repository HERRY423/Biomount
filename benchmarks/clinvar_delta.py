"""Check the offline delta CLI on two synthetic releases, one submitter count change per 1,000 IDs."""

import argparse
import hashlib
import io
import json
import os
import sqlite3
import subprocess
import sys
import tempfile
import time
from contextlib import redirect_stdout
from pathlib import Path


def _measure(output):
    """Measure in a fresh interpreter so the builders' peak RSS is excluded."""
    from biomount.__main__ import main

    started = time.perf_counter()
    with redirect_stdout(io.StringIO()) as capture:
        rc = main(["advisory", "delta", "--baseline", "previous", "--current", "updated", "--out", output])
    if rc:
        raise SystemExit(rc)
    seconds = time.perf_counter() - started
    peak = None
    if sys.platform == "linux":
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({"delta_seconds": round(seconds, 3), "peak_rss_kib": peak, "report": json.loads(capture.getvalue())}))


def run(rows):
    from biomount.clinvar_variants import COLUMNS

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
        env.update(BIOMOUNT_DATA_DIR=str(work / "data"), BIOMOUNT_MODE="offline")
        source, output = work / "synthetic.tsv", work / "comparison"
        for tag in ("previous", "updated"):
            with source.open("w", encoding="ascii", newline="") as stream:
                stream.write("\t".join(COLUMNS) + "\n")
                for i in range(1, rows + 1):
                    n = 2 if tag == "updated" and i % 1000 == 0 else 1
                    stream.write(f"{i}\t{i}\tGRCh38\t1\t{i}\tA\tT\t-\t-\t{n}\t-\t-\n")
            subprocess.run(
                [sys.executable, "-m", "biomount", "data", "install", "clinvar-variants", "--release", tag,
                 "--input", str(source), "--source-url", "https://example.invalid/synthetic.tsv", "--complete-release"],
                env=env, check=True, stdout=subprocess.DEVNULL,
            )
        measurement = json.loads(subprocess.check_output(
            [sys.executable, "-m", "benchmarks.clinvar_delta", "--measure", str(output)], env=env,
        ))
        report = measurement.pop("report")
        checksum = hashlib.sha256()
        changes = 0
        with (output / "delta.jsonl").open("rb") as stream:
            for line in stream:
                checksum.update(line)
                changes += 1
                row = json.loads(line)
                if row["variation_id"] != 1000 * changes or row["changed_fields"] != ["submitters"]:
                    raise ValueError("unexpected delta record")
        counts = report["summary"]
        if (changes != rows // 1000 or changes != counts["changed"] or counts["unchanged"] != rows - changes
                or checksum.hexdigest() != report["delta_sha256"] or sum(counts.values()) != rows):
            raise ValueError("unexpected delta summary or checksum")
        return {"rows_per_release": rows, "python": sys.version.split()[0], "sqlite": sqlite3.sqlite_version,
                **measurement, "summary": counts, "delta_sha256": report["delta_sha256"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=int, default=10000, help="synthetic records per release")
    parser.add_argument("--measure", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.measure:
        _measure(args.measure)
    elif args.rows < 1:
        parser.error("--rows must be positive")
    else:
        print(json.dumps(run(args.rows), indent=2))
