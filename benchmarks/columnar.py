"""Offline synthetic ClinVar point lookups. Run from the repository root with -m."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter


def elapsed(call):
    start = perf_counter()
    result = call()
    return result, (perf_counter() - start) * 1000


def measure(work, rows, queries):
    os.environ["BIOMOUNT_MODE"] = "offline"
    os.environ["BIOMOUNT_DATA_DIR"] = str(work / "registry")
    from biomount import clinvar_variants, columnar, local
    import pyarrow
    import duckdb

    source = work / "synthetic.tsv"
    with source.open("w", encoding="ascii") as stream:
        stream.write("\t".join(clinvar_variants.COLUMNS) + "\tVRS_ID\n")
        for i in range(1, rows + 1):
            label = hashlib.sha256(str(i).encode()).hexdigest()[:32]
            stream.write(f"{i}\t{i}\tGRCh38\t1\t{i}\tA\tT\t-\t-\t1\t-\t-\tga4gh:VA.{label}\n")
    local._install(columnar.CLINVAR, "synthetic", source, local.URLS[columnar.CLINVAR], None, False)
    dataset = local.load(columnar.CLINVAR, "synthetic")
    out = work / "projection"
    parser = argparse.ArgumentParser()
    columnar.add_parser(parser.add_subparsers(required=True))

    def run(*args):
        return columnar.run(parser.parse_args(["columnar", *map(str, args)]))

    m = run("export", "--out", out, "--dataset", columnar.CLINVAR, "--release", "synthetic")
    pin = m["projection_id"]
    _, verify_ms = elapsed(lambda: run("verify", out, "--expect", pin))
    points = [str((rows * (2 * i + 1)) // (2 * queries) + 1) for i in range(queries)]

    def args(pos):
        return ["query", str(out), "--expect", pin, "--chrom", "1", "--start", pos, "--end", pos]

    command = [sys.executable, "-m", "biomount", "columnar", *args(points[0]), "--pinned"]
    raw, fresh_process_ms = elapsed(lambda: subprocess.check_output(command))
    fresh = json.loads(raw)
    timings = {"default": [], "pinned": [], "handle": []}
    io = []
    with columnar.open_pinned(out, expect=pin) as handle:
        for pos in points:
            reference, t = elapsed(lambda: run(*args(pos)))
            timings["default"].append(t)
            if [r["variation_id"] for r in reference["records"]] != [int(pos)]:
                raise ValueError("incorrect reference point")
            for key, f in (("pinned", lambda: run(*args(pos), "--pinned")),
                           ("handle", lambda: handle("1", int(pos), int(pos)))):
                observed, t = elapsed(f)
                timings[key].append(t)
                stats = observed.pop("verification")
                if observed != reference or stats["groups_read"] != 1 or stats["source_rechecked"]:
                    raise ValueError("point lookup or row group selection mismatch")
                if key == "pinned":
                    io.append(stats["data_bytes_read"] + stats["proof_bytes_read"])
    if fresh["records"][0]["variation_id"] != int(points[0]):
        raise ValueError("incorrect subprocess point")
    return {"python": sys.version.split()[0], "pyarrow": pyarrow.__version__, "duckdb": duckdb.__version__,
            "rows": rows, "queries": queries, "parquet_bytes": m["table"]["bytes"],
            "proof_file_bytes": (out / "records.merkle").stat().st_size,
            "source_and_index_bytes": source.stat().st_size + dataset.index.stat().st_size,
            "pinned_median_data_plus_proof_bytes": median(io), "example": fresh["verification"],
            "verify_ms": round(verify_ms, 2), "pinned_fresh_process_ms": round(fresh_process_ms, 2),
            "warm_median_ms": {k: round(median(v), 2) for k, v in timings.items()}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rows", type=int, default=100000)
    cli.add_argument("--queries", type=int, default=11)
    args = cli.parse_args()
    if not 1 <= args.queries <= args.rows <= 248956422:
        cli.error("use 1 <= queries <= rows <= GRCh38 chromosome 1 length")
    with tempfile.TemporaryDirectory() as root:
        print(json.dumps(measure(Path(root), args.rows, args.queries), indent=2))
