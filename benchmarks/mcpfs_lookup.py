"""Compare two VFS discovery modes on one disposable synthetic HGNC catalog."""
import argparse
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def run(binary, genes, pairs):
    with tempfile.TemporaryDirectory() as work:
        tsv = Path(work) / "synthetic.tsv"
        with tsv.open("w") as out:
            out.write("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tlocus_group\n")
            for index in range(1, genes+1):
                out.write(f"SYN{index:06d}\tSynthetic {index}\tHGNC:{index}\t{index}\t\tprotein-coding gene\n")
        env = {"HOME": work, "PATH": os.environ["PATH"], "BIOMOUNT_MODE": "offline",
               "BIOMOUNT_DATA_DIR": str(Path(work) / "data"), "BIOMOUNT_GENES": "SYN000001"}
        cli = [sys.executable, "-m", "biomount", "--mode", "offline"]
        for args in (["install", "hgnc", "--input", tsv, "--source-url", "https://example.org/hgnc",
                      "--release", "synthetic"], ["build-catalog"]):
            subprocess.run([*cli, "data", *args], cwd=ROOT, env=env, timeout=180, stdout=subprocess.DEVNULL, check=True)
        rows = []
        for pair in range(pairs):
            for lazy in ((False, True) if pair % 2 == 0 else (True, False)):
                args = [binary, *cli, "serve"]
                if lazy:
                    args.append("--dynamic")
                item = json.loads(subprocess.check_output(
                    args, cwd=ROOT, timeout=120, env={**env, **({"MCPFS_DYNAMIC": "1"} if lazy else {})}))
                if item["listed_symbols"] != (0 if lazy else genes):
                    raise ValueError("unexpected enumeration")
                rows.append(dict(pair=pair, mode="dynamic" if lazy else "static", **item))
        if len({r["sha256"] for r in rows}) != 1:
            raise ValueError("the two modes did not return identical bytes")
        summary = {mode: {key: median(r[key] for r in rows if r["mode"] == mode)
                          for key in ("connect_ms", "first_read_ms")} for mode in ("static", "dynamic")}
        return {"genes": genes, "pairs": pairs, "medians": summary, "runs": rows, "kernel_mount": False,
                "fixture": "generated HGNC-shaped TSV, fresh server each time, OS caches retained"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("--genes", type=int, default=20_000)
    parser.add_argument("--pairs", type=int, default=6)
    opts = parser.parse_args()
    if not 1 <= opts.genes <= 50_000 or not 1 <= opts.pairs <= 100:
        parser.error("use 1–50000 genes and 1–100 pairs")
    print(json.dumps(run(opts.probe.resolve(), opts.genes, opts.pairs), indent=2))
