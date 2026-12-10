"""Measure a fresh offline Biomount + BioMCP kernel mount with an installed VEP cache."""
import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def measure(symbol, variant, build):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        mount = work / "mount"
        env = {**os.environ, "BIOMOUNT_CACHE_DIR": str(work / "cache"), "BIOMOUNT_PYTHON": sys.executable}
        with (work / "server.log").open("w+") as log:
            start = time.monotonic()
            proc = subprocess.Popen([ROOT / "scripts/mount.sh", mount, "--mode", "offline", "--govern-peers", "--with-biomcp"],
                                    cwd=ROOT, env=env, stdout=log, stderr=log)
            try:
                while not os.path.ismount(mount):
                    if proc.poll() is not None or time.monotonic() - start > 60:
                        raise RuntimeError("federated mount failed")
                    time.sleep(.03)
                mounted = time.monotonic() - start
                core = mount / "core"
                assert (mount / "wide/tools/search").is_file()
                index = core / "resources/bio/index/genes.tsv"
                scans = []
                for _ in range(6):
                    tick = time.monotonic()
                    hit = subprocess.check_output(["awk", "-F", "\t", "-v", "gene=" + symbol,
                                                   "$1 == gene {print $2}", index], timeout=15)
                    scans.append((time.monotonic() - tick) * 1000)
                    if not hit.strip():
                        raise ValueError("gene missing from the installed materialized catalog")
                status = core / "resources/bio/about/status.json"
                while True:
                    state = json.loads(status.read_bytes())["vep_workers"].get(build, {}).get("state")
                    if state == "ready":
                        break
                    if state == "failed" or time.monotonic() - start > 150:
                        raise RuntimeError("local VEP did not become ready")
                    time.sleep(.1)
                ready = time.monotonic() - start
                tick = time.monotonic()
                pending = 0
                while True:
                    query = subprocess.run([core / "tools/variant_annotate", "--build", build, "--variant", variant],
                                           env=env, capture_output=True, timeout=10)
                    if query.returncode == 0:
                        break
                    if b"BIOMOUNT_PENDING" not in query.stdout + query.stderr or time.monotonic() - tick > 120:
                        raise RuntimeError("mounted annotation failed")
                    pending += 1
                    time.sleep(1)
                latency = (time.monotonic() - tick) * 1000
                rows = json.loads(query.stdout)["results"]
                lookup = [core / "tools/gene_lookup", "--gene", symbol]
                sizes = {view: len(subprocess.check_output([*lookup, "--view", view], env=env, timeout=10))
                         for view in ("full", "compact")}
                return {"genes": len(index.read_bytes().splitlines()) - 1, "mount_s": round(mounted, 3),
                        "first_awk_ms": round(scans[0], 2), "repeat_awk_median_ms": round(statistics.median(scans[1:]), 2),
                        "ready_observed_s": round(ready, 3), "first_vep_ms": round(latency, 2), "pending": pending,
                        "annotation_status": [row["annotation_status"] for row in rows], "gene_output_bytes": sizes}
            except BaseException:
                log.seek(0)
                print(log.read()[-3000:], file=sys.stderr)
                raise
            finally:
                if os.path.ismount(mount):
                    subprocess.run([shutil.which("fusermount3"), "-u", "--", mount], check=True)
                if proc.poll() is None:
                    proc.terminate()
                proc.wait(timeout=15)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gene", default="HBB")
    parser.add_argument("--variant", required=True)
    parser.add_argument("--build", choices=("GRCh37", "GRCh38"), default="GRCh38")
    opts = parser.parse_args()
    print(json.dumps(measure(opts.gene, opts.variant, opts.build), indent=2))
