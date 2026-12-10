"""Measure real kernel reads of an installed BioMount gene catalog on Linux."""
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import threading
from pathlib import Path
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]


def serve(counter):
    import socket
    from biomount.server import serve_stdio

    def audit(event, args):
        if event == "socket.getaddrinfo" or (event == "socket.connect" and args[0].family in (socket.AF_INET, socket.AF_INET6)):
            with counter.open("a") as out:
                out.write(event + "\n")
    sys.addaudithook(audit)
    serve_stdio()


def family_memory(pid):
    """Sum concurrent Linux status samples for the FUSE process and its descendants (KiB)."""
    children, memory = {}, {}
    names = ("VmRSS", "RssAnon", "RssFile", "RssShmem", "VmHWM")
    for status in Path("/proc").glob("[0-9]*/status"):
        try:
            fields = dict(line.split(":", 1) for line in status.read_text().splitlines())
            ident = int(status.parent.name)
            children.setdefault(int(fields["PPid"]), []).append(ident)
            memory[ident] = {k: int(fields.get(k, "0").split()[0]) for k in names}
        except (OSError, ValueError, KeyError):
            continue
    totals = dict.fromkeys(names, 0)
    stack = [pid]
    while stack:
        proc = stack.pop()
        for key, value in memory.get(proc, {}).items():
            totals[key] += value
        stack.extend(children.get(proc, ()))
    return totals


class MemorySampler:
    def __init__(self, pid):
        self.pid = pid
        self.at_peak = {}
        self.maxima = {}
        self.done = threading.Event()
        self.thread = threading.Thread(target=self.run)

    def run(self):
        while True:
            sample = family_memory(self.pid)
            if sample["VmRSS"] >= self.at_peak.get("VmRSS", 0):
                self.at_peak = sample
            self.maxima = {k: max(v, self.maxima.get(k, 0)) for k, v in sample.items()}
            if self.done.wait(0.1):
                return

    def finish(self):
        self.done.set()
        self.thread.join()
        return {"sample_interval_s": 0.1,
                "at_peak_rss_mib": {k: round(self.at_peak[k]/1024, 1) for k in ("VmRSS", "RssAnon", "RssFile", "RssShmem")},
                "sampled_peaks_mib": {k: round(self.maxima[k]/1024, 1) for k in ("RssAnon", "RssFile")},
                "sum_process_peak_rss_mib": round(self.maxima["VmHWM"]/1024, 1)}


def run():
    from biomount.local import catalog
    path = catalog.current_catalog()
    if not path:
        raise ValueError("run data build-catalog in BIOMOUNT_DATA_DIR first")
    genes = catalog.entries(path)
    binary = Path(os.environ.get("MCPFS_FUSEFS", ROOT / "third_party/mcpfs/target/release/mcpfs-fusefs")).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        mount, counter = work / "mount", work / "internet-sockets"
        mount.mkdir()
        env = {**os.environ, "PATH": str(binary.parent) + os.pathsep + os.environ["PATH"],
               "BIOMOUNT_CACHE_DIR": str(work / "cache"), "BIOMOUNT_MODE": "open", "PYTHONPATH": str(ROOT)}
        with (work / "mount.log").open("w+") as log:
            start = time.monotonic()
            proc = subprocess.Popen([str(binary), "mount", "--catalog-budget-mib", "256", "stdio://", str(mount), "--", sys.executable,
                                     __file__, "--serve", str(counter)], env=env, stdout=log, stderr=log)
            memory = MemorySampler(proc.pid)
            memory.thread.start()
            try:
                tree = mount / "resources/bio/gene"
                while not os.path.ismount(mount) or not tree.is_dir():
                    if proc.poll() is not None or time.monotonic() - start > 60:
                        raise RuntimeError("FUSE catalog did not become ready")
                    time.sleep(.02)
                ready = time.monotonic() - start
                if len(os.listdir(tree)) != len(genes):
                    raise ValueError("incomplete mounted directory listing")
                samples = []
                for gene, size, _ in random.Random(2026).sample(genes, min(100, len(genes))):
                    record = tree / quote(gene, safe=".-_") / "record.json"
                    tick = time.monotonic()
                    content = record.read_bytes()
                    samples.append((time.monotonic() - tick) * 1000)
                    if len(content) != size or record.stat().st_size != size or json.loads(content)["gene"]["symbol"].upper() != gene:
                        raise ValueError("incorrect mounted record or advertised byte size")
                index = tree.parent / "index/genes.tsv"
                tick = time.monotonic()
                count = subprocess.check_output(["awk", "-F", "\t", "END {print NR-1}", str(index)])
                index_ms = (time.monotonic() - tick) * 1000
                if int(count) != len(genes):
                    raise ValueError("gene index row count differs from the catalog")
                symbol = genes[len(genes)//2][0]
                filters = []
                for _ in range(5):
                    tick = time.monotonic()
                    hit = subprocess.check_output(["awk", "-F", "\t", "-v", "gene=" + symbol,
                                                   'NR > 1 && $1 == gene {print $1}', str(index)], text=True)
                    filters.append((time.monotonic() - tick) * 1000)
                    if hit.strip() != symbol:
                        raise ValueError("unexpected gene index filter result")
                tick = time.monotonic()
                scan = subprocess.run(["grep", "-r", "-c", "-F", '"gene"', str(tree.parent)], stdout=subprocess.PIPE, check=True)
                elapsed = time.monotonic() - tick
                lines = scan.stdout.splitlines()
                files = sum(line.startswith(os.fsencode(tree) + b"/") for line in lines)
                attempts = len(counter.read_text().splitlines()) if counter.exists() else 0
                if files != len(genes) * 2 or len(lines) != files + 4 + len(catalog.INDEX_COLUMNS) or attempts:
                    raise ValueError(f"scan read {files} files and attempted {attempts} Internet socket operations")
                print(json.dumps({"genes": len(genes), "resource_files": files, "other_bio_files": len(lines)-files, "mount_seconds": round(ready, 3),
                                  "sample_size": len(samples), "cold_read_p95_ms": round(sorted(samples)[math.ceil(.95*len(samples))-1], 2),
                                  "genes_tsv_awk_ms": round(index_ms, 2),
                                  "warm_filter_awk_median_ms": round(statistics.median(filters), 2),
                                  "recursive_grep_seconds": round(elapsed, 2),
                                  "internet_socket_operations": attempts,
                                  **memory.finish()}, indent=2))
            except BaseException:
                log.seek(0)
                print(log.read()[-3000:], file=sys.stderr)
                raise
            finally:
                memory.finish()
                if os.path.ismount(mount):
                    subprocess.run([shutil.which("fusermount3"), "-u", "--", str(mount)], check=True)
                if proc.poll() is None:
                    proc.terminate()
                proc.wait(timeout=10)


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))
    if sys.argv[1:2] == ["--serve"]:
        serve(Path(sys.argv[2]))
    else:
        run()
