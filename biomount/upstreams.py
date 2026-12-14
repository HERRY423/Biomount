"""Isolated HTTP worker quotas and bounded in-process telemetry."""

import math
import threading
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextvars import copy_context

from .config import CONFIG, runtime_resource


class Upstreams:
    def __init__(self, workers):
        quota = max(1, min(4, workers // 4))
        limits = {"vep": quota, "gnomad": quota, "ncbi": min(3, quota)}
        limits["shared"] = max(1, workers - sum(limits.values()))
        self.pools = {k: ThreadPoolExecutor(max_workers=n, thread_name_prefix="biomount-" + k)
                      for k, n in limits.items()}
        self.limits = limits
        self.lock = threading.Lock()
        self.stats = {}

    def submit(self, source, fn, *args):
        group = {"Ensembl VEP": "vep", "gnomAD GraphQL": "gnomad"}.get(source, "shared")
        if source.startswith("NCBI "):
            group = "ncbi"
        with self.lock:
            stat = self.stats.setdefault(source, {"pool": group, "queued": 0, "in_flight": 0,
                                                  "recent": deque(maxlen=64)})
            stat["queued"] += 1

        def run():
            with self.lock:
                stat["queued"] -= 1
                stat["in_flight"] += 1
            start = time.monotonic()
            failed = True
            try:
                result = fn(*args)
                failed = False
                return result
            finally:
                with self.lock:
                    stat["in_flight"] -= 1
                    stat["recent"].append((time.monotonic() - start, failed))

        return self.pools[group].submit(copy_context().run, run)

    def status(self):
        with self.lock:
            out = {}
            for name, s in self.stats.items():
                durations = sorted(t for t, _ in s["recent"])
                n = len(durations)
                out[name] = {"pool": s["pool"], "workers": self.limits[s["pool"]], "queued": s["queued"],
                             "in_flight": s["in_flight"], "samples": n,
                             "p50_s": durations[math.ceil(.50 * n) - 1] if n else None,
                             "p95_s": durations[math.ceil(.95 * n) - 1] if n else None,
                             "error_rate": sum(bad for _, bad in s["recent"]) / n if n else None}
            return out

    def retry_after(self, sources):
        stats = self.status()
        return max(1, min(60, math.ceil(max((stats.get(s, {}).get("p50_s") or 2 for s in sources), default=2))))


class _CurrentUpstreams:
    def _current(self):
        workers = CONFIG.workers
        return runtime_resource("upstreams", workers, lambda: Upstreams(workers))

    def submit(self, source, fn, *args):
        return self._current().submit(source, fn, *args)

    def status(self):
        return self._current().status()

    def retry_after(self, sources):
        return self._current().retry_after(sources)


UPSTREAMS = _CurrentUpstreams()
