"""Opt-in persistent, batch-framed Ensembl VEP in offline mode (Linux)."""
import atexit
import hashlib
import json
import os
import re
import select
import shutil
import subprocess
import threading
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor, TimeoutError
from contextlib import contextmanager
from contextvars import ContextVar
from pathlib import Path

from ..config import CONFIG
from ..fetch import LocalMiss, Pending, current
from ..local_knowledge import observe
from ..storage import atomic_json
from . import _hash, _stamp

WORKER = Path(__file__).with_name("vep_worker.pl")
_engines = {}
_lock = threading.Lock()


def _cache_path(spec):
    return Path(spec["cache_dir"]) / "homo_sapiens" / f"{spec['release']}_{spec['assembly']}"


def _transcript_regions(spec):
    regions = {}
    for directory in _cache_path(spec).iterdir():
        chrom = directory.name.upper().removeprefix("CHR")
        if not re.fullmatch(r"(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT|M)", chrom) or not directory.is_dir():
            continue
        intervals = []
        for entry in directory.glob("*-*.gz"):
            match = re.fullmatch(r"([0-9]+)-([0-9]+)\.gz", entry.name)
            if match:
                intervals.append(tuple(map(int, match.groups())))
        merged = []
        for start, end in sorted(intervals):
            if merged and start <= merged[-1][1] + 1:
                merged[-1][1] = max(end, merged[-1][1])
            else:
                merged.append([start, end])
        if merged:
            regions["MT" if chrom == "M" else chrom] = merged
    return regions


def covers(spec, chrom, pos, length):
    regions = spec.get("transcript_regions")
    return regions is None or any(lo <= pos and pos+length-1 <= hi for lo, hi in regions.get(chrom, []))


def _fingerprint(spec):
    folder = _cache_path(spec)
    fasta = Path(spec["fasta"])
    files = [("cache/" + p.relative_to(folder).as_posix(), p) for p in sorted(folder.rglob("*")) if p.is_file()]
    files += [("fasta", fasta), ("fasta.fai", Path(str(fasta) + ".fai"))]
    if fasta.suffix in (".gz", ".bgz"):
        files.append(("fasta.gzi", Path(str(fasta) + ".gzi")))
    h = hashlib.sha256()
    for label, path in files:
        h.update(json.dumps([label, _hash(path)], separators=(",", ":")).encode() + b"\n")
    return h.hexdigest()


def configure(assembly, release, cache_dir, fasta, image):
    if not re.fullmatch(r"[1-9][0-9]{0,3}", release):
        raise ValueError("VEP cache release must be a positive release number")
    spec = {"assembly": assembly, "release": release, "cache_dir": str(cache_dir.resolve()), "fasta": str(fasta.resolve())}
    info = _cache_path(spec) / "info.txt"
    fields = dict(line.split("\t", 1) for line in info.read_text().splitlines() if "\t" in line and not line.startswith("#"))
    if fields.get("species") != "homo_sapiens" or fields.get("assembly") != assembly:
        raise ValueError("VEP cache metadata must match homo_sapiens and the requested assembly")
    if image:
        if image.startswith("-"):
            raise ValueError("invalid Docker image reference")
        proc = subprocess.run(["docker", "image", "inspect", "--format", "{{.Id}}", image], capture_output=True, text=True)
        value = proc.stdout.strip()
        if proc.returncode or not re.fullmatch(r"sha256:[0-9a-f]{64}", value):
            raise ValueError("VEP image is not installed locally")
        spec["image"] = value
    opts = dict.fromkeys(("offline", "cache", "hgvs", "canonical", "symbol", "variant_class", "numbers",
                          "af_gnomade", "af_gnomadg", "check_existing", "check_ref", "no_stats", "quiet",
                          "no_escape", "safe"), 1)
    if assembly == "GRCh38":
        opts["mane"] = 1
    for key in ("sift", "polyphen"):
        if fields.get(key):
            opts[key] = "b"
    spec["options"] = {**opts, "species": "homo_sapiens", "assembly": assembly, "cache_version": int(release), "format": "vcf"}
    spec["transcript_regions"] = _transcript_regions(spec)
    if not spec["transcript_regions"]:
        raise ValueError("VEP cache contains no primary-chromosome transcript interval files")
    spec["inputs_sha256"] = _fingerprint(spec)
    spec["stamps"] = [list(_stamp(p)) for p in (info, fasta, Path(str(fasta) + ".fai"))]
    engine = Engine(spec)
    try:
        spec["engine_version"] = engine.start()
    except LocalMiss as exc:
        raise ValueError(str(exc)) from None
    finally:
        engine.stop()
        engine.pool.shutdown()
    directory = CONFIG.data_dir / "vep" / assembly
    directory.mkdir(parents=True, exist_ok=True)
    atomic_json(directory / "active.json", spec)
    return provenance(spec)


def provenance(spec):
    return {"engine": "Ensembl VEP", "version": spec["engine_version"], "cache_version": spec["release"],
            "assembly": spec["assembly"], "plugins": [], "options": {**spec["options"], "output_format": "json"},
            "inputs_sha256": spec["inputs_sha256"], "container_image": spec.get("image")}


_pinned_workers = ContextVar("biomount_frozen_vep_workers", default=None)


def _worker_selection(assembly):
    pointer = CONFIG.data_dir / "vep" / assembly / "active.json"
    try:
        return json.loads(pointer.read_bytes())
    except FileNotFoundError:
        return None


@contextmanager
def pin_workers(assemblies):
    token = _pinned_workers.set({assembly: _worker_selection(assembly) for assembly in assemblies})
    try:
        yield
    finally:
        _pinned_workers.reset(token)


def configured(assembly, *, maintenance=False):
    if not maintenance and not CONFIG.restricted and CONFIG.prefer == "remote":
        return None
    pins = _pinned_workers.get()
    spec = pins[assembly] if pins is not None and assembly in pins else _worker_selection(assembly)
    if spec is None:
        return None
    if spec["assembly"] != assembly:
        raise ValueError("wrong assembly in local VEP configuration")
    fasta = Path(spec["fasta"])
    if spec["stamps"] != [list(_stamp(p)) for p in (_cache_path(spec) / "info.txt", fasta, Path(str(fasta) + ".fai"))]:
        raise ValueError("local VEP inputs changed; verify and reconfigure the worker")
    if "transcript_regions" not in spec:
        spec["transcript_regions"] = _transcript_regions(spec)
    return spec


class Engine:
    def __init__(self, spec):
        self.spec = spec
        self.proc = None
        self.pool = ThreadPoolExecutor(1, thread_name_prefix="biomount-vep")
        self.jobs = OrderedDict()
        self.lock = threading.Lock()

    def _read(self):
        if not select.select([self.proc.stdout], [], [], 120)[0]:
            raise LocalMiss("Local VEP exceeded its worker timeout.")
        line = self.proc.stdout.readline()
        if not line:
            raise LocalMiss("Local VEP exited. Check the cache, FASTA index and Ensembl Perl installation.")
        return json.loads(line)

    def start(self):
        spec = self.spec
        cache, fasta = Path(spec["cache_dir"]), Path(spec["fasta"])
        if spec.get("image"):
            # Bind just this cache release, the indexed FASTA and the worker.
            inner_cache = "/vep-cache/homo_sapiens/" + _cache_path(spec).name
            dest = "/vep-fasta/" + fasta.name
            mounts = [(_cache_path(spec), inner_cache), (WORKER, "/worker.pl"), (fasta, dest)]
            for suffix in (".fai", ".gzi"):
                sidecar = Path(str(fasta) + suffix)
                if sidecar.is_file():
                    mounts.append((sidecar, dest + suffix))
            cmd = ["docker", "run", "--rm", "-i", "--pull", "never", "--network", "none", "--read-only",
                   "--tmpfs", "/tmp", "--user", f"{os.getuid()}:{os.getgid()}", "--entrypoint", "perl"]
            for source, target in mounts:
                cmd += ["--volume", str(source) + ":" + target + ":ro"]
            cmd += [spec["image"], "/worker.pl", "/vep-cache", dest]
        else:
            cmd = [shutil.which("perl") or "perl", str(WORKER), str(cache), str(fasta)]
        self.proc = subprocess.Popen([*cmd, json.dumps(spec["options"])], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL)
        version = self._read().get("ready")
        if not version or (spec.get("engine_version") and version != spec["engine_version"]):
            raise LocalMiss("Unexpected Ensembl VEP engine version.")
        return version

    def stop(self):
        if self.proc is not None:
            try:
                self.proc.stdin.close()
            except BrokenPipeError:
                pass
            try:
                self.proc.wait(timeout=3)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait()
            self.proc.stdout.close()
            self.proc = None

    def exchange(self, lines):
        try:
            if self.proc is None:
                self.start()
            self.proc.stdin.write(json.dumps(lines).encode() + b"\n")
            self.proc.stdin.flush()
            result = self._read()
            if not isinstance(result, list) or any(not isinstance(r, dict) for r in result):
                raise ValueError("invalid local VEP output")
            return result
        except (OSError, ValueError):
            self.stop()
            raise LocalMiss("Local VEP could not complete this batch; check the installed engine and inputs.") from None
        except Exception:
            self.stop()
            raise

    def submit(self, lines):
        key = tuple(lines)
        with self.lock:
            if key not in self.jobs:
                if len(self.jobs) >= 16:
                    stale = next((k for k, work in self.jobs.items() if work.done()), None)
                    if stale is None:
                        raise Pending(["local Ensembl VEP"])
                    del self.jobs[stale]
                self.jobs[key] = self.pool.submit(self.exchange, lines)
            job = self.jobs[key]
            self.jobs.move_to_end(key)
            return job

    def result(self, lines, job):
        try:
            return job.result(timeout=current().remaining())
        except TimeoutError:
            raise Pending(["local Ensembl VEP"]) from None
        except Exception:
            with self.lock:
                if self.jobs.get(tuple(lines)) is job:
                    del self.jobs[tuple(lines)]
            raise


def annotate(spec, lines):
    key = (str(CONFIG.data_dir), spec["assembly"])
    with _lock:
        engine = _engines.get(key)
        if engine is None or engine.spec != spec:
            if engine:
                engine.pool.submit(engine.stop)
                engine.pool.shutdown(wait=False)
            engine = _engines[key] = Engine(spec)
        job = engine.submit(lines)
    records = engine.result(lines, job)
    observe("Ensembl VEP", "https://www.ensembl.org/info/docs/tools/vep/", "offline annotation batch", records,
            local_vep=provenance(spec))
    return records


@atexit.register
def stop_workers():
    for engine in _engines.values():
        engine.pool.shutdown()
        engine.stop()
