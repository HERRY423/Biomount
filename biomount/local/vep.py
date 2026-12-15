"""Opt-in persistent, batch-framed Ensembl VEP in offline mode (Linux)."""
import atexit
import hashlib
import json
import os
import re
import select
import shutil
import subprocess
import tempfile
import socket
import threading
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor, TimeoutError
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path

from ..config import CONFIG, runtime_pin, runtime_resource, scoped, submit_runtime
from ..fetch import LocalMiss, Pending, current
from ..local_knowledge import observe
from ..storage import atomic_json
from . import _hash, _stamp, _verified_index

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


def _panel_regions(spec):
    # Whole-genome releases stay demand-paged.
    regions = spec.get("transcript_regions", {})
    span = sum(end - start + 1 for intervals in regions.values() for start, end in intervals)
    return regions if span <= 4_000_000 else {}


def _input_files(spec):
    folder = _cache_path(spec)
    fasta = Path(spec["fasta"])
    files = [("cache/" + p.relative_to(folder).as_posix(), p) for p in sorted(folder.rglob("*")) if p.is_file()]
    files += [("fasta", fasta), ("fasta.fai", Path(str(fasta) + ".fai"))]
    if fasta.suffix in (".gz", ".bgz"):
        files.append(("fasta.gzi", Path(str(fasta) + ".gzi")))
    return files


def _fingerprint(spec):
    h = hashlib.sha256()
    for label, path in _input_files(spec):
        h.update(json.dumps([label, _hash(path)], separators=(",", ":")).encode() + b"\n")
    return h.hexdigest()


def input_stamp(spec):
    """Include every cache shard, even when its enclosing directory and info.txt are unchanged."""
    h = hashlib.sha256()
    for label, path in _input_files(spec):
        h.update(json.dumps([label, _stamp(path)], separators=(",", ":")).encode() + b"\n")
    return h.hexdigest()


@lru_cache(maxsize=8)
def _check_registered_inputs(cache_dir, release, assembly, fasta, expected, stamp):
    spec = {"cache_dir": cache_dir, "release": release, "assembly": assembly, "fasta": fasta}
    if _fingerprint(spec) != expected or input_stamp(spec) != stamp:
        raise ValueError("local VEP cache or FASTA differs from its registered digest")


def freeze_stamp(spec):
    stamp = input_stamp(spec)
    if spec.get("input_tree_stamp") != stamp:
        _check_registered_inputs(spec["cache_dir"], spec["release"], spec["assembly"], spec["fasta"], spec["inputs_sha256"], stamp)
    _verify_sif(spec)
    return stamp


def _select_runtime(runtime, image):
    if runtime not in ("auto", "native", "docker", "podman", "apptainer", "singularity"):
        raise ValueError("unknown VEP runtime")
    if not image:
        if runtime not in ("native", "auto"):
            raise ValueError("the selected container runtime requires --image")
        return {"runtime": "native"}
    if runtime == "native" or image.startswith("-") or "://" in image:
        raise ValueError("supply a local OCI image name/ID or a local SIF file")
    if runtime in ("apptainer", "singularity") or (runtime == "auto" and image.lower().endswith(".sif")):
        sif = Path(image).expanduser().resolve()
        if not sif.is_file() or sif.suffix.lower() != ".sif":
            raise ValueError("the Apptainer/Singularity image must be a local .sif file")
        candidates = ("apptainer", "singularity") if runtime == "auto" else (runtime,)
        selected = next((r for r in candidates if shutil.which(r)), None)
        if not selected:
            raise ValueError("install the selected Apptainer/Singularity runtime on this node")
        return {"runtime": selected, "sif": str(sif), "image": _hash(sif)}
    for candidate in (("docker", "podman") if runtime == "auto" else (runtime,)):
        if not shutil.which(candidate):
            continue
        proc = subprocess.run([candidate, "image", "inspect", "--format", "{{.Id}}", image],
                              capture_output=True, text=True)
        value = proc.stdout.strip().removeprefix("sha256:")
        if not proc.returncode and re.fullmatch("[0-9a-f]{64}", value):
            return {"runtime": candidate, "image": "sha256:" + value}
    raise ValueError("VEP image not found in the selected local Docker/Podman store")


SIF_RUNTIMES = {"apptainer", "singularity"}
SIF_NETWORK = {"userns": ["--userns"], "fakeroot": ["--fakeroot"], "site-net": [], "node-offline": []}


def _isolation(spec):
    runtime = _runtime(spec)
    if runtime in SIF_RUNTIMES:
        return spec.get("isolation", "site-net")  # Existing registrations used --net --network none.
    return "oci-network-none" if runtime in {"docker", "podman"} else "vep-offline"


def _check_worker(spec, handshake):
    method = _isolation(spec)
    if method == "vep-offline":
        return
    interfaces = handshake.get("external_interfaces")
    if type(interfaces) is not int or interfaces < 0:
        raise LocalMiss("Could not inspect network interfaces inside the VEP worker")
    if method == "node-offline":
        if spec.get("attested_node") != socket.gethostname():
            raise LocalMiss("Node offline attestation is for a different host; reconfigure on this compute node")
    elif interfaces or not handshake.get("netns") or handshake["netns"] == os.readlink("/proc/self/ns/net"):
        raise LocalMiss("VEP worker does not have a separate network namespace with only loopback")
    return interfaces


def _exercise(spec):
    engine = Engine(spec)
    try:
        with tempfile.TemporaryFile() as diagnostic:
            try:
                version = engine.start(stderr=diagnostic)
                if engine.external_interfaces is not None:
                    spec["external_interfaces"] = engine.external_interfaces
                return version
            except (OSError, LocalMiss) as exc:
                diagnostic.seek(0)
                message = diagnostic.read(8192).lower()
                if any(word in message for word in (b"fakeroot", b"user namespace", b"userns", b"requires root", b"not permitted")):
                    raise ValueError("runtime denied namespace creation (userns/fakeroot or site permissions)") from None
                raise ValueError(str(exc)) from None
    finally:
        engine.stop()
        engine.pool.shutdown()


def verify_worker(spec):
    if _fingerprint(spec) != spec["inputs_sha256"]:
        raise ValueError("local VEP cache or FASTA digest mismatch")
    _exercise(spec)


def configure(assembly, release, cache_dir, fasta, image, runtime="auto", isolation="auto"):
    if not re.fullmatch(r"[1-9][0-9]{0,3}", release):
        raise ValueError("VEP cache release must be a positive release number")
    spec = {"assembly": assembly, "release": release, "cache_dir": str(cache_dir.resolve()), "fasta": str(fasta.resolve())}
    info = _cache_path(spec) / "info.txt"
    fields = dict(line.split("\t", 1) for line in info.read_text().splitlines() if "\t" in line and not line.startswith("#"))
    if fields.get("species") != "homo_sapiens" or fields.get("assembly") != assembly:
        raise ValueError("VEP cache metadata must match homo_sapiens and the requested assembly")
    spec.update(_select_runtime(runtime, image))
    if isolation != "auto" and (_runtime(spec) not in SIF_RUNTIMES or isolation not in SIF_NETWORK):
        raise ValueError("--isolation applies to Apptainer/Singularity images")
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
    spec["input_tree_stamp"] = input_stamp(spec)
    spec["inputs_sha256"] = _fingerprint(spec)
    spec["stamps"] = [list(_stamp(p)) for p in (info, fasta, Path(str(fasta) + ".fai"))]
    if _runtime(spec) in SIF_RUNTIMES:
        strategies = ("userns", "fakeroot", "site-net") if isolation == "auto" else (isolation,)
        failures = []
        for method in strategies:
            spec["isolation"] = method
            if method == "node-offline":
                spec["attested_node"] = socket.gethostname()
            try:
                spec["engine_version"] = _exercise(spec)
                break
            except ValueError as exc:
                failures.append(f"{method}: {exc}")
        else:
            raise ValueError("; ".join(failures) + ". Ask the site to enable network namespaces, or use "
                             "--isolation node-offline only on a compute node with site-enforced egress blocking.")
    else:
        spec["engine_version"] = _exercise(spec)
    if spec["input_tree_stamp"] != input_stamp(spec):
        raise ValueError("local VEP inputs changed during configuration")
    directory = CONFIG.data_dir / "vep" / assembly
    directory.mkdir(parents=True, exist_ok=True)
    atomic_json(directory / "active.json", spec)
    return provenance(spec)


def provenance(spec):
    method = _isolation(spec)
    assurance = "namespace-verified" if spec.get("external_interfaces") == 0 else "configured"
    if method == "node-offline":
        assurance = "site-attested"
    elif method == "vep-offline":
        assurance = "application-only"
    return {"engine": "Ensembl VEP", "version": spec["engine_version"], "cache_version": spec["release"],
            "assembly": spec["assembly"], "plugins": [], "options": {**spec["options"], "output_format": "json"},
            "inputs_sha256": spec["inputs_sha256"], "container_image": spec.get("image"),
            "runtime": _runtime(spec), "network_isolation": method, "network_assurance": assurance,
            "external_interfaces": spec.get("external_interfaces"),
            **({"attested_node": spec["attested_node"]} if method == "node-offline" else {})}


def _runtime(spec):
    return spec.get("runtime", "docker" if spec.get("image") else "native")


def _verify_sif(spec):
    if spec.get("sif"):
        sif = Path(spec["sif"])
        _verified_index(sif, spec["image"], _stamp(sif))


_pinned_workers = runtime_pin("biomount_frozen_vep_workers", default=None)


def _worker_selection(assembly):
    pointer = CONFIG.data_dir / "vep" / assembly / "active.json"
    try:
        return json.loads(pointer.read_bytes())
    except FileNotFoundError:
        return None


@contextmanager
def pin_workers(assemblies):
    selections = dict(_pinned_workers.get() or {})
    for assembly in assemblies:
        if assembly not in selections:
            selections[assembly] = _worker_selection(assembly)
    token = _pinned_workers.set(selections)
    try:
        yield selections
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
    _verify_sif(spec)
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
        self.state = "starting"
        self.completed = 0
        self.external_interfaces = None
        self.warmup = None

    def _read(self):
        if not select.select([self.proc.stdout], [], [], 120)[0]:
            raise LocalMiss("Local VEP exceeded its worker timeout.")
        line = self.proc.stdout.readline()
        if not line:
            raise LocalMiss(f"Local VEP ({_runtime(self.spec)}) exited. Check the cache, indexed FASTA, "
                            "Ensembl Perl installation and container bind/network permissions.")
        return json.loads(line)

    def command(self, warm=False):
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
            if any(any(c in str(source) for c in ":,\n") for source, _ in mounts):
                raise ValueError("VEP bind paths cannot contain a colon, comma or newline")
            runtime = _runtime(spec)
            if runtime in SIF_RUNTIMES:
                method = _isolation(spec)
                if method not in SIF_NETWORK:
                    raise ValueError("unknown registered SIF isolation method")
                if method == "node-offline" and spec.get("attested_node") != socket.gethostname():
                    raise ValueError("node-offline requires attestation on this host")
                cmd = [runtime, "exec", "--containall", "--cleanenv", "--no-mount", "hostfs,bind-paths,cwd", *SIF_NETWORK[method]]
                if method != "node-offline":
                    cmd.extend(("--net", "--network", "none"))
                bind = "--bind"
                program = [spec["sif"], "perl"]
            else:
                user = f"{os.getuid()}:{os.getgid()}"
                cmd = [runtime, "run", "--rm", "-i", "--pull", "never", "--network", "none", "--read-only",
                       "--tmpfs", "/tmp", "--entrypoint", "perl"]
                if runtime == "podman" and os.getuid() != 0:
                    # Inside this user namespace 0 is the invoking host user, even on
                    # single-ID HPC accounts. Keep their read access to private cache files.
                    cmd.extend(("--userns=keep-id:uid=0,gid=0", "--cap-drop=ALL", "--security-opt=no-new-privileges"))
                    user = "0:0"
                cmd.extend(("--user", user))
                bind = "--volume"
                program = [spec["image"].removeprefix("sha256:") if runtime == "podman" else spec["image"]]
            for source, target in mounts:
                cmd += [bind, str(source) + ":" + target + ":ro"]
            cmd += [*program, "/worker.pl", "/vep-cache", dest]
        else:
            cmd = [shutil.which("perl") or "perl", str(WORKER), str(cache), str(fasta)]
        return [*cmd, json.dumps(spec["options"]), json.dumps(_panel_regions(spec) if warm else {})]

    def start(self, warm=False, *, stderr=subprocess.DEVNULL):
        if self.proc is not None and self.proc.poll() is None:
            return self.spec["engine_version"]
        self.stop()
        self.state = "starting"
        try:
            _verify_sif(self.spec)
            self.proc = subprocess.Popen(self.command(warm), stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                         stderr=stderr)
            regions = _panel_regions(self.spec) if warm else {}
            if regions:
                from ..reference import preverify_local
                try:
                    preverify_local(self.spec["assembly"], regions, 256 * 1024 * 1024)
                except (ValueError, OSError):
                    # The actual allele read still verifies its reference and reports any error.
                    pass
            handshake = self._read()
            self.external_interfaces = _check_worker(self.spec, handshake)
            version = handshake.get("ready")
            if not version or (self.spec.get("engine_version") and version != self.spec["engine_version"]):
                raise LocalMiss("Unexpected Ensembl VEP engine version.")
        except Exception:
            self.stop()
            self.state = "failed"
            raise
        self.state = "ready"
        return version

    def prewarm(self):
        with self.lock:
            if self.warmup is None:
                self.warmup = submit_runtime(self.pool, self.start, True)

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
            self.state = "stopped"

    def exchange(self, lines):
        try:
            if self.proc is None or self.proc.poll() is not None:
                self.start()
            self.proc.stdin.write(json.dumps(lines).encode() + b"\n")
            self.proc.stdin.flush()
            result = self._read()
            if not isinstance(result, list) or any(not isinstance(r, dict) for r in result):
                raise ValueError("invalid local VEP output")
            self.completed += 1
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
                self.jobs[key] = submit_runtime(self.pool, self.exchange, lines)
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


def _retire(engines):
    for engine in engines.values():
        engine.pool.submit(engine.stop)
        engine.pool.shutdown(wait=False)
    engines.clear()


def _workers():
    return runtime_resource("vep", None, dict, close=_retire) if scoped() else _engines


def _engine(spec):
    # Callers hold _lock through scheduling so replacement cannot close the chosen pool.
    key = (str(CONFIG.data_dir), spec["assembly"])
    workers = _workers()
    engine = workers.get(key)
    if engine is None or engine.spec != spec:
        if engine:
            engine.pool.submit(engine.stop)
            engine.pool.shutdown(wait=False)
        engine = workers[key] = Engine(spec)
    return engine


def prewarm(assemblies):
    for assembly in assemblies:
        try:
            spec = configured(assembly)
            if spec:
                with _lock:
                    _engine(spec).prewarm()
        except (OSError, ValueError, KeyError):
            # A broken optional registration is diagnosed on use; other resources still mount.
            continue


def worker_status():
    with _lock:
        return {assembly: {"state": engine.state, "batches": engine.completed}
                for (directory, assembly), engine in _workers().items() if directory == str(CONFIG.data_dir)}


def annotate(spec, lines):
    with _lock:
        engine = _engine(spec)
        job = engine.submit(lines)
    records = engine.result(lines, job)
    observe("Ensembl VEP", "https://www.ensembl.org/info/docs/tools/vep/", "offline annotation batch", records,
            local_vep=provenance({**spec, "external_interfaces": engine.external_interfaces}))
    return records


@atexit.register
def stop_workers():
    with _lock:
        workers = _workers()
        engines = list(workers.values())
        workers.clear()
    for engine in engines:
        engine.pool.shutdown()
        engine.stop()
