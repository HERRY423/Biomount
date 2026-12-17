"""Content-addressed, offline-readable evidence directories."""

from __future__ import annotations

import base64
import hashlib
import json
import re
import tempfile
import threading
from dataclasses import replace
from datetime import datetime, timezone
from functools import cached_property
from pathlib import Path
from uuid import uuid4
from urllib.parse import urlsplit

from . import __version__, execution, policy, scientific
from .config import CONFIG
from .fetch import LocalMiss, NotFound, start_call
from .drift_capture import enrich, entity_identity
from .projects import JSON, PROJECT_FORMAT, WINDOWS_DEVICES, Project, acquire, json_bytes, render
from .resources import SKILLS, ResourceNotFound, list_skills
from .sources import usage_notices

FORMAT = "biomount.snapshot.v1"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _observed_versions(lock, by_record):
    """Check every record against the pinned local inputs and against its peers."""
    datasets, providers, inherited = {}, {}, {}

    def check(versions, archived=False):
        for name, value in versions.get("datasets", {}).items():
            if name in lock["datasets"]:
                expected = lock["datasets"][name]
            elif archived:
                expected = inherited.setdefault(name, value)
            elif isinstance(value, dict) and set(value) == {"release"}:
                # A provider can report a release tag without using the local registry.
                expected = datasets.setdefault(name, value)
            else:
                raise ValueError(f"unlocked dataset in frozen record: {name}")
            if value != expected:
                raise ValueError(f"record differs from project release lock: {name}")
        for name, value in versions.items():
            if value is not None and name.endswith(("_release", "_last_update", "_version")):
                if isinstance(value, list) or value != providers.setdefault(name, value):
                    raise ValueError(f"inconsistent provider version during freeze: {name}")
        if not archived and versions.get("local_vep") is not None and versions["local_vep"] != lock["vep"]:
            raise ValueError("VEP record differs from project release lock")
        if not archived and "analysis_rules" in lock:
            cv_key = "registered_clinvar_counts_sha256" if "clinvar" in versions.get("datasets", {}) else "clinvar_counts_source_sha256"
            for field, key in (("gene_catalog_sha256", "gene_catalog_sha256"), ("layer0_snapshot_id", "layer0_snapshot_id"),
                               ("clinvar_variant_summary_tsv_sha256", cv_key)):
                if field in versions and versions[field] != lock.get(key):
                    raise ValueError(f"{field} differs from project release lock")
            if "local_gene_catalog_sha256" in versions:
                files = versions.get("datasets", {}).get("hgnc", {}).get("files", {})
                hgnc = next(iter(files.values())).removeprefix("sha256:") if files else lock["fallback_gene_table_sha256"]
                if versions["local_gene_catalog_sha256"] != hgnc:
                    raise ValueError("gene identity source differs from project release lock")
        if versions.get("reference_assembly", lock["assembly"]) != lock["assembly"]:
            raise ValueError("record assembly differs from project release lock")
        for prior in versions.get("layer0_record_versions", {}).values():
            check(prior, archived=True)

    for versions in by_record.values():
        check(versions)
    if any(datasets[k] != inherited[k] for k in datasets.keys() & inherited.keys()):
        raise ValueError("inherited dataset differs from observed project releases")
    return {"datasets": datasets, "providers": providers, "inherited_datasets": inherited}


def safe_path(root: Path, relative: str) -> Path:
    parts = relative.split("/")
    for part in parts:
        if (not re.fullmatch(r"[A-Za-z0-9_.-]+", part) or part.endswith(".")
                or part.split(".")[0].upper() in WINDOWS_DEVICES):
            raise ValueError(f"invalid snapshot path: {relative!r}")
    path = root.joinpath(*parts)
    if path.resolve() != path:
        raise ValueError(f"snapshot path contains a link: {relative!r}")
    return path


class FrozenResources:
    def mcp_contents(self, uri):
        mime, data = self.read_uri(uri)
        if mime == "application/octet-stream":
            payload = {"blob": base64.b64encode(data).decode("ascii")}
        else:
            payload = {"text": data.decode("utf-8")}
        return {"contents": [{"uri": uri, "mimeType": mime, **payload}]}


class Snapshot(FrozenResources):
    entrypoint = "evidence.json"

    def __init__(self, directory, expected=None):
        self.root = Path(directory).resolve()
        self.raw_manifest = safe_path(self.root, "manifest.json").read_bytes()
        manifest = json.loads(self.raw_manifest)
        if not isinstance(manifest, dict) or manifest.get("format") != FORMAT:
            raise ValueError("unsupported snapshot manifest format")
        identity = dict(manifest)
        self.id = identity.pop("snapshot_id", None)
        if (self.id != digest(json_bytes(identity)) or self.raw_manifest != json_bytes(manifest)
                or (re.fullmatch("[0-9a-f]{64}", self.root.name) and self.root.name != self.id)
                or (expected is not None and self.id != expected)):
            raise ValueError("snapshot manifest digest mismatch")
        self.manifest = manifest
        self.files = manifest["files"]
        if not isinstance(self.files, dict) or "manifest.json" in self.files:
            raise ValueError("invalid snapshot file index")
        for name, meta in self.files.items():
            safe_path(self.root, name)
            if (not isinstance(meta, dict) or not re.fullmatch("[0-9a-f]{64}", str(meta.get("sha256")))
                    or not isinstance(meta.get("size"), int) or meta["size"] < 0
                    or not isinstance(meta.get("mime_type"), str)):
                raise ValueError(f"invalid file metadata: {name}")
        self.prefix = f"bio://snapshot/{self.id}/"

    @cached_property
    def contains_sample_data(self):
        return bool(self.manifest.get("contains_sample_data") or self.manifest.get("sample_inputs_redacted")
                    or json.loads(self.read("project.json")[1]).get("sample_derived"))

    @cached_property
    def _evidence_by_sha(self):
        paths = {}
        for path in self.manifest["evidence"]:
            key = "sha256:" + self.files[path]["sha256"]
            paths[key] = None if key in paths else path
        return paths

    def evidence_path(self, ref):
        """Resolve only unambiguous, verified evidence references."""
        if isinstance(ref, str) and ref in self.manifest["evidence"]:
            return ref
        return self._evidence_by_sha.get(ref) if isinstance(ref, str) else None

    def read(self, path):
        if re.fullmatch(r"sha256:[a-f0-9]{64}", path):
            path = self.evidence_path(path) or path
        if path == "manifest.json":
            return JSON, self.raw_manifest
        if path not in self.files:
            raise ResourceNotFound(path)
        meta = self.files[path]
        data = safe_path(self.root, path).read_bytes()
        if len(data) != meta["size"] or digest(data) != meta["sha256"]:
            raise ValueError(f"snapshot file digest mismatch: {path}")
        return meta["mime_type"], data

    def verify(self):
        for path in self.files:
            self.read(path)
        actual = {p.relative_to(self.root).as_posix() for p in self.root.rglob("*")
                  if p.is_file() or p.is_symlink()}
        if actual != set(self.files) | {"manifest.json"}:
            raise ValueError("snapshot contains unlisted files")
        lock = self.manifest.get("release_lock")
        if "release_lock_sha256" in self.manifest:
            if (not re.fullmatch("[0-9a-f]{64}", str(self.manifest["release_lock_sha256"]))
                    or (lock is None and not self.manifest.get("sample_inputs_redacted"))):
                raise ValueError("invalid project release lock digest")
        if lock is not None and (digest(json_bytes(lock)) != self.manifest.get("release_lock_sha256")
                                 or lock.get("format") != "biomount.release-lock.v1" or lock.get("assembly") != self.manifest["assembly"]):
            raise ValueError("invalid project release lock")
        record_versions = self.manifest.get("data_versions", {}).get("by_record")
        if record_versions is not None and set(record_versions) != set(self.manifest["evidence"]):
            raise ValueError("snapshot version index does not cover the evidence records")
        for path, sources in self.manifest["evidence"].items():
            record = json.loads(self.read(path)[1])
            if record_versions is not None and record_versions[path] != record["provenance"].get("data_versions"):
                raise ValueError(f"evidence version mismatch: {path}")
            hashes = {s["response_sha256"] for s in record["provenance"]["sources"]}
            if {f"sources/{h}.bin" for h in hashes} != set(sources):
                raise ValueError(f"evidence index mismatch: {path}")
            for h in hashes:
                if self.files.get(f"sources/{h}.bin", {}).get("sha256") != h:
                    raise ValueError(f"missing source bytes for {path}: {h}")
        if lock is not None and (record_versions is None or _observed_versions(lock, record_versions) != lock.get("observed")):
            raise ValueError("observed versions differ from project release lock")
        for skill in self.manifest["skills"]:
            for item in skill["resources"]:
                meta = self.files.get("skills/" + item["uri"][len("skill://"):], {})
                if item["digest"] != "sha256:" + meta.get("sha256", "") or item["size"] != meta.get("size"):
                    raise ValueError(f"skill digest mismatch: {item['uri']}")
        index = json.loads(self.read("evidence.json")[1])
        if "entities" in self.manifest:
            entities = {}
            for record in index["records"]:
                kind, path = record["kind"], record["path"]
                value = json.loads(self.read(path)[1])
                if lock and "analysis_rules" in lock:
                    if kind == "releases" and "datasets" in value and value["datasets"] != lock["datasets"]:
                        raise ValueError("releases.json disagrees with the project release lock")
                    if kind == "variant":
                        from .variants import parse_edit
                        contig = parse_edit(record["identifier"], lock["assembly"]).contig
                        for row in value.get("results", []):
                            if row.get("normalization_status") == "normalized":
                                accession = (row.get("spdi") or "").partition(":")[0]
                                if (accession != contig.accession or row.get("refget") != contig.refget
                                        or lock["reference_sequences"].get(accession) != contig.refget):
                                    raise ValueError("variant refget differs from project release lock")
                if kind != "releases":
                    entities[path] = entity_identity(kind, record["identifier"], value)
            if self.manifest["entities"] != entities:
                raise ValueError("snapshot entity identities disagree with frozen evidence")
        spec = json.loads(self.read("project.json")[1])
        for kind, selection, dataset in (
            ("spatial", "spatial", "spatial-references"),
            ("transcriptome", "transcriptomes", "rna-studies"),
        ):
            records = {r["identifier"]: r["path"] for r in index["records"] if r["kind"] == kind}
            if set(records) != set(spec.get(selection, [])):
                raise ValueError(f"{kind} selection differs from frozen evidence")
            expected = set()
            for key, path in records.items():
                base = f"{kind}/{key}/"
                if path != base + "record.json":
                    raise ValueError(f"invalid frozen {kind} path")
                expected.add(path)
                value = json.loads(self.read(path)[1])
                provenance = value.pop("provenance")
                sources = [s for s in provenance["sources"] if s.get("dataset") == dataset]
                if value == {"status": "local_miss"}:
                    if sources:
                        raise ValueError(f"missing {kind} record contains an observed extract")
                    continue
                version = provenance["data_versions"].get("datasets", {}).get(dataset, {})
                if (value.get("id") != key or value.get("reference", {}).get("assembly") != spec["assembly"]
                        or len(sources) != 1 or sources[0].get("release") != version.get("release")
                        or sources[0].get("files") != version.get("files")
                        or json.loads(self.read("sources/" + sources[0]["response_sha256"] + ".bin")[1]) != value):
                    raise ValueError(f"{kind} evidence disagrees with the frozen reference or source extract")
                if kind == "spatial" and "tables_sha256" not in value and "expression" not in value:
                    continue  # Legacy section with only geometry.
                hashes = value.get("tables_sha256")
                if kind == "spatial":
                    from .spatial_analysis import VIEWS as required
                else:
                    from . import rna_analysis
                    required = rna_analysis.VIEWS
                if kind == "spatial" and "registration" in value:
                    from . import spatial_frames
                    required = {**required, **spatial_frames.VIEWS}
                    spatial_frames.verify(value, self.read(base + "spots.tsv")[1], self.read(base + "coordinates.tsv")[1])
                if kind == "transcriptome" and "gsea" not in value and "gsea.tsv" not in (hashes or {}):
                    required = rna_analysis.LEGACY_VIEWS
                if kind == "transcriptome":
                    for k, extra in rna_analysis.OPTIONAL.items():
                        if k in value:
                            required = {**required, **extra}
                if kind == "transcriptome" and "derivation" in value:
                    from .local import pathways
                    derived = dict(pathways.VIEWS)
                    if "mapping_issues" in value["derivation"]:
                        derived.update(pathways.ISSUES)
                    required = {**required, **derived}
                    pathways.verify_projection(value, {k: self.read(base + k)[1] for k in derived},
                                               self.read(base + "gene_sets.tsv")[1], lock)
                if not isinstance(hashes, dict) or hashes.keys() != required.keys():
                    raise ValueError(f"incomplete {kind} tables")
                for name, mime in required.items():
                    meta = self.files.get(base + name)
                    expected.add(base + name)
                    if not meta or meta["sha256"] != hashes[name] or meta["mime_type"] != mime:
                        raise ValueError(f"{kind} table differs from its frozen record")
            if expected != {p for p in self.files if p.startswith(kind + "/")}:
                raise ValueError(f"unexpected {kind} table")
        if spec.get("discovery_sha256"):
            from . import discovery
            raw = self.read("discovery.json")[1]
            if digest(raw) != spec["discovery_sha256"]:
                raise ValueError("snapshot discovery receipt digest mismatch")
            receipt = json.loads(raw)
            if receipt.get("format") != discovery.RECEIPT_FORMAT or receipt.get("assembly") != spec["assembly"]:
                raise ValueError("invalid frozen discovery receipt")
            for source in receipt["sources"]:
                h = source["sha256"]
                if self.files.get(f"sources/{h}.bin", {}).get("sha256") != h:
                    raise ValueError("missing frozen discovery source")
                discovery.verify_source(source, self.read(f"sources/{h}.bin")[1], spec["assembly"])
            if index.get("discovery_links") != discovery.links(receipt, index):
                raise ValueError("frozen discovery links disagree with project evidence")
        if "alleles" in index:
            records = index["records"]
            if {r["path"] for r in records} != set(self.manifest["evidence"]):
                raise ValueError("project index and frozen evidence paths differ")
            expected = {}
            for r in records:
                if r["kind"] != "variant":
                    continue
                rows = json.loads(self.read(r["path"])[1])["results"]
                ids = {item["vrs_id"]: item.get("spdi") for item in rows if item.get("vrs_id")}
                vid = next(iter(ids)) if len(ids) == 1 else None
                if vid != r.get("vrs_id"):
                    raise ValueError("variant evidence identity mismatch")
                if vid:
                    group = expected.setdefault(vid, {"spdi": ids[vid], "paths": [], "aliases": []})
                    if group["spdi"] != ids[vid]:
                        raise ValueError("inconsistent contextual SPDI in frozen evidence")
                    group["paths"].append(r["path"])
                    group["aliases"] = sorted(set(group["aliases"]) | set(r["aliases"]))
            if index["alleles"] != expected:
                raise ValueError("variant alias index does not match frozen evidence")
        if "scientific_content_sha256" in self.manifest or "scientific_format" in self.manifest:
            science, observations = scientific.content_ids(spec, index, lambda p: self.read(p)[1])
            if (self.manifest.get("scientific_format") != scientific.FORMAT
                    or science != self.manifest.get("scientific_content_sha256")):
                raise ValueError("scientific content digest mismatch")
        modern = {"execution", "execution_digest", "evidence_format", "evidence_digest"}
        if modern.intersection(self.manifest) or (lock and "analysis_rules" in lock):
            descriptor = self.manifest.get("execution", {})
            if (not lock or spec.get("assembly") != lock["assembly"] or "entities" not in self.manifest or "alleles" not in index
                    or lock.get("analysis_rules", {}).get("settings_sha256") != execution.options_digest(spec)
                    or descriptor.get("format") != execution.FORMAT or descriptor.get("biomount") != self.manifest["biomount_version"]
                    or descriptor.get("data_origin") != self.manifest["data_origin"]
                    or descriptor.get("release_lock_sha256") != self.manifest["release_lock_sha256"]
                    or execution.digest(descriptor) != self.manifest.get("execution_digest")):
                raise ValueError("execution descriptor differs from the locked run")
            if (self.manifest.get("scientific_format") != scientific.FORMAT or self.manifest.get("evidence_format") != scientific.EVIDENCE_FORMAT
                    or observations != self.manifest.get("evidence_digest")):
                raise ValueError("evidence digest mismatch")
        return self.id

    def scientific_id(self):
        spec = json.loads(self.read("project.json")[1])
        index = json.loads(self.read("evidence.json")[1])
        return scientific.content_id(spec, index, lambda p: self.read(p)[1])

    def identifiers(self):
        spec = json.loads(self.read("project.json")[1])
        index = json.loads(self.read("evidence.json")[1])
        science, evidence = scientific.content_ids(spec, index, lambda p: self.read(p)[1])
        return {"snapshot_id": self.id, "scientific_format": scientific.FORMAT,
                "scientific_content_sha256": science, "evidence_format": scientific.EVIDENCE_FORMAT,
                "evidence_digest": evidence, "execution_format": self.manifest.get("execution", {}).get("format"),
                "execution_digest": self.manifest.get("execution_digest")}

    def compare_content(self, other):
        left, right = self.identifiers(), other.identifiers()
        a, b = left["scientific_content_sha256"], right["scientific_content_sha256"]
        ex, ey = left["execution_digest"], right["execution_digest"]
        return {"left": left, "right": right, "archive_equal": self.id == other.id,
                "evidence_equal": left["evidence_digest"] == right["evidence_digest"] if a and b else None,
                "execution_equal": ex == ey if ex and ey else None,
                "scientific_content_equal": a == b if a is not None and b is not None else None}

    def list_resources(self):
        index = {"manifest.json": {"mime_type": JSON, "size": len(self.raw_manifest)}, **self.files}
        return [{"uri": self.prefix + path, "name": path, "mimeType": meta["mime_type"], "size": meta["size"]}
                for path, meta in index.items()]

    def read_uri(self, uri):
        if uri.startswith(self.prefix):
            return self.read(uri[len(self.prefix):])
        if uri.startswith("skill://"):
            return self.read("skills/" + uri[len("skill://"):])
        raise ResourceNotFound(uri)



class SnapshotWriter:
    def __init__(self, root: Path):
        self.root = root
        self.files = {}
        self.observations = {}
        self._lock = threading.Lock()

    def put(self, path: str, data: bytes, mime: str):
        meta = {"size": len(data), "sha256": digest(data), "mime_type": mime}
        with self._lock:
            if path in self.files:
                if self.files[path] != meta:
                    raise ValueError(f"conflicting snapshot entry: {path}")
                return
            target = safe_path(self.root, path)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            self.files[path] = meta

    def observe(self, path, query):
        failures = []
        def capture(sha, body):
            try:
                self.put(f"sources/{sha}.bin", body, "application/octet-stream")
            except OSError as exc:
                failures.append(exc)
                raise

        ctx = start_call(None, capture=capture)
        try:
            result = query()
            if failures:
                raise failures[0]
        finally:
            ctx.capture = None
        self.observations[path] = sorted(ctx.sources, key=json_bytes)
        stable = [{k: v for k, v in source.items() if k not in ("from_cache", "retrieved_at", "credential_names")}
                  for source in ctx.sources]
        return result, {"server": f"biomount {__version__}", "backend": ctx.provenance()["backend"],
                        "sources": sorted(stable, key=json_bytes),
                        "data_versions": dict(ctx.data_versions)}


def freeze(store, genes=None, *, project=None, data_origin=None, redact_sample=False, allow_local_miss=False,
           record_cache=None, use=None, _retained=None):
    if project is None:
        project = Project.parse({"format": PROJECT_FORMAT, "name": "panel", "assembly": "GRCh38", "genes": list(genes or [])})
    elif genes is not None:
        raise ValueError("choose either genes or a project")
    else:
        # Aliases and paths may have been resolved previously against a different reference.
        project = replace(project)
    mode = "offline" if project.discovery_sha256 else ("private" if redact_sample else None)
    with policy.mount(mode=mode, project=project):
        return _freeze_pinned(store, project, data_origin, redact_sample, allow_local_miss, record_cache, use, _retained)


def _freeze_pinned(store, project, data_origin, redact_sample, allow_local_miss, record_cache, use, retained):
    from .local import _stamp, load, pin_sources
    from .local.vep import freeze_stamp, provenance as worker_provenance
    from .variants import parse_edit

    assemblies = [project.assembly] if project.variants else []
    with pin_sources(assemblies, use) as (versions, workers, path, legacy):
        worker = workers.get(project.assembly) if project.variants else None
        worker_stamp = freeze_stamp(worker) if worker else None
        contigs = {parse_edit(v, project.assembly).contig for v in project.variants}
        # The optional standalone counts database predates immutable release directories.
        # Check its inode and timestamps across acquisition before publishing any bytes.
        legacy_path = Path(CONFIG.clinvar_index) if CONFIG.clinvar_index and project.genes else None
        legacy_stamp = _stamp(legacy_path) if legacy_path else None
        lock = {"format": "biomount.release-lock.v1", "assembly": project.assembly,
                "analysis_rules": execution.rules(project.spec()),
                "reference_sequences": {c.accession: c.refget for c in contigs},
                "datasets": {k: load(k, tag).version for k, tag in versions.items()},
                "vep": worker_provenance(worker) if worker else None,
                "gene_catalog_sha256": path.stem if path else None, **legacy}
        if legacy_path or ("clinvar" in versions and project.genes):
            from .clinvar_index import source_digest
        if "clinvar" in versions and project.genes:
            lock["registered_clinvar_counts_sha256"] = source_digest(load("clinvar", versions["clinvar"]).index)
        if legacy_path:
            lock["clinvar_counts_source_sha256"] = source_digest(legacy_path)
        def check_inputs():
            if legacy_path and _stamp(legacy_path) != legacy_stamp:
                raise ValueError("standalone ClinVar index changed during freeze")
            if worker and freeze_stamp(worker) != worker_stamp:
                raise ValueError("local VEP inputs changed during freeze")
        return _freeze(store, project, data_origin, redact_sample, allow_local_miss, record_cache, lock, check_inputs, retained)


def _redacted_record(kind, value):
    # Publish controlled annotation categories only. Raw evidence, free text and
    # even filenames from this acquisition can contain input identifiers.
    if kind == "gene":
        statuses = {"ok", "partial", "not_found", "not_local", "local_miss", "policy_denied", "upstream_error", "error"}
        return {"components": {k: v["status"] for k, v in value["components"].items()
                               if k in ("gene", "protein", "gnomad_constraint", "clinvar_counts")
                               and v.get("status") in statuses}}
    if kind == "protein":
        return {"sequence_length": sum(len(line) for line in value.splitlines() if not line.startswith(">"))}
    statuses = {"annotated", "no_annotation", "ref_mismatch", "ref_unavailable", "local_miss"}
    result = []
    for row in value["results"]:
        impacts = {t.get("impact") for t in row.get("transcripts", [])}
        status = row.get("annotation_status")
        result.append({"annotation_status": status if status in statuses else "unavailable",
                       "impacts": sorted(impacts & {"HIGH", "MODERATE", "LOW", "MODIFIER"})})
    return {"results": result}


def _capture_record(kind, key, assembly, allow_local_miss):
    try:
        value = acquire(kind, key, assembly)
    except (LocalMiss, NotFound, ResourceNotFound):
        if not allow_local_miss or kind == "releases":
            raise
        value = {"status": "local_miss"}
        if kind == "variant":
            value["results"] = []
    return enrich(kind, key, assembly, value)


def _reuse(writer, previous, record, files, kind):
    snap, observations = previous
    data = json.loads(snap.read(record)[1])
    provenance = data.pop("provenance")
    for source in snap.manifest["evidence"][record]:
        writer.put(source, snap.read(source)[1], "application/octet-stream")
    writer.observations[record] = observations
    if data.get("status") != "local_miss":
        if kind == "protein":
            data = snap.read(next(p for p in files if p.endswith(".fasta")))[1].decode()
        elif kind in ("spatial", "transcriptome"):
            data = {"record": data, "tables": {p.rsplit("/", 1)[-1]: snap.read(p)[1].decode()
                                                for p in files if p != record and p in snap.files}}
        elif kind == "literature":
            data = {"record": data, **{fmt: snap.read(next(p for p in files if p.endswith(ext)))[1].decode()
                                      for fmt, ext in (("bibtex", ".bib"), ("ris", ".ris"))}}
    return data, provenance


def _freeze(store, project, data_origin, redact_sample, allow_local_miss, record_cache, lock, check_inputs, retained):
    if data_origin is None:
        can_query = policy.current().mode == "private" and (policy.current().public_ids or any(
            policy.local_host(urlsplit(url).hostname) for url in (CONFIG.ensembl_url, CONFIG.ensembl_grch37_url)))
        data_origin = "local-knowledge" if CONFIG.restricted and not can_query else "upstream-or-cache"
    store = Path(store).resolve()
    store.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=store, prefix=".freeze-") as tmp:
        stage = Path(tmp) / "tree"
        stage.mkdir(mode=0o700 if project.discovery_sha256 or project.sample_derived or redact_sample else 0o755)
        writer = SnapshotWriter(stage)
        spec = {"format": "biomount.redacted-project.v1", "assembly": project.assembly} if redact_sample else project.spec()
        writer.put("project.json", json_bytes(spec), JSON)
        redacted_records = []
        evidence, versions, record_versions, names = {}, {}, {}, set()
        redacted_versions = {}
        if project.discovery_sha256 and not redact_sample:
            from . import discovery
            names.update(discovery.capture(project, writer))
        observed_alleles, entities, cache_entries = {}, {}, {}
        # The caller owns this cache for one batch with immutable release selection.
        # Separate privacy scopes even when two projects select the same public ID.
        lock_digest = digest(json_bytes(lock))
        scope = (lock_digest, project.assembly, project.privacy, project.sample_derived, project.allow_public_ids, data_origin)
        for kind, key, files in project.groups():
            if redact_sample:
                if kind in ("releases", "literature", "paper", "spatial", "transcriptome"):
                    continue
                ctx = start_call(None, tool="freeze")
                value = acquire(kind, key, project.assembly)
                record = f"records/{len(redacted_records) + 1:05}.json"
                redacted_versions[record] = dict(ctx.data_versions)
                # A release label and source URL can also contain an operator's private text.
                datasets = {name: details["files"] for name, details in ctx.data_versions.get("datasets", {}).items()}
                record_versions[record] = {"reference_assembly": project.assembly, "dataset_files": datasets}
                evidence[record] = []
                provenance = {"server": f"biomount {__version__}", "sources": [], "data_versions": record_versions[record]}
                writer.put(record, json_bytes({**_redacted_record(kind, value), "provenance": provenance}), JSON)
                redacted_records.append({"kind": kind, "path": record})
                continue
            record = next(path for path in files if path.endswith(".json"))
            cache_key = (scope, kind, key)
            previous = record_cache.get(cache_key) if record_cache is not None else None
            if retained and record in retained and kind in ("spatial", "transcriptome"):
                previous = retained[record]
            if previous:
                value, provenance = _reuse(writer, previous, record, files, kind)
            else:
                value, provenance = writer.observe(record, lambda: _capture_record(kind, key, project.assembly, allow_local_miss))
                cache_entries[cache_key] = record
            provenance["data_origin"] = data_origin
            if kind == "variant":
                supported = {r["vrs_id"]: r for r in value["results"] if r.get("vrs_id")}
                if len(supported) == 1:
                    observed_alleles[key] = next(iter(supported.values()))
            if kind == "releases":
                versions = {k: v for k, v in value.items() if k.endswith(("_release", "_last_update", "_version"))}
                versions["reference_assembly"] = project.assembly
                versions["gnomad_variant_default_dataset"] = value.get("gnomad_dataset")
            names.update(s["name"] for s in provenance["sources"])
            record_versions[record] = provenance["data_versions"]
            evidence[record] = sorted({f"sources/{s['response_sha256']}.bin" for s in provenance["sources"]})
            missing = isinstance(value, dict) and value.get("status") == "local_miss"
            for path, mime in files.items():
                if missing:
                    if path == record:
                        writer.put(path, json_bytes({**value, "provenance": provenance}), mime)
                elif kind not in ("spatial", "transcriptome") or path == record or path.rsplit("/", 1)[-1] in value["tables"]:
                    writer.put(path, render(kind, key, path, value, provenance), mime)
            if kind != "releases":
                body = json.loads((stage / record).read_bytes())
                entities[record] = entity_identity(kind, key, body)
        index = {"records": redacted_records} if redact_sample else project.evidence_index(observed_alleles)
        if project.discovery_sha256 and not redact_sample:
            receipt = json.loads((stage / "discovery.json").read_bytes())
            index["discovery_links"] = discovery.links(receipt, index)
        writer.put("evidence.json", json_bytes(index), JSON)
        for skill in ([] if redact_sample else SKILLS):
            for item in skill["files"]:
                writer.put("skills/" + item["uri"][len("skill://"):], item["text"].encode(), item["mimeType"])
        manifest = {"format": FORMAT, "biomount_version": __version__, "project": "redacted" if redact_sample else project.name,
                    "assembly": project.assembly, "data_origin": data_origin, "evidence": evidence,
                    "data_versions": {**versions, "by_record": record_versions}, "source_notices": usage_notices(names),
                    "skills": [] if redact_sample else list_skills(), "files": writer.files}
        check_inputs()
        lock = {**lock, "observed": _observed_versions(lock, redacted_versions if redact_sample else record_versions)}
        manifest["release_lock_sha256"] = digest(json_bytes(lock))
        if not redact_sample:
            manifest["release_lock"] = lock
            manifest["entities"] = entities
            manifest["scientific_format"] = scientific.FORMAT
            manifest["evidence_format"] = scientific.EVIDENCE_FORMAT
            manifest["scientific_content_sha256"], manifest["evidence_digest"] = scientific.content_ids(
                spec, index, lambda p: safe_path(stage, p).read_bytes())
            manifest["execution"] = execution.capture(manifest["release_lock_sha256"], data_origin, allow_local_miss)
            manifest["execution_digest"] = execution.digest(manifest["execution"])
        if redact_sample:
            manifest["sample_inputs_redacted"] = True
        if project.sample_derived or redact_sample:
            manifest["contains_sample_data"] = True
        identifier = digest(json_bytes(manifest))
        manifest["snapshot_id"] = identifier
        (stage / "manifest.json").write_bytes(json_bytes(manifest))
        Snapshot(stage, identifier).verify()
        target = store / identifier
        if not target.exists():
            try:
                stage.rename(target)
            except OSError:
                if not target.is_dir():
                    raise
        published = Snapshot(target, identifier)
        published.verify()
        if record_cache is not None:
            record_cache.update({k: (published, writer.observations[p]) for k, p in cache_entries.items()})
        receipts = store / "receipts"
        receipts.mkdir(exist_ok=True)
        receipt = receipts / f"{uuid4().hex}.json"
        capture = {"snapshot_id": identifier, "captured_at": datetime.now(timezone.utc).isoformat(),
                   "observations": writer.observations}
        temp_receipt = Path(tmp) / "receipt.json"
        temp_receipt.write_bytes(json_bytes(capture))
        temp_receipt.replace(receipt)
    return {"snapshot_id": identifier, "scientific_content_sha256": manifest.get("scientific_content_sha256"),
            "evidence_digest": manifest.get("evidence_digest"), "execution_digest": manifest.get("execution_digest"),
            "release_lock_sha256": manifest["release_lock_sha256"], "directory": str(target), "receipt": str(receipt),
            "source_providers": sorted(manifest["source_notices"])}
