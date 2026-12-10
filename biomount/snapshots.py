"""Content-addressed, offline-readable evidence directories."""

from __future__ import annotations

import base64
import hashlib
import json
import re
import tempfile
import threading
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4
from urllib.parse import urlsplit

from . import __version__, policy
from .config import CONFIG
from .fetch import LocalMiss, NotFound, start_call
from .drift_capture import enrich, entity_identity
from .projects import JSON, PROJECT_FORMAT, WINDOWS_DEVICES, Project, acquire, json_bytes, render
from .resources import SKILLS, ResourceNotFound, list_skills
from .sources import usage_notices

FORMAT = "biomount.snapshot.v1"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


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


class Snapshot:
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

    def read(self, path):
        if re.fullmatch(r"sha256:[a-f0-9]{64}", path):
            sha = path[7:]
            path = next((p for p in self.manifest["evidence"] if self.files[p]["sha256"] == sha), path)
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
                if kind != "releases":
                    entities[path] = entity_identity(kind, record["identifier"], json.loads(self.read(path)[1]))
            if self.manifest["entities"] != entities:
                raise ValueError("snapshot entity identities disagree with frozen evidence")
        spec = json.loads(self.read("project.json")[1])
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
        return self.id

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

    def mcp_contents(self, uri):
        mime, data = self.read_uri(uri)
        if mime == "application/octet-stream":
            payload = {"blob": base64.b64encode(data).decode("ascii")}
        else:
            payload = {"text": data.decode("utf-8")}
        return {"contents": [{"uri": uri, "mimeType": mime, **payload}]}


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
           record_cache=None):
    mode = "offline" if project and project.discovery_sha256 else ("private" if redact_sample else None)
    with policy.mount(mode=mode, project=project):
        return _freeze(store, genes, project, data_origin, redact_sample, allow_local_miss, record_cache)


def _redacted_record(kind, value):
    # Publish controlled annotation categories only. Raw evidence, free text and
    # even filenames from this acquisition can contain input identifiers.
    if kind == "gene":
        statuses = {"ok", "not_found", "not_local", "local_miss", "policy_denied", "upstream_error", "error"}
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
        elif kind == "literature":
            data = {"record": data, **{fmt: snap.read(next(p for p in files if p.endswith(ext)))[1].decode()
                                      for fmt, ext in (("bibtex", ".bib"), ("ris", ".ris"))}}
    return data, provenance


def _freeze(store, genes, project, data_origin, redact_sample, allow_local_miss, record_cache):
    if data_origin is None:
        can_query = policy.current().mode == "private" and (policy.current().public_ids or any(
            policy.local_host(urlsplit(url).hostname) for url in (CONFIG.ensembl_url, CONFIG.ensembl_grch37_url)))
        data_origin = "local-knowledge" if CONFIG.restricted and not can_query else "upstream-or-cache"
    store = Path(store).resolve()
    if project is None:
        project = Project.parse({"format": PROJECT_FORMAT, "name": "panel", "assembly": "GRCh38", "genes": list(genes or [])})
    elif genes is not None:
        raise ValueError("choose either genes or a project")
    store.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=store, prefix=".freeze-") as tmp:
        stage = Path(tmp) / "tree"
        stage.mkdir(mode=0o700 if project.discovery_sha256 or project.sample_derived or redact_sample else 0o755)
        writer = SnapshotWriter(stage)
        spec = {"format": "biomount.redacted-project.v1", "assembly": project.assembly} if redact_sample else project.spec()
        writer.put("project.json", json_bytes(spec), JSON)
        redacted_records = []
        evidence, versions, record_versions, names = {}, {}, {}, set()
        if project.discovery_sha256 and not redact_sample:
            from . import discovery
            names.update(discovery.capture(project, writer))
        observed_alleles, entities, cache_entries = {}, {}, {}
        # The caller owns this cache for one batch with immutable release selection.
        # Separate privacy scopes even when two projects select the same public ID.
        scope = (project.assembly, project.privacy, project.sample_derived, project.allow_public_ids, data_origin)
        for kind, key, files in project.groups():
            if redact_sample:
                if kind in ("releases", "literature", "paper"):
                    continue
                ctx = start_call(None, tool="freeze")
                value = acquire(kind, key, project.assembly)
                record = f"records/{len(redacted_records) + 1:05}.json"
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
                else:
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
        if not redact_sample:
            manifest["entities"] = entities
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
    return {"snapshot_id": identifier, "directory": str(target), "receipt": str(receipt),
            "source_providers": sorted(manifest["source_notices"])}
