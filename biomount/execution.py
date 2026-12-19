"""Portable capture of the software, rules and parameters used for a freeze."""

import hashlib
import json
import platform
import sqlite3
from functools import lru_cache
from importlib import resources
from typing import NamedTuple

from . import _STATS, _SOURCE_DIRS, __version__, policy
from .config import CONFIG
from .drift_schema import PROJECT_FIELDS, VERSION

FORMAT = "biomount.execution.v1"
RULE_FILES = ("drift_schema.py", "drift_compare.py", "drift_capture.py", "drift_records.py", "drift.py",
              "scientific.py", "variants.py", "reference.py", "clinvar_variants.py", "local/sites.py", "local/spatial.py",
              "local/projections.py", "local/tenx.py", "local/arrays.py", "local/rna.py", "rna_analysis.py", "rna_stats.py", "rna_plots.py",
              "local/rna_objects.py", "local/pathways.py", "row_evidence.py", "rna_native.R", "rna_native.py",
              "rna_seurat.R", "rna_versions.R",
              "rna_sensitivity.py", "rna_interaction.py", "rna_gsea.py", "local/rna_index.py",
              "local/spatial_counts.py", "spatial_analysis.py", "local/spatial_store.py", "spatial_frames.py",
              "local/callability.py", "data/clinvar-review-stars.v1.tsv")


# Evaluation IDs cover executable comparison and decision logic. Freeze
# provenance separately records the complete installed implementation.
CLAIM_SEMANTICS = "1.0"
COMPARISON_FILES = ("drift_schema.py", "drift_compare.py", "drift_records.py", "drift.py",
                    "scientific.py", "observations.py", "row_evidence.py", "data/clinvar-review-stars.v1.tsv")
CLAIM_FILES = ("claims.py", "claim_fields.py", "claim_v3.py", "readset.py",
               "discovery.py", "snapshots.py", "projects.py", "clinvar_variants.py",
               "predicate_core.py", "storage.py")
PLANNER_FILES = COMPARISON_FILES + CLAIM_FILES + (
    "execution.py", "workflow.py", "workspace.py", "drift_capture.py", "clinvar_index.py",
    "variants.py", "reference.py", "assemblies.py", "local/literature.py",
    "data/chromosomes.tsv", "data/windows.tsv",
)
WATCH_FILES = PLANNER_FILES + (
    "advisory.py", "advisory_audit.py", "advisory_cli.py", "advisory_store.py", "watch_demo.py",
    "watch_lock.py", "watch_vcf.py", "observatory.py", "observatory_sources.py", "clinvar_delta.py",
    "columnar.py", "feed_signature.py", "feed_sync.py", "claim_dsl.py", "claim_signing.py", "impact_storage.py",
    "impact_report.py", "local/__init__.py", "local/indexes.py", "data/assembly-probes.tsv",
)


class Implementation(NamedTuple):
    software_sha256: str
    rules_sha256: str


def digest(value):
    raw = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def _installed():
    root = resources.files("biomount")
    files = {}
    for directory in ("", "local", "data", *_SOURCE_DIRS):
        base = root / directory if directory else root
        for item in base.iterdir():
            if item.is_file() and item.name.endswith((".py", ".R", ".pl", ".tsv", ".html")):
                # Logical source names keep proof identities stable across package moves.
                nested = directory in ("data", "local") or (directory and item.name == "__init__.py")
                name = f"{directory}/{item.name}" if nested else item.name
                if name in files:
                    raise ValueError(f"duplicate runtime source {name}")
                files[name] = hashlib.sha256(item.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    if (_STATS / "__init__.py").is_file():
        for item in _STATS.iterdir():
            if item.is_file() and item.suffix in (".py", ".R") and item.name != "__init__.py":
                if item.name in files:
                    raise ValueError("duplicate optional implementation source")
                files[item.name] = hashlib.sha256(item.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return files


@lru_cache(maxsize=1)
def implementation():
    files = _installed()
    return Implementation(digest(files), digest({name: files.get(name) for name in RULE_FILES}))


def _kernel(files, names):
    return digest({"semantics": CLAIM_SEMANTICS, "sources": {name: files[name] for name in names}})


@lru_cache(maxsize=1)
def claim_kernel():
    files = _installed()
    return Implementation(_kernel(files, COMPARISON_FILES + CLAIM_FILES), _kernel(files, COMPARISON_FILES))


@lru_cache(maxsize=1)
def watch_kernel():
    """Separate the scanner and planner from UI, translations and experimental adapters."""
    files = _installed()
    return Implementation(_kernel(files, WATCH_FILES), _kernel(files, PLANNER_FILES))


def options_digest(spec):
    return digest({k: spec[k] for k in PROJECT_FIELDS if k in spec})


def rules(spec):
    return {"version": VERSION, "implementation_sha256": implementation().rules_sha256, "settings_sha256": options_digest(spec)}


def capture(lock_sha256, data_origin, allow_local_miss):
    return {"format": FORMAT, "biomount": __version__, "implementation_sha256": implementation().software_sha256,
            "runtime": {"python": platform.python_implementation(), "python_version": platform.python_version(),
                        "system": platform.system(), "os_release": platform.release(), "machine": platform.machine(),
                        "libc": list(platform.libc_ver()), "sqlite": sqlite3.sqlite_version},
            "release_lock_sha256": lock_sha256, "data_origin": data_origin, "mode": policy.current().mode,
            "prefer": CONFIG.prefer, "allow_local_miss": allow_local_miss,
            "allow_public_ids": policy.current().public_ids, "gnomad_dataset": CONFIG.gnomad_dataset}
