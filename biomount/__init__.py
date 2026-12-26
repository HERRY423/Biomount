"""Trace changes in research evidence and replay claims against frozen snapshots.

Use watch(), evaluate_claims() and build_report() from Python, or connect an
MCP client to a fixed public comparison. Filesystem access is optional.
"""

from pathlib import Path as _Path
from typing import TYPE_CHECKING

# Keep experimental sources in provenance without exposing their directory
# through the core import search path.
_CORE_DIRS = ("_analysis", "_catalog", "_evidence", "_feeds", "_review", "_services")
_SOURCE_DIRS = (*_CORE_DIRS, "experimental")
__path__.extend(str(_Path(__file__).parent / name) for name in _CORE_DIRS)
# Only the sibling distribution is eligible. Never search the working directory.
_STATS = _Path(__file__).parent.parent / "biomount_reference_stats"
if (_STATS / "__init__.py").is_file():
    __path__.append(str(_STATS))

_LEGACY_EXPERIMENTS = (
    "action_cache", "action_oci", "adjudication", "backing", "badges", "claim_rna_cache",
    "clinvar_history", "domain_evidence", "fragility", "incremental", "omics",
    "omics_graph", "omics_rna", "temporal", "writeback",
)

# Static checkers cannot follow runtime __path__ additions. Keep one runtime
# module for the SDK and expose the same annotated source to type checkers.
if TYPE_CHECKING:
    from ._services.sdk import (
        ClaimEvaluation as ClaimEvaluation, ReportProof as ReportProof, WatchAudit as WatchAudit,
        build_report as build_report, evaluate_claims as evaluate_claims, watch as watch,
    )
else:
    from .sdk import ClaimEvaluation, ReportProof, WatchAudit, build_report, evaluate_claims, watch

    def __getattr__(name):
        """Support explicit legacy requests such as from biomount import omics."""
        if name not in _LEGACY_EXPERIMENTS:
            raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
        from importlib import import_module
        return import_module(".experimental." + name, __name__)

__version__ = "0.5.0"


def session(name=None, *, root=None, public=False, out=None, observed=None, trace=None):
    """Scope local artifact capture, optionally with a VFS observation journal."""
    if name is not None:
        if any(x is not None for x in (out, observed, trace)):
            raise ValueError("named evidence and legacy artifact sessions use separate options")
        from .evidence_session import Session
        return Session(name, root=root, public=public)
    if root is not None or public:
        raise ValueError("expected a session name")
    from .capture import session as scoped_session
    return scoped_session(out=out, observed=observed, trace=trace)


def open_session(lock, *, expect_lock, native=None):
    """Rebuild an evidence session against a separately trusted lock digest."""
    from .session_review import load
    if native is not None:
        from .native_graph import Kernel
        native = Kernel(native)
    return load(_Path(lock), expect_lock, native=native)


def evidence_cache(path, *, native=None, readonly=False):
    """Open a local cache. Only pass an independently trusted native library path."""
    from .epistemic_cache import EvidenceCache
    if native is not None:
        from .native_graph import Kernel
        native = Kernel(native)
    return EvidenceCache(path, native=native, readonly=readonly)


def fact_signer(issuer, private_key):
    """Create a host-held Ed25519 issuer for the A2A 1.0 fact profile."""
    from .a2a_facts import Signer
    return Signer(issuer, private_key)


def fact_bus(trusted, *, packs, **policy):
    """Receive portable signed observations against independently trusted keys and rules."""
    from .fact_replica import FactBus
    return FactBus(trusted, packs=packs, **policy)


def review_report(report, evidence=(), *, out, baseline=(), assembly=None, link_symbols=False, auto_map=False):
    """Create a private manuscript review and return the result and its independent pin."""
    from .report_review import create
    return create(report, evidence, out=out, baseline=baseline, assembly=assembly,
                  link_symbols=link_symbols, auto_map=auto_map)


def open_review(folder, *, expect, share_excerpts=False, allow_drafts=False):
    """Replay one manuscript review and expose the same six operations as the isolated MCP server."""
    from .report_agent import ReviewAgent
    return ReviewAgent(folder, expect=expect, share_excerpts=share_excerpts, allow_drafts=allow_drafts)
