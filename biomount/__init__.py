"""biomount: a biological-database MCP server designed to be mounted with openai/mcpfs.

Mounted with mcpfs, every database query becomes a shell command
(``/mnt/bio/tools/gene_lookup --gene TP53``), curated gene records become plain
files (``cat /mnt/bio/resources/bio/gene/TP53/summary.md``) and analysis SOPs become
hash-verified skills (``cat /mnt/bio/skills/variant-annotation/SKILL.md``).
"""

from pathlib import Path as _Path
from typing import TYPE_CHECKING

# Keep experimental sources in provenance without exposing their directory
# through the core import search path.
_CORE_DIRS = ("_analysis", "_catalog", "_evidence", "_feeds", "_review", "_services")
_SOURCE_DIRS = (*_CORE_DIRS, "experimental")
__path__.extend(str(_Path(__file__).parent / name) for name in _CORE_DIRS)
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

__version__ = "0.3.0"


def session(*, out=None, observed=None, trace=None):
    """Scope local artifact capture, optionally with a VFS observation journal."""
    from .capture import session as scoped_session
    return scoped_session(out=out, observed=observed, trace=trace)
