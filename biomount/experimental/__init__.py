"""Explicit opt-in aliases. Use one module instance for each experimental component."""

from importlib import import_module
import sys

__all__ = (
    "action_cache", "action_oci", "adjudication", "backing", "badges", "claim_rna_cache",
    "clinvar_history", "contribution", "domain_evidence", "fragility", "incremental", "omics",
    "omics_graph", "omics_rna", "sandbox", "temporal", "writeback",
)
__path__ = ()
for _name in __all__:
    _module = import_module("biomount." + _name)
    globals()[_name] = sys.modules[__name__ + "." + _name] = _module
