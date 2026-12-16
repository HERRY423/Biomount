"""Explicit experimental subpackage. Import each experiment only on request."""

from importlib import import_module
import sys

from .. import _LEGACY_EXPERIMENTS, contribution, sandbox
from .. import claims, clinvar_variants, drift, execution, policy, projects, recheck, review, snapshots
from .. import spatial_frames, workflow

__all__ = (*_LEGACY_EXPERIMENTS, "contribution", "sandbox")

# Frozen modules use the relative imports they had in the parent package.
# Share the existing objects, including nested module and class identities.
# Drop these bridges when the frozen sources can use parent imports directly.
for _module in (contribution, sandbox, clinvar_variants, projects, recheck, snapshots):
    _suffix = _module.__name__.removeprefix("biomount.")
    sys.modules[f"{__name__}.{_suffix}"] = _module


def __getattr__(name):
    """Preserve attribute access after import biomount.experimental."""
    if name not in _LEGACY_EXPERIMENTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    return import_module("." + name, __name__)
