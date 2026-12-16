"""Only the local readers imported by frozen experimental modules."""

import sys

from ..local import arrays, projections, rna, rna_objects

# Aliasing the whole local package would let Python load its sources twice.
# Resolve the frozen relative imports without exposing another search path.
__path__ = ()
for _module in (arrays, projections, rna, rna_objects):
    sys.modules[f"{__name__}.{_module.__name__.rsplit('.', 1)[1]}"] = _module
