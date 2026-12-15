"""biomount: a biological-database MCP server designed to be mounted with openai/mcpfs.

Mounted with mcpfs, every database query becomes a shell command
(``/mnt/bio/tools/gene_lookup --gene TP53``), curated gene records become plain
files (``cat /mnt/bio/resources/bio/gene/TP53/summary.md``) and analysis SOPs become
hash-verified skills (``cat /mnt/bio/skills/variant-annotation/SKILL.md``).
"""

from pathlib import Path as _Path

# One package with private source directories. Preserve existing dotted names,
# relative imports and singleton state in source checkouts and installed wheels.
_SOURCE_DIRS = ("_analysis", "_catalog", "_evidence", "_feeds", "_review", "_services", "experimental")
__path__.extend(str(_Path(__file__).parent / name) for name in _SOURCE_DIRS)

__version__ = "0.3.0"


def session(*, out=None, observed=None, trace=None):
    """Scope local artifact capture, optionally with a VFS observation journal."""
    from .capture import session as scoped_session
    return scoped_session(out=out, observed=observed, trace=trace)
