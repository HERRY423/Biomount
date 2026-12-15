"""Stream an assembly-scoped diff of two installed ClinVar variant_summary releases."""

import hashlib
import json
import sqlite3
import tempfile
from contextlib import closing, contextmanager
from pathlib import Path

from . import clinvar_variants, local
from .config import CONFIG
from .execution import digest
from .projects import json_bytes
from .recheck import _safe_output

FORMAT = "biomount.clinvar-delta.v1"
FIELDS = tuple(k for k in clinvar_variants.FIELDS if k not in ("variation_id", "assembly"))
PROJECTION = (*FIELDS, "vcv")


def add_delta_parser(sub):
    p = sub.add_parser("delta", allow_abbrev=False, help=__doc__, description=__doc__)
    p.add_argument("--baseline", required=True, metavar="RELEASE")
    p.add_argument("--current", required=True, metavar="RELEASE")
    p.add_argument("--assembly", default="GRCh38", choices=("GRCh37", "GRCh38"))
    p.add_argument("--out", type=Path, required=True, help="new private directory for delta.jsonl and manifest.json")


@contextmanager
def _release(tag, assembly):
    dataset = local.load("clinvar-variants", tag)
    stamp = local._stamp(dataset.index)
    local.verify(dataset, rebuild=False)
    with closing(dataset.connect()) as db:
        db.execute("BEGIN")
        if db.execute("SELECT format, review_table FROM metadata").fetchall() != [
            (clinvar_variants.FORMAT, clinvar_variants.STAR_TABLE)
        ]:
            raise ValueError("unsupported ClinVar index or review table")
        complete = clinvar_variants._complete(db, dataset, assembly)
        if not db.execute("SELECT 1 FROM variants WHERE assembly=? LIMIT 1", (assembly,)).fetchone():
            raise ValueError(f"ClinVar {tag} has no records for {assembly}")
        yield db, {**dataset.version, "complete_release": complete}
    if local._stamp(dataset.index) != stamp:
        raise ValueError("ClinVar index changed during comparison")


def _rows(db, assembly):
    has_vcv = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='accessions'").fetchone()
    accession = "a.accession" if has_vcv else "NULL"
    join = "LEFT JOIN accessions a USING (variation_id)" if has_vcv else ""
    # Unary + disqualifies the location index in SQLite. The WITHOUT ROWID table
    # is already ordered by (variation_id, assembly), avoiding a release-wide sort.
    return db.execute(
        f"SELECT v.variation_id, {','.join(FIELDS)}, {accession} FROM variants v {join} "
        "WHERE +v.assembly=? ORDER BY v.variation_id",
        (assembly,),
    )


def _pairs(left, right):
    """Merge two ordered cursors with one row of lookahead on each side."""
    a, b = next(left, None), next(right, None)
    while a or b:
        if not b or (a and a[0] < b[0]):
            yield a, None
            a = next(left, None)
        elif not a or b[0] < a[0]:
            yield None, b
            b = next(right, None)
        else:
            yield a, b
            a, b = next(left, None), next(right, None)


def _absent(release, identifier):
    # A placement can disappear from GRCh38 yet remain elsewhere in the release.
    db, meta = release
    return meta["complete_release"] and not db.execute(
        "SELECT 1 FROM variants WHERE variation_id=? LIMIT 1", (identifier,)
    ).fetchone()


def _write(output, assembly, baseline, current):
    counts = dict.fromkeys(("unchanged", "changed", "added", "removed", "baseline_only", "current_only"), 0)
    checksum = hashlib.sha256()
    left, right = _rows(baseline[0], assembly), _rows(current[0], assembly)
    for old, new in _pairs(left, right):
        if old == new:
            counts["unchanged"] += 1
            continue
        vid = (old or new)[0]
        if not old:
            change = "added" if _absent(baseline, vid) else "current_only"
        elif not new:
            change = "removed" if _absent(current, vid) else "baseline_only"
        else:
            change = "changed"
        counts[change] += 1
        row = {
            "variation_id": vid,
            "change": change,
            "before": dict(zip(PROJECTION, old[1:])) if old else None,
            "after": dict(zip(PROJECTION, new[1:])) if new else None,
        }
        if change == "changed":
            row["changed_fields"] = [k for k in PROJECTION if row["before"][k] != row["after"][k]]
        raw = (json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
        output.write(raw)
        checksum.update(raw)
    return {
        "format": FORMAT,
        "assembly": assembly,
        "baseline": baseline[1],
        "current": current[1],
        "summary": counts,
        "delta_sha256": checksum.hexdigest(),
    }


def run_delta(args):
    out = args.out.resolve()
    _safe_output(out)
    if (args.out.is_symlink() or out.exists()
            or any(out.is_relative_to((CONFIG.data_dir / d).resolve()) for d in ("clinvar-variants", "drift"))):
        raise ValueError("choose a new private output directory outside the ClinVar and feed stores")
    out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "delta"
        stage.mkdir(mode=0o700)
        try:
            with _release(args.baseline, args.assembly) as baseline, _release(args.current, args.assembly) as current:
                with (stage / "delta.jsonl").open("wb") as output:
                    report = _write(output, args.assembly, baseline, current)
        except sqlite3.Error as exc:
            raise ValueError("cannot compare ClinVar release indexes") from exc
        result = {**report, "delta_id": digest(report)}
        (stage / "manifest.json").write_bytes(json_bytes(result))
        stage.rename(out)
    return result
