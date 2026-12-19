"""Recreate either local Observatory checkpoint from the other and a pinned weekly observation.

Only the four sorted input projections are reversible. Full original XML, CIViC
exports and reference-window enrichment are outside this archive format.
No checkpoint is promoted or submitted to a CI runner.
"""

import argparse
from contextlib import closing
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import tempfile

from biomount import local, observatory
from . import observatory_inputs as inputs

SIDES = ("baseline", "current")
FORMAT = "biomount.checkpoint-replay.v1"


def _check(ok, reason):
    if not ok:
        raise ValueError(reason)


def _read(path, limit):
    observatory._regular(path)
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    _check(len(raw) <= limit, "oversized checkpoint metadata")
    return raw


def _open(parent, release, trusted_root):
    _check(isinstance(release, str) and re.fullmatch("[0-9a-f]{64}", release), "missing release pin")
    doc, _ = observatory._open_release(parent, release, True, trusted_root)
    sources = doc["sources"]
    clinical = sources["clinvar"]
    _check(clinical.get("allele_projection") is True and not clinical.get("reference_windows"),
           "need the original allele projections without enriched reference windows")
    _check(sources["retractions"].get("current_events") is True, "need complete current notice events")
    return sources


def _bind(sources, raw, side):
    _check(isinstance(raw, str) and len(raw.encode()) <= 65536, "bad capture metadata")
    data = json.loads(raw)["sources"]
    _check(set(data) == set(inputs.FILES), "incomplete capture")
    for key, row in data.items():
        _check(all(row.get(k) == sources[key][side][k] for k in ("bytes", "sha256", "rows")),
               "capture differs from observation")
        _check(re.fullmatch("sha256:[0-9a-f]{64}", row["compressed_sha256"]), "invalid projection hash")
    _check(data["clinvar"].get("allele_projection") is True, "old allele projection")
    if side == "current":
        _check(data["retractions"].get("temporary_removals") == sources["retractions"].get("temporary_removals"),
               "different temporary removal identifiers")
    return data


def record(parent, baseline, current, out, *, expect, trusted_root=None):
    """Bind the exact two capture files before either checkpoint leaves the archive."""
    sources = _open(parent, expect, trusted_root)
    receipt = dict(format=FORMAT, release=expect)
    for side, folder in zip(SIDES, (baseline, current)):
        raw = _read(folder / "capture.json", 65536).decode()
        meta = _bind(sources, raw, side)
        for kind in inputs.FILES:
            path = folder / f"{kind}.tsv.gz"
            observatory._regular(path)
            _check(local._hash(path) == meta[kind]["compressed_sha256"], "checkpoint differs from its capture")
        receipt[side] = raw
    raw = (json.dumps(receipt, indent=2, sort_keys=True) + "\n").encode()
    _check(len(raw) <= 1 << 20, "oversized receipt")
    with out.open("xb") as stream:
        stream.write(raw)
    return dict(release=expect, receipt_sha256=sha256(raw).hexdigest())


def _merge(retained, events, to, *, complete=False):
    """Merge ordered iterators. An insertion requires absence, a replacement or deletion exact prior bytes."""
    old, new = ("after", "before") if to == "baseline" else ("before", "after")
    record = next(retained, None)
    for change in events:
        key = change["key"]
        while record is not None and record[0] < key:
            _check(not complete, "missing retained notice")
            yield record
            record = next(retained, None)
        present = record is not None and record[0] == key
        _check((record[1] if present else None) == change[old], "delta source mismatch at " + key)
        if change[new] is not None:
            yield key, change[new]
        if present:
            record = next(retained, None)
    if record is not None:
        _check(not complete, "missing final notice")
        yield record
        yield from retained


def _store(path, rows, meta, budget):
    previous = ""
    size = count = 0
    with path.open("xb") as target:
        with gzip.GzipFile(filename="", mode="wb", mtime=0, fileobj=target, compresslevel=6) as stream:
            for key, value in rows:
                line = (key + "\t" + value + "\n").encode()
                count += 1
                size += len(line)
                _check(key > previous and count <= meta["rows"], "invalid restored order or count")
                _check(len(line) <= inputs.MAX_ROW and size <= inputs.MAX_PROJECTION and target.tell() <= budget,
                       "restored projection exceeds size limit")
                stream.write(line)
                previous = key
    _check(count == meta["rows"] and path.stat().st_size <= budget, "wrong projection size or count")
    _check(local._hash(path) == meta["compressed_sha256"], "restored bytes differ from pinned capture")
    return path.stat().st_size


def recover(parent, retained, receipt_path, out, *, to, expect, trusted_root=None):
    """Stage privately, verify each original compressed digest, then expose the completed directory."""
    _check(to in SIDES, "unknown destination side")
    _check(not out.exists() and not out.is_symlink(), "output must be new")
    raw = _read(receipt_path, 1 << 20)
    _check(sha256(raw).hexdigest() == expect, "unexpected replay receipt")
    receipt = json.loads(raw)
    _check(receipt.get("format") == FORMAT and set(receipt) == {"format", "release", *SIDES}, "bad replay receipt")
    sources = _open(parent, receipt["release"], trusted_root)
    source = "current" if to == "baseline" else "baseline"
    _check(_read(retained / "capture.json", 65536) == receipt[source].encode(), "different retained capture")
    before, after = (_bind(sources, receipt[s], s) for s in (source, to))
    metadata = receipt[to].encode()
    budget = inputs.MAX_CHECKPOINT - inputs.ZIP_RESERVE - len(metadata)
    sizes = {}
    with tempfile.TemporaryDirectory(dir=out.parent) as temporary:
        stage = Path(temporary) / "restored"
        stage.mkdir(mode=0o700)
        for kind, info in sources.items():
            with closing(inputs._projection(retained, kind, before[kind])) as records, \
                    closing(observatory._verified_rows(parent, kind, info)) as events:
                rows = _merge(records, events, to, complete=info.get("current_events", False))
                sizes[kind] = _store(stage / f"{kind}.tsv.gz", rows, after[kind], budget)
                budget -= sizes[kind]
        (stage / "capture.json").write_bytes(metadata)
        _check(not out.exists() and not out.is_symlink(), "output appeared during restoration")
        stage.rename(out)
    return dict(release=receipt["release"], restored=to, bytes=sum(sizes.values()) + len(metadata),
                sources={k: row["compressed_sha256"] for k, row in after.items()})


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="action", required=True)
    for name in ("record", "recover"):
        action = commands.add_parser(name)
        action.add_argument("parent", type=Path, help="verified full weekly Observatory folder")
        for key in ("baseline", "current") if name == "record" else ("retained", "receipt"):
            action.add_argument(key, type=Path)
        action.add_argument("out", type=Path)
        action.add_argument("--expect", required=True, help="release ID for record or receipt SHA-256 for recover")
        action.add_argument("--trusted-root", type=Path, help="independent trust root for a signed parent")
        if name == "recover":
            action.add_argument("--to", choices=SIDES, required=True)
    args = cli.parse_args()
    options = dict(expect=args.expect, trusted_root=args.trusted_root)
    if args.action == "record":
        report = record(args.parent, args.baseline, args.current, args.out, **options)
    else:
        report = recover(args.parent, args.retained, args.receipt, args.out, to=args.to, **options)
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
