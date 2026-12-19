"""Replay fixed Friday Retraction Watch exports, one snapshot at a time."""

import argparse
from collections import Counter, defaultdict
from datetime import date, timedelta
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from biomount import delta_shards, observatory_sources
from scripts import build_shards, observatory_inputs, radar_weekly

PINS = Path(__file__).with_name("notice_sources.json")


def sources():
    entries = json.loads(PINS.read_bytes())
    previous = None
    for entry in entries:
        day = date.fromisoformat(entry["day"])
        if (day.weekday() != 4 or previous and day - previous != timedelta(days=7)
                or not re.fullmatch("[0-9a-f]{40}", entry["commit"])
                or entry["url"] != observatory_inputs.RAW.format(entry["commit"])):
            raise ValueError("invalid weekly source sequence")
        previous = day
    if len(entries) != 9 or len({v["commit"] for v in entries}) != len(entries):
        raise ValueError("incomplete calendar")
    return entries


def project(path, entry):
    """Compare the weekly adapter with a separately pinned projection from radar_inputs.notices."""
    h = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    if path.stat().st_size != entry["bytes"] or h.hexdigest() != entry["sha256"]:
        raise ValueError("raw notice snapshot differs")
    rows, h = {}, sha256()
    for key, record in observatory_sources.iter_records("retractions", path):
        row = dict(source="retractions", key=key, before=None, after=record)
        for aliases, event in radar_weekly._other(row, {}):
            keys = sorted(aliases, key=lambda k: not k.startswith("doi:"))
            if key in rows or len(set(keys)) != len(keys):
                raise ValueError("duplicate notice identity")
            rows[key] = (keys, event)
            h.update(json.dumps([keys, event], sort_keys=True, separators=(",", ":")).encode() + b"\n")
    if len(rows) != entry["indexable"] or h.hexdigest() != entry["projection_sha256"]:
        raise ValueError("weekly and packaged projection disagree")
    return rows


def read_projection(folder, entry):
    """Offline replay of the selected fields only. Verify before decoding any record."""
    with gzip.open(folder / (entry["day"] + ".jsonl.gz")) as f:
        data = f.read((32 << 20) + 1)
    if len(data) > 32 << 20 or sha256(data).hexdigest() != entry["projection_sha256"]:
        raise ValueError("notice projection digest differs")
    rows = {}
    for raw in data.splitlines():
        aliases, event = json.loads(raw)
        if event["id"] in rows or not aliases or len(aliases) != len(set(aliases)):
            raise ValueError("duplicate or empty notice record")
        rows[event["id"]] = (aliases, event)
    if len(rows) != entry["indexable"]:
        raise ValueError("notice count differs")
    return rows


def changes(previous, current, seen):
    added = current.keys() - previous.keys()
    edited = sorted(k for k in current.keys() & previous.keys() if current[k] != previous[k])
    transitions = [dict(id=k, before=previous[k][1]["kind"], after=current[k][1]["kind"],
                        original_keys=current[k][0]) for k in edited
                   if previous[k][1]["kind"] != current[k][1]["kind"]]
    kinds = Counter(current[k][1]["kind"] for k in added)
    return dict(added=len(added), added_by_kind=dict(kinds), first_seen=len(added - seen),
                reappeared=len(added & seen), removed=len(previous.keys() - current.keys()),
                revised=len(edited), revised_aliases=sum(previous[k][0] != current[k][0] for k in edited),
                revised_kind=len(transitions), transitions=transitions)


def validate(rows, old_keys, entry, folder):
    """Check the complete alias -> records relation, including previously indexed keys."""
    by_key = defaultdict(dict)
    for key, (aliases, event) in rows.items():
        for alias in aliases:
            by_key[alias][key] = event
    out = folder / "catalog"
    coverage = {"retractions": {"scope": "Original DOI/PMID at one historical observation"}}
    result = build_shards.build(rows.values(), out, entry["day"], {"retractions": entry}, coverage, codec="gzip")
    with delta_shards.Shards(out, expect=result["manifest_sha256"]) as reader:
        found = reader.lookup(old_keys | by_key.keys())
        if (found.keys() != by_key.keys() or reader.report["index_bytes"] != 8 * len(by_key)
                or any(len(value) != len(by_key[k]) or {v["id"]: v for v in value} != by_key[k]
                       for k, value in found.items())):
            raise ValueError("lookup differs from the current projection")
    return set(by_key), result["manifest_sha256"]


def replay(directory=None, *, projections=None):
    history, seen, old_keys, previous = [], set(), set(), {}
    for entry in sources():
        day = entry["day"]
        with TemporaryDirectory() as temp:
            if projections is not None:
                rows = read_projection(projections, entry)
            else:
                if directory is None:
                    path = Path(temp) / "snapshot.csv"
                    observatory_inputs._download(path, entry["url"], 100 << 20, sha256=entry["sha256"])
                else:
                    path = directory / (day + ".csv")
                rows = project(path, entry)
            keys, pin = validate(rows, old_keys, entry, Path(temp))
        step = dict(day=day, indexable=len(rows), aliases=len(keys), manifest_sha256=pin,
                    checked_keys=len(old_keys | keys))
        if history:
            step.update(changes(previous, rows, seen), dropped_aliases=len(old_keys - keys))
        history.append(step)
        seen.update(rows)
        old_keys, previous = keys, rows
    return dict(source="Crossref Retraction Watch", snapshots=history,
                scope="Retrospective comparison of indexable notice IDs and selected fields. "
                      "First seen is relative to these snapshots. Removal can mean loss of an identifier.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    modes = p.add_mutually_exclusive_group(required=True)
    modes.add_argument("--sources", type=Path, help="folder with pinned YYYY-MM-DD.csv files")
    modes.add_argument("--projections", type=Path, help="offline replay of verified YYYY-MM-DD.jsonl.gz projections")
    modes.add_argument("--download", action="store_true", help="fetch nine fixed public snapshots (~610 MB)")
    args = p.parse_args()
    print(json.dumps(replay(args.sources, projections=args.projections), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
