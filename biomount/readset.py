"""Record exactly which frozen bytes a local consumer accepted and subsequently cited."""

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from .discovery import at
from .projects import json_bytes
from .recheck import _safe_output
from .snapshots import Snapshot, digest
from .storage import atomic_json, locked

FORMAT = "biomount.read-set.v1"


def claim_id(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-zA-Z0-9][A-Za-z0-9_.-]{0,95}", value):
        raise ValueError("invalid claim identifier")
    return value


def selection(snapshot, path, pointer=None, start=0, end=None):
    if not isinstance(path, str) or path not in snapshot.manifest["evidence"]:
        raise ValueError("a read-set entry must select a frozen evidence record")
    raw = snapshot.read(path)[1]
    record = json.loads(raw)
    data = raw if pointer is None else json_bytes(at(record, pointer))
    end = len(data) if end is None else end
    if type(start) is not int or type(end) is not int or not 0 <= start < end <= len(data):
        raise ValueError("range must be a nonempty half-open byte range within the selected representation")
    block = data[start:end]
    versions = record.get("provenance", {}).get("data_versions", {})
    desc = {"path": path, "entity": snapshot.manifest.get("entities", {}).get(path),
            "assembly": snapshot.manifest["assembly"], "source_releases": {
                name: ds["release"] for name, ds in versions.get("datasets", {}).items()},
            "versions_sha256": digest(json_bytes(versions)), "record_sha256": digest(raw),
            "pointer": pointer, "byte_range": [start, end], "selection_size": len(data),
            "payload_sha256": digest(block)}
    return desc, block


class ReadSet:
    def __init__(self, snapshot, path):
        self.snapshot, self.path = snapshot, Path(path).resolve()

    def load(self, value=None):
        if value is None:
            value = json.loads(self.path.read_bytes())
        if (not isinstance(value, dict) or value.get("format") != FORMAT or value.get("snapshot_id") != self.snapshot.id
                or not isinstance(value.get("reads"), dict) or not isinstance(value.get("citations"), dict)):
            raise ValueError("read set does not match the baseline snapshot or schema")
        return value

    def edit(self, change):
        _safe_output(self.path)
        with locked(self.path.with_name(self.path.name + ".lock")):
            value = self.load() if self.path.exists() else {
                "format": FORMAT, "snapshot_id": self.snapshot.id, "reads": {}, "citations": {}}
            change(value)
            atomic_json(self.path, value)

    def deliver(self, path, send, *, pointer=None, start=0, end=None, boundary="client-accepted"):
        """send(bytes) returns the exact accepted byte count after the consumer has acknowledged delivery."""
        if boundary not in ("stdout-flushed", "client-accepted"):
            raise ValueError("unknown delivery boundary")
        desc, block = selection(self.snapshot, path, pointer, start, end)
        desc["boundary"] = boundary
        key = digest(json_bytes(desc))

        def fetched(value):
            entry = value["reads"].setdefault(key, {"selection": desc, "fetched": 0, "delivered": 0})
            entry["fetched"] += 1

        self.edit(fetched)
        accepted = send(block)
        if type(accepted) is not int or accepted != len(block):
            raise ValueError("consumer did not acknowledge the full byte range")

        def delivered(value):
            value["reads"][key]["delivered"] += 1

        self.edit(delivered)
        return key

    def validate(self, value):
        for key, entry in value["reads"].items():
            if not isinstance(entry, dict) or not isinstance(entry.get("selection"), dict):
                raise ValueError("invalid read-set entry")
            desc = entry["selection"]
            bounds = desc["byte_range"]
            if not isinstance(bounds, list) or len(bounds) != 2:
                raise ValueError("invalid read-set range")
            expected, _ = selection(self.snapshot, desc["path"], desc["pointer"], *bounds)
            boundary = desc.get("boundary")
            if (boundary not in ("stdout-flushed", "client-accepted") or {**expected, "boundary": boundary} != desc
                    or key != digest(json_bytes(desc)) or type(entry["fetched"]) is not int
                    or type(entry["delivered"]) is not int or not 0 <= entry["delivered"] <= entry["fetched"]
                    or entry["fetched"] < 1):
                raise ValueError("read-set selection or delivery receipt mismatch")
        for claim, keys in value["citations"].items():
            claim_id(claim)
            if not isinstance(keys, list) or not keys or len(set(keys)) != len(keys):
                raise ValueError("invalid citation list")
            groups = defaultdict(list)
            for key in keys:
                entry = value["reads"].get(key)
                if not entry or not entry["delivered"]:
                    raise ValueError("citation requires a delivered selection")
                desc = entry["selection"]
                groups[desc["path"], desc["pointer"], desc["boundary"]].append(desc)
            if not all(self.complete(group) for group in groups.values()):
                raise ValueError("citation requires a complete delivered selection")
        return value

    def verified(self, data=None):
        raw = json.loads(self.path.read_bytes() if data is None else data)
        if isinstance(raw, dict) and raw.get("format") == "biomount.model-read-set.v1":
            return model_citations(self.snapshot, raw)
        return self.validate(self.load(raw))

    @staticmethod
    def complete(selections):
        covered = 0
        for start, end in sorted(d["byte_range"] for d in selections):
            if start > covered:
                return False
            covered = max(covered, end)
        return covered == selections[0]["selection_size"]

    def cite(self, path, pointer, claim):
        claim_id(claim)

        def add(value):
            self.validate(value)
            groups = defaultdict(list)
            for k, entry in value["reads"].items():
                d = entry["selection"]
                if entry["delivered"] and d["path"] == path and d["pointer"] == pointer:
                    groups[d["boundary"]].append(k)
            keys = [k for group in groups.values() if self.complete([value["reads"][i]["selection"] for i in group])
                    for k in group]
            if not keys:
                raise ValueError("citation requires a complete delivered selection of this path and pointer")
            value["citations"][claim] = sorted(set(value["citations"].get(claim, [])) | set(keys))

        self.edit(add)


def model_citations(snapshot, receipt):
    """Bind benchmark client acknowledgements (Unicode spans) back to exact frozen bytes."""
    if receipt.get("snapshot_id") != snapshot.id or receipt.get("offset_unit") != "unicode_codepoint":
        raise ValueError("model receipt does not match snapshot or offset unit")
    if any(not isinstance(receipt.get(k), list) for k in ("fetched", "delivered", "cited")):
        raise ValueError("invalid model read-set tables")
    fetched, spans = set(), {}
    for row in receipt["fetched"]:
        path = row["path"]
        data = snapshot.read(path)[1]
        if row["operation"] != "read" or row["sha256"] != digest(data) or row["bytes"] != len(data):
            raise ValueError("model fetch does not match frozen bytes")
        fetched.add((row["turn"], path))
    for row in receipt["delivered"]:
        path = row["path"]
        raw = snapshot.read(path)[1]
        text = raw.decode("utf-8")
        start, end = row["start"], row["end"]
        if ((row["turn"], path) not in fetched or row["sha256"] != digest(raw) or row["length"] != len(text)
                or type(start) is not int or type(end) is not int or not 0 <= start <= end <= len(text)
                or row["text_sha256"] != digest(text[start:end].encode())):
            raise ValueError("model delivery range does not match its fetch and frozen bytes")
        spans.setdefault(path, []).append((start, end))
    reads, citations = {}, {}
    for row in receipt["cited"]:
        path = row["path"]
        if row.get("supported") is not True or path not in snapshot.manifest["evidence"]:
            continue
        raw = snapshot.read(path)[1]
        covered = 0
        for start, end in sorted(spans.get(path, [])):
            if start > covered:
                break
            covered = max(covered, end)
        if covered != len(raw.decode()) or row.get("delivered_sha256") != digest(raw):
            raise ValueError("cited model evidence lacks complete acknowledged coverage")
        desc, _ = selection(snapshot, path)
        desc["boundary"] = "model-api-acknowledged"
        key = digest(json_bytes(desc))
        reads[key] = {"selection": desc}
        claim = claim_id(row["field"])
        if key not in citations.setdefault(claim, []):
            citations[claim].append(key)
    return {"reads": reads, "citations": citations}


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount evidence")
    sub = parser.add_subparsers(dest="verb", required=True)
    for verb in ("read", "cite", "verify-reads"):
        p = sub.add_parser(verb)
        p.add_argument("--snapshot", type=Path, required=True)
        p.add_argument("--read-set", type=Path, required=True)
        if verb != "verify-reads":
            p.add_argument("path")
            p.add_argument("--pointer", help="RFC 6901 pointer; ranges then address the rendered JSON value")
        if verb == "read":
            p.add_argument("--start", type=int, default=0)
            p.add_argument("--end", type=int)
        if verb == "cite":
            p.add_argument("--claim", required=True)
    args = parser.parse_args(argv)
    snapshot = Snapshot(args.snapshot)
    snapshot.verify()
    reads = ReadSet(snapshot, args.read_set)
    if args.verb == "read":
        def output(block):
            size = sys.stdout.buffer.write(block)
            sys.stdout.buffer.flush()
            return size
        reads.deliver(args.path, output, pointer=args.pointer, start=args.start, end=args.end, boundary="stdout-flushed")
    elif args.verb == "cite":
        reads.cite(args.path, args.pointer, args.claim)
    else:
        data = reads.path.read_bytes()
        reads.verified(data)
        print(digest(data))
    return 0
