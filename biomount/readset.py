"""Record exactly which frozen bytes a local consumer accepted and subsequently cited."""

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from . import row_evidence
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


DEPENDENCIES = "biomount.claim.dependencies.v1"


def _pin(value):
    if not isinstance(value, str) or not re.fullmatch("[0-9a-f]{64}", value):
        raise ValueError("expected a lowercase SHA-256 digest")
    return value


def _key(value):
    if (not isinstance(value, str) or not value.strip() or len(value.encode()) > 8192
            or any(ord(c) < 32 for c in value)):
        raise ValueError("invalid dependency key")
    return value


def dependency_manifest(snapshot_id, rules_sha256, rows):
    """Build a graph in original claim order. Include dependencies of *every* branch."""
    claims, names = [], set()
    for name, keys in rows:
        name = claim_id(name)
        if name in names or isinstance(keys, (str, bytes, dict)):
            raise ValueError("expected distinct claims and dependency collections")
        names.add(name)
        deps = sorted({_key(key) for key in keys})
        if not deps:
            raise ValueError("claim without dependencies")
        claims.append({"id": name, "dependencies": deps})
    if not claims:
        raise ValueError("empty dependency graph")
    return {"format": DEPENDENCIES, "snapshot_id": _pin(snapshot_id), "rules_sha256": _pin(rules_sha256),
            "claims": claims}


def selection(snapshot, path, pointer=None, start=0, end=None, *, private=False, selector=None):
    path = snapshot.evidence_path(path)
    if path is None:
        raise ValueError("a read-set entry must select a frozen evidence record")
    raw = snapshot.read(path)[1]
    record = json.loads(raw)
    extra = {}
    if selector is not None:
        if pointer is not None:
            raise ValueError("a table row cannot also select a JSON pointer")
        extra, data = row_evidence.read(snapshot, path, record, selector, private or snapshot.contains_sample_data)
    else:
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
            "payload_sha256": digest(block), **extra}
    if private or snapshot.contains_sample_data:
        ref = "sha256:" + desc["record_sha256"]
        if snapshot.evidence_path(ref) != path:
            raise ValueError("ambiguous sample evidence reference")
        desc.update(path=ref, entity=None, source_releases={})
    return desc, block


class ReadSet:
    def __init__(self, snapshot, path, *, private=False):
        self.snapshot = snapshot
        self.path = Path(path).resolve() if path is not None else None
        self.private = private or snapshot.contains_sample_data

    def load(self, value=None):
        if value is None:
            value = json.loads(self.path.read_bytes())
        if isinstance(value, dict) and self.private and "contains_sample_data" not in value:
            raise ValueError("legacy sample read set lacks a privacy marker. Repeat evidence read and cite in a new file")
        if (not isinstance(value, dict) or value.get("format") != FORMAT or value.get("snapshot_id") != self.snapshot.id
                or value.get("contains_sample_data", False) is not self.private
                or not isinstance(value.get("reads"), dict) or not isinstance(value.get("citations"), dict)):
            raise ValueError("read set does not match the baseline snapshot or schema")
        return value

    def empty(self):
        return {"format": FORMAT, "snapshot_id": self.snapshot.id, "contains_sample_data": self.private,
                "reads": {}, "citations": {}}

    def edit(self, change):
        _safe_output(self.path)
        with locked(self.path.with_name(self.path.name + ".lock")):
            value = self.load() if self.path.exists() else self.empty()
            change(value)
            atomic_json(self.path, value)

    def deliver(self, path, send, *, pointer=None, start=0, end=None, boundary="client-accepted", row=None, column=None):
        """send(bytes) returns the exact accepted byte count after the consumer has acknowledged delivery."""
        if boundary not in ("stdout-flushed", "client-accepted"):
            raise ValueError("unknown delivery boundary")
        path, selector = self._target(path, pointer, row, column)
        desc, block = selection(self.snapshot, path, pointer, start, end, private=self.private, selector=selector)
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
            expected, _ = selection(self.snapshot, desc["path"], desc["pointer"], *bounds, private=self.private,
                                    selector=desc.get("selector"))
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
                groups[desc["path"], desc["pointer"], desc["boundary"], json_bytes(desc.get("selector"))].append(desc)
            if not all(self.complete(group) for group in groups.values()):
                raise ValueError("citation requires a complete delivered selection")
        return value

    def verified(self, data=None, *, require=()):
        raw = json.loads(self.path.read_bytes() if data is None else data)
        required = {claim_id(key) for key in require}
        if isinstance(raw, dict) and raw.get("format") == "biomount.model-read-set.v1":
            value = model_citations(self.snapshot, raw, private=self.private, required=required)
        else:
            value = self.validate(self.load(raw))
        missing = required - value["citations"].keys()
        if missing:
            # Do not print potentially sensitive claim labels to shared CI logs.
            raise ValueError(f"{len(missing)} required claims lack complete delivered citations")
        return value

    @staticmethod
    def complete(selections):
        covered = 0
        for start, end in sorted(d["byte_range"] for d in selections):
            if start > covered:
                return False
            covered = max(covered, end)
        return covered == selections[0]["selection_size"]

    def _target(self, path, pointer, row, column):
        if row is not None and pointer is None:
            return row_evidence.from_path(path, row, column)
        if row is not None or column is not None:
            raise ValueError("use --row with a TSV path and optional --column, without --pointer")
        return path, None

    def cite(self, path, pointer, claim, *, row=None, column=None):
        claim_id(claim)
        path, selector = self._target(path, pointer, row, column)
        if selector:
            selector = row_evidence.public_selector(selector, self.private)
        path = self.snapshot.evidence_path(path)

        def add(value):
            self.validate(value)
            groups = defaultdict(list)
            for k, entry in value["reads"].items():
                d = entry["selection"]
                if (entry["delivered"] and self.snapshot.evidence_path(d["path"]) == path and d["pointer"] == pointer
                        and d.get("selector") == selector):
                    groups[d["boundary"]].append(k)
            keys = [k for group in groups.values() if self.complete([value["reads"][i]["selection"] for i in group])
                    for k in group]
            if not keys:
                raise ValueError("citation requires a complete delivered selection of this path and pointer")
            value["citations"][claim] = sorted(set(value["citations"].get(claim, [])) | set(keys))

        self.edit(add)


def model_citations(snapshot, receipt, *, private=False, required=()):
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
            if row.get("field") in required:
                raise ValueError("required claim includes an unsupported model citation")
            continue
        raw = snapshot.read(path)[1]
        covered = 0
        for start, end in sorted(spans.get(path, [])):
            if start > covered:
                break
            covered = max(covered, end)
        if covered != len(raw.decode()) or row.get("delivered_sha256") != digest(raw):
            raise ValueError("cited model evidence lacks complete acknowledged coverage")
        desc, _ = selection(snapshot, path, private=private)
        desc["boundary"] = "model-api-acknowledged"
        key = digest(json_bytes(desc))
        reads[key] = {"selection": desc}
        claim = claim_id(row["field"])
        if key not in citations.setdefault(claim, []):
            citations[claim].append(key)
    return {"reads": reads, "citations": citations, "contains_sample_data": private or snapshot.contains_sample_data}


def _workspace_selection(args):
    from .observations import field_pointer
    from .workspace import Workspace

    if args.side is None:
        raise ValueError("--workspace requires --side baseline or current")
    view = Workspace(args.workspace, args.expect)
    report = view.verify(replay=True)
    snapshot = view.snapshots[args.side]
    if args.verb != "verify-reads":
        if args.path is not None or args.pointer is not None or args.item is None:
            raise ValueError("select a workspace --item without a path or --pointer")
        if not 0 <= args.item < len(report["items"]):
            raise ValueError("workspace item is outside the comparison")
        item = report["items"][args.item]
        ref = item[args.side + "_ref"]
        path = snapshot.evidence_path(ref["record"]) if ref else None
        if path is None or snapshot.files[path]["sha256"] != ref["sha256"]:
            raise ValueError("no unique source record for this side of the comparison")
        if args.row is not None:
            field = item["evidence"]
            if field not in row_evidence.TABLES:
                raise ValueError("this comparison field has no selectable rows")
            args.path = path.rpartition("/")[0] + "/" + row_evidence.TABLES[field][0]
            return ReadSet(snapshot, args.read_set, private=report["contains_sample_data"])
        pointer = field_pointer(item, args.side, json.loads(snapshot.read(path)[1]))
        if pointer is None:
            raise ValueError("no directly recorded field on this side. Inspect the source record and comparison instead")
        args.path, args.pointer = path, pointer
    return ReadSet(snapshot, args.read_set, private=report["contains_sample_data"])


def command(argv):
    parser = argparse.ArgumentParser(prog="biomount evidence")
    sub = parser.add_subparsers(dest="verb", required=True)
    for verb in ("read", "cite", "verify-reads"):
        p = sub.add_parser(verb)
        source = p.add_mutually_exclusive_group(required=True)
        source.add_argument("--snapshot", type=Path)
        source.add_argument("--workspace", type=Path)
        p.add_argument("--side", choices=("baseline", "current"), help="required for workspace reads")
        p.add_argument("--expect", help="expected workspace or snapshot ID")
        p.add_argument("--read-set", type=Path, required=True)
        if verb != "verify-reads":
            p.add_argument("path", nargs="?")
            p.add_argument("--item", type=int, help="zero-based item number in the workspace comparison")
            p.add_argument("--pointer", help="RFC 6901 pointer; ranges then address the rendered JSON value")
            p.add_argument("--row", type=json.loads, help="exact biological key as a JSON object on a supported TSV")
            p.add_argument("--column", help="select one typed column of --row")
        if verb == "read":
            p.add_argument("--start", type=int, default=0)
            p.add_argument("--end", type=int)
        if verb == "cite":
            p.add_argument("--claim", required=True)
        if verb == "verify-reads":
            p.add_argument("--require-claim", action="append", default=[], metavar="ID",
                           help="require a complete delivered citation for this claim (repeatable)")
            p.add_argument("--require-claims-from", type=Path, metavar="DEPENDENCIES",
                           help="require all declared and referenced claims in a workflow specification")
    args = parser.parse_args(argv)
    if args.workspace:
        reads = _workspace_selection(args)
    else:
        if args.side or getattr(args, "item", None) is not None:
            raise ValueError("--side and --item require --workspace")
        if args.verb != "verify-reads" and not args.path:
            raise ValueError("--snapshot requires a record path")
        snapshot = Snapshot(args.snapshot, args.expect)
        snapshot.verify()
        reads = ReadSet(snapshot, args.read_set)
    if args.verb == "read":
        def output(block):
            size = sys.stdout.buffer.write(block)
            sys.stdout.buffer.flush()
            return size
        reads.deliver(args.path, output, pointer=args.pointer, start=args.start, end=args.end,
                      boundary="stdout-flushed", row=args.row, column=args.column)
    elif args.verb == "cite":
        reads.cite(args.path, args.pointer, args.claim, row=args.row, column=args.column)
    else:
        data = reads.path.read_bytes()
        # Mixed comparisons redact both sides, even a public snapshot. Only
        # tighten verification here. Private snapshots always require redaction.
        raw = json.loads(data)
        if isinstance(raw, dict) and raw.get("format") == FORMAT and raw.get("contains_sample_data") is True:
            reads.private = True
        required = set(args.require_claim)
        if args.require_claims_from:
            from .workflow import declared_claims
            claims = declared_claims(json.loads(args.require_claims_from.read_bytes()))
            if not claims:
                raise ValueError("no claims in the supplied dependency file")
            required.update(claims)
        try:
            reads.verified(data, require=required)
        except (KeyError, TypeError, AttributeError, RecursionError) as exc:
            raise ValueError("malformed delivery receipt") from exc
        print(digest(data))
    return 0
