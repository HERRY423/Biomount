"""Replay a workflow study from confined inputs, with one graph and one portable pin."""

import argparse
import csv
import json
from pathlib import Path
import re

from . import capture, claim_v3, claims, drift, execution, study, workflow_adapter as adapter
from .projects import json_bytes
from .snapshots import digest, safe_path

FORMAT = "https://biomount.dev/lock/v2"
RECORD = "workflow/selection.json"


def _read(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected regular study input")
    with path.open("rb") as stream:
        data = stream.read(claim_v3.MAX_BYTES + 1)
    if len(data) > claim_v3.MAX_BYTES:
        raise ValueError("study input exceeds 4 MiB")
    return data


def _cell(value, numeric, name):
    if value.strip().lower() in {"", "na", "n/a", "nan", "null", "."}:
        return None
    if not numeric:
        if not value.isprintable() or len(value) > 500:
            raise ValueError("invalid text cell")
        return value
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?", value):
        raise ValueError("expected a decimal cell")
    number = claims.parse_float(value)
    if abs(number) >= 2**53 or (name in ("pvalue", "padj", "FDR", "q_value", "AF") and not 0 <= number <= 1):
        raise ValueError("workflow value outside field bounds")
    return number


def _rules(args):
    if args.rules:
        if args.test or args.claim_id or args.column or args.equals is not None:
            raise ValueError("supply a graph or a test, not both")
        graph = claim_v3.parse(_read(args.rules))
        for node in graph["nodes"].values():
            if node.get("row_id") == "@row":
                node["row_id"] = args.row
        if any(n.get("field") == "workflow.cell" and (n["row_id"], n["key"]) != (args.row, args.key)
               for n in graph["nodes"].values()):
            raise ValueError("bound row or key differs from requested workflow selector")
        return claim_v3.parse(json_bytes(graph))
    tests = args.test
    if args.column or args.equals is not None:
        if tests or not args.column or args.equals is None:
            raise ValueError("use --test or --column with --equals")
        tests = [(args.column, "==", json.dumps(args.equals))]
    if not tests:
        raise ValueError("provide --test COLUMN OP VALUE or --rules")
    terms = []
    for column, op, raw in tests:
        try:
            target = claims._decode(raw.encode())
        except json.JSONDecodeError:
            target = raw
        terms.append(dict(field="workflow.cell", record=RECORD, column=column, key=args.key,
                          row_id=args.row, op=op, value=target))
    return claim_v3._migrate({"claims": [{"id": args.claim_id or "result", "all": terms}]})


def _inputs(root, args):
    def rel(path):
        if not path:
            return None
        name = Path(path).absolute().relative_to(root).as_posix()
        safe_path(root, name)
        return name
    if bool(args.paper) != bool(args.bind):
        raise ValueError("use --paper with --bind")
    config = {"paper": rel(args.paper), "bindings": args.bind or [], "workflow": None}
    if getattr(args, "workflow", None):
        if not args.table or not args.row or not args.key or args.params == "-" or args.out.parent.resolve() != root:
            raise ValueError("use a file for params, --table, --key and --row and place the lock in --root")
        config["workflow"] = {**{k: rel(getattr(args, k)) for k in ("params", "table", "before", "bh_family", "trace")},
                              **{k: getattr(args, k) for k in ("workflow", "revision", "taxon", "assembly",
                                                               "public_table", "with_study")},
                              "rules": _rules(args)}
    return config


def _workflow(root, path, recipe):
    expected = {"workflow", "revision", "params", "trace", "table", "before", "bh_family",
                "taxon", "assembly", "public_table", "with_study", "rules"}
    if (set(recipe) != expected or recipe["workflow"] not in adapter.PIPELINES or recipe["taxon"] not in (None, *adapter.TAXA)
            or recipe["assembly"] not in (None, "GRCh37", "GRCh38") or recipe["assembly"] and recipe["taxon"]
            or any(type(recipe[k]) is not bool for k in ("public_table", "with_study"))):
        raise ValueError("invalid workflow context")
    graph = claim_v3.parse(json_bytes(recipe["rules"]))
    cells = [n for n in graph["nodes"].values() if n.get("field") == "workflow.cell"]
    if not cells or len({(n["key"], n["row_id"]) for n in cells}) != 1 or len(cells) > 128:
        raise ValueError("select one workflow row with at most 128 tests")
    columns = {}
    for term in cells:
        numeric = not isinstance(term["value"], str)
        if columns.setdefault(term["column"], numeric) != numeric:
            raise ValueError("mixed types for one column")

    def source(name):
        name = recipe[name]
        return safe_path(root, name) if name is not None else None

    args = argparse.Namespace(**recipe, root=root, out=path, column=cells[0]["column"],
                              row=cells[0]["row_id"], key=cells[0]["key"], claim_id=None, equals=None)
    args.table, args.bh_family, args.trace = source("table"), source("bh_family"), source("trace")
    if not args.table:
        raise ValueError("expected a workflow table")
    if args.trace and not args.trace.is_file():
        raise ValueError("expected a regular trace")
    result = adapter.lock(args, _read(source("params")), columns=columns)
    result["reader_sha256"] = execution.digest([digest(Path(p).read_bytes().replace(b"\r\n", b"\n"))
                                                 for p in (__file__, adapter.__file__)])
    after = result.pop("table")
    before = (adapter._cell(source("before"), args.key, args.row, args.column, args.bh_family, args.taxon,
                            args.assembly, columns=columns) if recipe["before"] else after)
    artifacts = {}
    for side, table in zip(study.SIDES, (before, after)):
        selection = table["selection"]
        values = {k: _cell(v, columns[k], k) for k, v in selection["cells"].items()}
        artifacts[side] = {**selection, "cells": values, "table_sha256": table["sha256"], "size": table["size"]}
    return result, artifacts, graph


class Projection:
    """Extend a verified source with one immutable table row. No external paths at evaluation time."""

    def __init__(self, base, artifact, assembly, public, anchor):
        self.base, self.artifact = base, artifact
        self.contains_sample_data = not public
        self.id = execution.digest([anchor, base.id if base else None, artifact])
        self.manifest = dict(base.manifest) if base else {
            "execution": {"mode": "offline"}, "assembly": assembly, "evidence": []}
        if artifact:
            provenance = {k: artifact[k] for k in ("table_sha256", "row_sha256", "key", "row")}
            if "identity" in artifact:
                provenance.update(artifact["identity"])
            self.manifest["entities"] = {**self.manifest.get("entities", {}), RECORD: provenance}
        self.files = base.files if base else {}
        self.raw = json_bytes(artifact)
        self.ref = "sha256:" + digest(self.raw)

    def evidence_path(self, path):
        if self.artifact and path in (RECORD, self.ref):
            return RECORD
        return self.base.evidence_path(path) if self.base else None

    def read(self, path):
        if self.artifact and path in (RECORD, self.ref):
            return "application/json", self.raw
        if self.base:
            return self.base.read(path)
        if path == "project.json":
            return "application/json", json_bytes({"privacy": "offline"})
        raise ValueError("unknown workflow record")


def build(path, config):
    root = path.parent.resolve()
    if set(config) != {"workflow", "paper", "bindings"} or not isinstance(config["bindings"], list):
        raise ValueError("invalid study inputs")
    recipe = config["workflow"]
    if recipe is not None and not recipe:
        raise ValueError("empty workflow configuration")
    sources, artifacts, snaps = {}, {}, {}
    graph = {"format": claim_v3.FORMAT, "nodes": {}, "claims": []}
    if recipe:
        sources["pipeline"], artifacts, graph = _workflow(root, path, recipe)
    if not recipe or recipe["with_study"]:
        sources["study"], snaps, base = study._study(root)
        if any(k in base["nodes"] and base["nodes"][k] != v for k, v in graph["nodes"].items()):
            raise ValueError("conflicting node IDs")
        graph = claim_v3.parse(json_bytes({"format": graph["format"], "nodes": {**base["nodes"], **graph["nodes"]},
                                           "claims": base["claims"] + graph["claims"]}))
    if not graph["claims"]:
        raise ValueError("empty study")
    bindings = None
    if bool(config["paper"]) != bool(config["bindings"]):
        raise ValueError("expected manuscript and bindings together")
    if config["paper"]:
        from . import watch_lock
        bindings = watch_lock.bind(safe_path(root, config["paper"]), config["bindings"])
        if {b["claim"] for b in bindings["bindings"]} - {r["id"] for r in graph["claims"]}:
            raise ValueError("unknown manuscript claim")
    doc = {"format": FORMAT, "inputs": config, "sources": sources, "artifacts": artifacts,
           "bindings": bindings, "graph_sha256": execution.digest(graph)}
    anchor = digest(json_bytes(doc))
    if len(json_bytes(doc)) > claim_v3.MAX_BYTES:
        raise ValueError("lock exceeds 4 MiB")
    assembly = (recipe or {}).get("assembly") or sources.get("pipeline", {}).get("labels", {}).get("genome")
    if snaps and assembly and any(s.manifest["assembly"] != assembly for s in snaps.values()):
        raise ValueError("workflow and study assemblies differ")
    report = drift.compare(**snaps) if snaps else {"items": [], "claims": []}
    report.update(drift_id="sha256:" + execution.digest([report.get("drift_id"), anchor]),
                  contains_sample_data=bool(recipe and not recipe["public_table"]))
    pair = {side: Projection(snaps.get(side), artifacts.get(side), assembly or "unspecified",
                            not report["contains_sample_data"], anchor) for side in study.SIDES}
    return doc, (pair, report, graph)


def create(args):
    path = args.out
    doc, _ = build(path, _inputs(args.root.resolve(), args))
    pin = digest(json_bytes(doc))
    if args.check:
        study._check(path, doc)
        if args.expect is not None and args.expect != pin:
            raise ValueError("unexpected lock digest")
    elif args.expect is not None:
        raise ValueError("--expect requires --check")
    else:
        capture._publish(path, doc)
    print(json.dumps({"sha256": pin, "format": FORMAT, "graph_sha256": doc["graph_sha256"]}))
    return 0


def replay(path, raw):
    try:
        doc, prepared = build(path, claims._decode(raw)["inputs"])
        study._check(path, doc)
        if json_bytes(doc) != raw:
            raise ValueError("changed lock")
        return doc, prepared
    except (TypeError, AttributeError, IndexError, KeyError, RecursionError, csv.Error, OSError, ValueError) as exc:
        raise ValueError("unified lock differs from its inputs or graph") from exc


def execute(command, path, raw, tail, parser):
    doc, prepared = replay(path, raw)
    if command == "publish":
        from . import bcr
        return bcr.main(tail, prepared=prepared)
    if command == "cite" or (command == "verify" and tail[:1] == ["--grounded"]):
        from . import grounded
        compiler = grounded.ReportCompiler.from_verified(*prepared)
        return grounded.main([command, *(tail if command == "cite" else tail[1:])], compiler=compiler)
    result, files = claim_v3.evaluate(*prepared)
    if command in ("trace", "watch"):
        if tail:
            parser.error("unexpected arguments")
        proof = json.loads(files["claims.json"])
        result["claims"] = [{k: row[k] for k in ("id", "status", "logical")} for row in proof["claims"]]
        if command == "trace" and not proof["redacted"]:
            result.update(dependencies=json.loads(files["dependencies.json"]), bindings=doc["bindings"])
        print(json.dumps(result))
        return 0
    target = parser.add_mutually_exclusive_group(required=True)
    if command == "claim":
        target.add_argument("--out", type=Path)
    target.add_argument("--verify", type=Path)
    parser.add_argument("--expect")
    parser.add_argument("--fail-on", choices=["any", *claims.STATUSES[1:]])
    args = parser.parse_args(["--locked", str(path), *tail])
    if args.expect is not None and args.expect != result["evaluation_id"]:
        raise ValueError("unexpected evaluation digest")
    claims.publish(files, getattr(args, "out", None), args.verify)
    print(json.dumps(result))
    counts = result["summary"]
    return int(any(counts[k] for k in claims.STATUSES[1:]) if args.fail_on == "any" else bool(counts.get(args.fail_on)))
