"""Lint, install or run a data-only rule pack on local evidence."""

import argparse
import csv
import json
from pathlib import Path
import re
import sys
import zlib
from tempfile import TemporaryDirectory

from . import claim_v3, claims, drift, policy
from .projects import json_bytes
from .snapshots import Snapshot, digest, safe_path

_NAME = re.compile(r"[a-z][a-z0-9-]{0,47}/[a-z][a-z0-9-]{0,47}")
_VERSION = re.compile(r"(?:0|[1-9][0-9]{0,7})(?:\.(?:0|[1-9][0-9]{0,7})){2}")


def bundled_registry():
    """Use the installed resources or the source tree, never an ambient ./packs."""
    package = Path(__file__).resolve().parents[1]
    wheel = package / "packs" / "registry.json"
    if wheel.is_file():
        return wheel
    if (package.parent / "pyproject.toml").is_file():
        return package.parent / "packs" / "registry.json"
    raise ValueError("missing bundled registry")


def _read(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a regular registry or pack file")
    with path.open("rb") as handle:
        data = handle.read(claim_v3.MAX_BYTES + 1)
    if len(data) > claim_v3.MAX_BYTES:
        raise ValueError("registry or pack exceeds 4 MiB")
    return data


def _registry(path):
    index = claims._decode(_read(path))
    if not isinstance(index, dict) or not index:
        raise ValueError("expected a nonempty pack index")
    for name, pin in index.items():
        if (not _NAME.fullmatch(name) or not isinstance(pin, dict)
                or set(pin) != {"version", "sha256", "deprecated"} or type(pin["deprecated"]) is not bool
                or not isinstance(pin["version"], str) or not _VERSION.fullmatch(pin["version"])
                or not isinstance(pin["sha256"], str) or not re.fullmatch("[a-f0-9]{64}", pin["sha256"])):
            raise ValueError("invalid pack name, version, digest or deprecation flag")
    return index


def _check(pack, name, version):
    if (not isinstance(pack, dict)
            or set(pack) != {"name", "version", "maintainers", "fields", "graph", "snapshots", "expected"}
            or pack["name"] != name or pack["version"] != version or not isinstance(pack["snapshots"], list)
            or len(pack["snapshots"]) != 2 or pack["snapshots"][0] == pack["snapshots"][1]
            or not all(isinstance(v, str) and re.fullmatch("[0-9a-f]{64}", v) for v in pack["snapshots"])):
        raise ValueError("pack identity or history mismatch")
    team = pack["maintainers"]
    if (not isinstance(team, list) or not 1 <= len(team) <= 16
            or not all(isinstance(v, str) and re.fullmatch("[a-zA-Z0-9][a-zA-Z0-9-]{0,38}", v) for v in team)
            or len({v.lower() for v in team}) != len(team)):
        raise ValueError("expected distinct maintainer handles")
    graph = claim_v3.parse(json_bytes(pack["graph"]))
    leaves = [node for node in graph["nodes"].values() if "field" in node]
    if pack["fields"] != sorted({node["field"] for node in leaves}):
        raise ValueError("fields or selectors differ from the archived test contract")
    return graph


def _workflow_replay(graph, ids, fixture, root):
    from importlib import resources
    from . import unified
    cells = [n for n in graph["nodes"].values() if "field" in n]
    if any(n["field"] != "workflow.cell" or n["row_id"] != "@row" for n in cells):
        raise ValueError("expected a portable one-row workflow pack")
    key = cells[0]["key"]
    if key not in ("gene_id", "allele"):
        raise ValueError("unknown pack test profile")
    kind = "rna" if key == "gene_id" else "variant"
    for side, pin in zip(("baseline", "current"), ids):
        name = side + ".tsv"
        data = (_read(fixture / name) if fixture else
                resources.files("biomount").joinpath("data").joinpath("pack-" + kind + "-" + name).read_bytes())
        if digest(data) != pin:
            raise ValueError("workflow fixture digest mismatch")
        (root / name).write_bytes(data)
    (root / "params.json").write_bytes(b"{}")
    (root / "rules.json").write_bytes(json_bytes(graph))
    selection = argparse.Namespace(rules=root / "rules.json", test=None, column=None,
                                   claim_id=None, equals=None, row="Example", key=key)
    config = dict(workflow="nf-core/differentialabundance" if kind == "rna" else "nf-core/sarek",
                  params="params.json", revision="control", before="baseline.tsv", table="current.tsv",
                  trace=None, taxon=None, assembly=None, public_table=True, with_study=False,
                  bh_family=None, rules=unified._rules(selection))
    if kind == "rna":
        (root / "family.txt").write_bytes(b"Example\nOther\n")
        config["bh_family"] = "family.txt"
    _, prepared = unified.build(root / "biomount.lock", dict(paper=None, bindings=[], workflow=config))
    return claim_v3.evaluate(*prepared)


def _replay(graph, ids, fixture):
    # Default to the package-owned public example. A pack cannot choose
    # a local input, path, executable, download URL or alternate test runner.
    from .study import init_pair

    with TemporaryDirectory() as tmp:
        if any(n.get("field") == "workflow.cell" for n in graph["nodes"].values()):
            _, files = _workflow_replay(graph, ids, fixture, Path(tmp))
        else:
            if fixture is None:
                fixture = Path(tmp) / "study"
                init_pair(fixture)
            snaps = {s: Snapshot(fixture / s, expected=pin) for s, pin in zip(("baseline", "current"), ids)}
            _, files = claim_v3.evaluate(snaps, drift.compare(**snaps), graph)
        result = claims._decode(files["claims.json"])
        claim_v3.verify(result, files)
        return {r["id"]: r["status"] for r in result["claims"]}


def _load(name, registry, sha256, writing=False):
    pin = _registry(registry).get(name)
    if pin is None:
        raise ValueError("pack not in local registry")
    if writing and pin["deprecated"]:
        raise ValueError("deprecated packs can only be linted")
    version = pin["version"]
    raw = _read(safe_path(registry.parent.resolve(), f"{name}/{version}.json"))
    if digest(raw) != pin["sha256"] or (sha256 is not None and pin["sha256"] != sha256):
        raise ValueError("pack digest mismatch")
    return pin, claims._decode(raw)


def check(name, registry, *, sha256=None, out=None, fixture=None, row=None, run=None):
    pin, pack = _load(name, registry, sha256, out is not None or run is not None)
    version = pin["version"]
    if isinstance(pack, dict) and pack.get("profile") == "native":
        from . import native_packs
        native_packs.check(pack, name, version)
        if fixture is not None or row is not None:
            raise ValueError("native policies take evidence through bm pack run")
        if run is not None:
            return native_packs.command(pack, run, pin["sha256"])
        proof = native_packs.replay(pack, pin["sha256"])
        if out is not None:
            from .capture import _publish
            _publish(out, pack)
        return {**pin, **pack, "installed": out is not None,
                "replayed": {"status": proof["result"]["status"], "receipt_sha256": proof["receipt_sha256"]}}
    if run is not None:
        raise ValueError("run requires a native pack, use bm pack list")
    if isinstance(pack, dict) and pack.get("profile") == "linked":
        if fixture is not None or row is not None and (not row.isprintable() or not 1 <= len(row) <= 256):
            raise ValueError("profiles use local controls and a printable row ID")
        from . import linked_study, capture, native_packs
        plan, observed = linked_study.profile(pack, name, version, row or "Example")
        if out is not None:
            capture._publish(out, plan)
        return {**pin, "name": name, "plan_sha256": digest(json_bytes(plan)), "scope": pack["scope"],
                "synthetic_controls": True, "manual_template": True, "replacement": native_packs.SUCCESSORS.get(name),
                "replayed": observed, "installed": out is not None}
    if row is not None:
        raise ValueError("--row applies to linked profiles")
    graph = _check(pack, name, version)
    with policy.mount("offline"):
        observed = _replay(graph, pack["snapshots"], fixture)
        if pack["expected"] != observed or "undetermined" in observed.values():
            raise ValueError("historical replay differs from expected determinate outcomes")
        if out is not None:
            from .capture import _publish
            _publish(out, graph)
    return {**pin, "name": name, "rules_sha256": digest(json_bytes(graph)), "replayed": observed,
            "installed": out is not None}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="bm pack", description=__doc__, allow_abbrev=False)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("list", help="list native evidence reviews")
    for action in ("lint", "install", "run"):
        command = sub.add_parser(action, allow_abbrev=False)
        command.add_argument("name", help="registry key, e.g. clinvar/review-stars")
        command.add_argument("--registry", type=Path, help="explicit alternative to the bundled registry")
        command.add_argument("--sha256", help="independent pin of the pack file")
        if action == "run":
            command.add_argument("files", type=Path, nargs="*", help="primary local evidence")
            command.add_argument("--demo", action="store_true", help="replay this pack's pinned public example")
            command.add_argument("--source", action="append", default=[], metavar="ROLE=FILE")
            command.add_argument("--set", dest="settings", action="append", default=[], metavar="FIELD=VALUE")
            command.add_argument("--installed", type=Path, help="require this installed policy")
            from . import delta_shards
            delta_shards.add_options(command)
            dest = command.add_mutually_exclusive_group()
            dest.add_argument("--out", type=Path, help="write a new private receipt")
            dest.add_argument("--check", type=Path, help="recompute and verify an existing receipt")
            command.add_argument("--summary", action="store_true")
        else:
            command.add_argument("--fixture", type=Path, help="public test pair containing baseline/ and current/")
        if action == "install":
            command.add_argument("--out", type=Path, required=True, help="new rules file or linked plan")
            command.add_argument("--row", help="item ID in evidence.tsv for linked profiles")
    args = parser.parse_args(argv)
    try:
        if args.action == "list":
            from .native_packs import SPECS
            result = [check(name, bundled_registry()) for name in SPECS]
        else:
            result = check(args.name, args.registry or bundled_registry(), sha256=args.sha256,
                           fixture=getattr(args, "fixture", None), out=args.out if args.action == "install" else None,
                           row=getattr(args, "row", None), run=args if args.action == "run" else None)
    except (ValueError, OSError, TypeError, KeyError, OverflowError, IndexError, AttributeError, RecursionError,
            csv.Error, EOFError, zlib.error) as error:
        print(f"bm pack: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, indent=2))
    return 0
