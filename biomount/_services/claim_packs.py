"""Check and install a data-only v3 rule graph from a local registry."""

import argparse
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from . import claim_v3, claims, drift, policy
from .projects import json_bytes
from .snapshots import Snapshot, digest, safe_path

_NAME = re.compile(r"[a-z][a-z0-9-]{0,47}/[a-z][a-z0-9-]{0,47}")
_VERSION = re.compile(r"(?:0|[1-9][0-9]{0,7})(?:\.(?:0|[1-9][0-9]{0,7})){2}")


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


def check(name, registry, *, sha256=None, out=None, fixture=None, row=None):
    pin = _registry(registry).get(name)
    if pin is None:
        raise ValueError("pack not in local registry")
    if out is not None and pin["deprecated"]:
        raise ValueError("deprecated packs can only be linted")
    version = pin["version"]
    raw = _read(safe_path(registry.parent.resolve(), f"{name}/{version}.json"))
    if digest(raw) != pin["sha256"] or (sha256 is not None and pin["sha256"] != sha256):
        raise ValueError("pack digest mismatch")
    pack = claims._decode(raw)
    if isinstance(pack, dict) and pack.get("profile") == "linked":
        if fixture is not None or row is not None and (not row.isprintable() or not 1 <= len(row) <= 256):
            raise ValueError("profiles use local controls and a printable row ID")
        from . import linked_study, capture
        plan, observed = linked_study.profile(pack, name, version, row or "Example")
        if out is not None:
            capture._publish(out, plan)
        return {**pin, "name": name, "plan_sha256": digest(json_bytes(plan)), "scope": pack["scope"],
                "synthetic_controls": True, "replayed": observed, "installed": out is not None}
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
    for action in ("lint", "install"):
        command = sub.add_parser(action, allow_abbrev=False)
        command.add_argument("name", help="registry key, e.g. clinvar/review-stars")
        command.add_argument("--registry", type=Path, default=Path("packs/registry.json"))
        command.add_argument("--sha256", help="independent pin of the pack file")
        command.add_argument("--fixture", type=Path, help="public test pair containing baseline/ and current/")
        if action == "install":
            command.add_argument("--out", type=Path, required=True, help="new rules file or linked plan")
            command.add_argument("--row", help="item ID in evidence.tsv for linked profiles")
    args = parser.parse_args(argv)
    try:
        result = check(args.name, args.registry, sha256=args.sha256, fixture=args.fixture,
                       out=getattr(args, "out", None), row=getattr(args, "row", None))
    except (ValueError, OSError, TypeError, KeyError, OverflowError, IndexError, AttributeError, RecursionError) as error:
        print(f"bm pack: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, indent=2))
    return 0
