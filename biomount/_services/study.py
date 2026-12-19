"""A portable study binds two snapshot IDs and one source to a canonical claim graph."""

import argparse
from hashlib import sha256
from importlib import resources
import io
import json
import os
from pathlib import Path
import secrets
import tempfile
import zipfile

from . import claim_v3, claims, drift, execution
from .capture import _publish
from .projects import json_bytes
from .recheck import _private_output
from .snapshots import Snapshot, safe_path

ARCHIVE = "0dff61375a8e7cf6fde1b9f6c839786da0026ebfe527cafbec85c61371ff0dbe"
SOURCE = """claim below_two: clinvar.review_stars(VCV000598618, gene=BRAF) < 2.
claim reviewed: clinvar.review_stars(VCV000598618, gene=BRAF) >= 1.
"""
SIDES = ("baseline", "current")
MAX_SESSION_LOCK = 64 << 20


def init_pair(directory):
    """Create a fresh private directory. Never merge the exercise with user evidence."""
    target = Path(directory).absolute()
    _private_output(target)
    if target.is_symlink() or target.exists():
        raise ValueError("choose a new study directory")
    data = resources.files("biomount").joinpath("data").joinpath("study.zip").read_bytes()
    if sha256(data).hexdigest() != ARCHIVE:
        raise ValueError("study archive differs from its package pin")
    target.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        stage = Path(tmp).resolve() / "study"
        stage.mkdir(mode=0o700)
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            for name in archive.namelist():
                path = safe_path(stage, name)
                path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
                with path.open("xb") as f:
                    f.write(archive.read(name))
        for name in SIDES:
            Snapshot(stage / name).verify()
        (stage / "review.claim").write_bytes(SOURCE.encode())
        (stage / ".gitignore").write_bytes(b"/.review-key\n")
        with os.fdopen(os.open(stage / ".review-key", os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "wb") as key:
            key.write(secrets.token_bytes(32))
        stage.rename(target)


def _study(root):
    snaps = {side: Snapshot(safe_path(root, side)) for side in SIDES}
    for snap in snaps.values():
        snap.verify()
    if not all(claims.public_snapshot(s) for s in snaps.values()):
        raise ValueError("study locks require public, sample-free evidence")
    source = safe_path(root, "review.claim")
    with source.open("rb") as stream:
        raw = stream.read(claim_v3.MAX_BYTES + 1)
    spec = claims.decode_source(raw, source.suffix, snaps["baseline"].root)
    lock = {"format": "https://biomount.dev/lock/v1", **{k: v.id for k, v in snaps.items()},
            "source_sha256": sha256(raw).hexdigest(),
            "graph_sha256": execution.digest(spec), "claims": [r["id"] for r in spec["claims"]]}
    return lock, snaps, spec


def lock(argv):
    parser = argparse.ArgumentParser(prog="bm lock", allow_abbrev=False,
        description="Bind baseline/, current/ and review.claim to biomount.lock.",
        epilog="Use --session NAME --help for capture or --workflow PIPELINE --help for pipeline parameters. "
               "For manuscript bindings add --paper FILE --bind CLAIM LINE REFERENCE OUTPUT.")
    parser.add_argument("directory", type=Path, nargs="?", default=Path("."))
    parser.add_argument("--check", action="store_true", help="replay an existing lock")
    parser.add_argument("--expect", help="independent SHA-256 of biomount.lock")
    parser.add_argument("--paper", type=Path)
    parser.add_argument("--bind", nargs=4, action="append", metavar=("CLAIM", "LINE", "REFERENCE", "OUTPUT"))
    opts = parser.parse_args(argv)
    root = opts.directory.resolve()
    path = safe_path(root, "biomount.lock")
    if opts.bind or opts.paper:
        from . import unified
        opts.out, opts.root = path, root
        return unified.create(opts)
    if opts.check and (raw := _v2(path, opts.expect)):
        if is_session(raw):
            from . import session_review
            review = session_review.load(path, sha256(raw).hexdigest())
            print(json.dumps({"sha256": review.pin, "format": review.doc["format"], "reads": len(review.events)}))
            return 0
        from . import unified
        doc, _ = unified.replay(path, raw)
        print(json.dumps({"sha256": sha256(raw).hexdigest(), "format": doc["format"]}))
        return 0
    spec, _, _ = _study(root)
    pin = sha256(json_bytes(spec)).hexdigest()
    if opts.expect is not None and pin != opts.expect:
        raise ValueError("study differs from expected lock digest")
    if opts.check:
        _check(path, spec)
    else:
        _publish(path, spec)
    print(json.dumps({"sha256": pin, **spec}, indent=2))
    return 0


def _check(path, expected):
    raw = json_bytes(expected)
    if path.is_symlink() or not path.is_file() or path.stat().st_size != len(raw) or path.read_bytes() != raw:
        raise ValueError("lock differs from current evidence or rules")


def _v2(path, expected):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a regular lock")
    with path.open("rb") as stream:
        raw = stream.read(MAX_SESSION_LOCK + 1)
    if len(raw) > MAX_SESSION_LOCK or expected is not None and sha256(raw).hexdigest() != expected:
        raise ValueError("oversize lock or unexpected lock digest")
    try:
        data = claims._decode(raw)
        if len(raw) > claim_v3.MAX_BYTES and not (isinstance(data, dict) and is_session(raw)):
            raise ValueError("oversize lock")
        if isinstance(data, dict) and data.get("format") == "https://biomount.dev/lock/v2":
            return raw
    except RecursionError as exc:
        raise ValueError("invalid lock") from exc


def is_session(raw):
    inputs = claims._decode(raw).get("inputs")
    return isinstance(inputs, dict) and "session" in inputs


def locked(command, argv):
    """Reconstruct from fixed siblings for v1 or confined relative paths for v2."""
    if command == "serve" and any(x.partition("=")[0] == "--evidence-cache" for x in argv):
        from . import evidence_bus, server, native_graph
        parser = argparse.ArgumentParser(prog="bm serve", allow_abbrev=False,
                                         description="Expose only read-only planning tools for one pinned edition.")
        parser.add_argument("--evidence-cache", required=True, type=Path)
        parser.add_argument("--expect-snapshot", required=True)
        parser.add_argument("--expect-lock", required=True)
        parser.add_argument("--native", type=Path, help="trusted local Rust library chosen by the host")
        for key in ("--evidence-cache", "--expect-snapshot", "--expect-lock", "--native"):
            if sum(a.partition("=")[0] == key for a in argv) > 1:
                parser.error("repeated option " + key)
        opts = parser.parse_args(argv)
        native = native_graph.Kernel(opts.native) if opts.native else None
        view = evidence_bus.PlanningChannel(opts.evidence_cache, opts.expect_snapshot, opts.expect_lock, native=native)
        server.serve_stdio(snapshot=view)
        return 0
    gaps = command == "watch" and argv[:1] == ["--gaps"]
    if gaps:
        from . import gap_planner
        argv = argv[1:]
        if not any(s.partition("=")[0] == "--locked" for s in argv):
            return gap_planner.command(None, None, argv)
    p = argparse.ArgumentParser(prog=f"bm {command}", allow_abbrev=False, add_help=False)
    p.add_argument("--locked", type=Path, required=True)
    p.add_argument("--expect-lock")
    opts, tail = p.parse_known_args(argv)
    if (sum(a.partition("=")[0] == "--locked" for a in argv) != 1
            or sum(a.partition("=")[0] == "--expect-lock" for a in argv) > 1):
        p.error("provide exactly one --locked FILE")
    root = opts.locked.parent.resolve()
    raw = _v2(opts.locked, opts.expect_lock)
    if raw and is_session(raw):
        from . import session_review
        if (command == "publish" and not opts.expect_lock and
                any(x.partition("=")[0] == "--promote-public" for x in tail)):
            p.error("public projection requires the independently recorded --expect-lock")
        if command == "serve" and not opts.expect_lock:
            p.error("evidence handoff requires --expect-lock from an independent channel")
        native = None
        options = tail[:tail.index("--")] if "--" in tail else tail
        if command in ("publish", "trace", "watch", "claim", "verify") and "--grounded" not in options:
            bridge = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
            bridge.add_argument("--native", type=Path)
            if sum(s.partition("=")[0] == "--native" for s in options) > 1:
                p.error("provide only one trusted native library")
            extra, tail = bridge.parse_known_args(tail)
            if extra.native:
                from .native_graph import Kernel
                native = Kernel(extra.native)
        model = session_review.load(opts.locked, sha256(raw).hexdigest(), native=native)
        if gaps:
            return gap_planner.command(model, model.pin, tail, native=native)
        return session_review.execute(command, model, tail)
    if command == "serve":
        p.error("use a named evidence session for the handoff server")
    if raw:
        from . import unified
        if gaps:
            return gap_planner.command(unified.replay(opts.locked, raw)[1], sha256(raw).hexdigest(), tail)
        if command == "watch" and tail == ["--radar"]:
            from . import belnap
            print(json.dumps(belnap.from_verified(unified.replay(opts.locked, raw)[1])))
            return 0
        return unified.execute(command, opts.locked, raw, tail, p)
    lockfile, snaps, spec = _study(root)
    _check(opts.locked, lockfile)
    if opts.expect_lock is not None and opts.expect_lock != sha256(json_bytes(lockfile)).hexdigest():
        raise ValueError("unexpected lock digest")
    scope = claims.study_pins.set(lockfile)
    try:
        if gaps:
            return gap_planner.command((snaps, drift.compare(**snaps), spec), sha256(json_bytes(lockfile)).hexdigest(), tail)
        return _execute(command, root, snaps, spec, tail, p)
    finally:
        claims.study_pins.reset(scope)


def _execute(command, root, snaps, spec, tail, p):
    if command == "watch" and tail == ["--radar"]:
        from . import belnap
        print(json.dumps(belnap.from_verified((snaps, drift.compare(**snaps), spec))))
        return 0
    if command in ("watch", "trace"):
        if tail:
            p.error("use --locked FILE alone or with --expect-lock SHA256")
        result, files = claims.evaluate(snaps, drift.compare(**snaps), spec)
        doc = json.loads(files["claims.json"])
        data = {"evaluation_id": result["evaluation_id"], "summary": result["summary"],
                "claims": [{"id": r["id"], "status": r["status"]} for r in doc["claims"]]}
        if command == "trace":
            data["dependencies"] = json.loads(files["dependencies.json"])
        print(json.dumps(data, indent=2))
        return 0
    if any(a.partition("=")[0] in ("--baseline", "--current", "--workspace", "--rules") for a in tail):
        p.error("locked evidence and rules cannot be overridden")
    inputs = ["--baseline", str(root / "baseline"), "--current", str(root / "current"),
              "--rules", str(root / "review.claim")]
    if command == "claim" or (command == "verify" and tail[:1] != ["--grounded"]):
        if command == "verify" and not any(a.partition("=")[0] == "--verify" for a in tail):
            p.error("use --verify PROOF to replay a claim evaluation")
        return claims.command(["--graph", *inputs, *tail], prog="bm " + command)
    return dispatch(command, [*tail, *inputs])


def dispatch(command, argv):
    if command == "init":
        p = argparse.ArgumentParser(prog="bm init", description="Start an offline ClinVar study in a new directory.")
        p.add_argument("directory", type=Path)
        path = p.parse_args(argv).directory
        init_pair(path)
        print(f"Created {path}. Keep .review-key private. Run bm lock inside this directory.")
        return 0
    if command == "lock":
        if any(a.partition("=")[0] == "--plan" for a in argv):
            from . import linked_study
            return linked_study.command(argv)
        if any(a.partition("=")[0] == "--session" for a in argv):
            from . import evidence_session
            return evidence_session.command(argv)
        if any(a.partition("=")[0] == "--workflow" for a in argv):
            from . import workflow_adapter
            return workflow_adapter.main(argv)
        return lock(argv)
    if command == "publish":
        from . import bcr
        return bcr.main(argv)
    if command == "pack":
        from . import claim_packs
        return claim_packs.main(argv)
    if command == "serve":
        from . import daemon
        return daemon.main(["serve", *argv[1:]])
    if command == "cite" or (command == "verify" and argv[:1] == ["--grounded"]):
        from . import grounded
        return grounded.main([command, *(argv if command == "cite" else argv[1:])])
    raise ValueError("unsupported study operation")
