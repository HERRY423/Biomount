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
        epilog="For pipeline parameters use bm lock --workflow PIPELINE --help. "
               "Use bm claim lock for manuscript line bindings.")
    parser.add_argument("directory", type=Path, nargs="?", default=Path("."))
    parser.add_argument("--check", action="store_true", help="replay an existing lock")
    parser.add_argument("--expect", help="independent SHA-256 of biomount.lock")
    opts = parser.parse_args(argv)
    root = opts.directory.resolve()
    path = safe_path(root, "biomount.lock")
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


def locked(command, argv):
    """Reconstruct from fixed siblings. Never follow file names supplied inside a lock."""
    p = argparse.ArgumentParser(prog=f"bm {command}", allow_abbrev=False, add_help=False)
    p.add_argument("--locked", type=Path, required=True)
    p.add_argument("--expect-lock")
    opts, tail = p.parse_known_args(argv)
    if (sum(a.partition("=")[0] == "--locked" for a in argv) != 1
            or sum(a.partition("=")[0] == "--expect-lock" for a in argv) > 1):
        p.error("provide exactly one --locked FILE")
    root = opts.locked.parent.resolve()
    lockfile, snaps, spec = _study(root)
    _check(opts.locked, lockfile)
    if opts.expect_lock is not None and opts.expect_lock != sha256(json_bytes(lockfile)).hexdigest():
        raise ValueError("unexpected lock digest")
    scope = claims.study_pins.set(lockfile)
    try:
        return _execute(command, root, snaps, spec, tail, p)
    finally:
        claims.study_pins.reset(scope)


def _execute(command, root, snaps, spec, tail, p):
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
