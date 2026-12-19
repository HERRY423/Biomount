"""Filesystem primitives shared by the local catalog and audit log."""

import json
import os
import re
import tempfile
from contextlib import contextmanager
from pathlib import Path


WINDOWS_DEVICES = {"CON", "PRN", "AUX", "NUL", *(f"{p}{i}" for p in ("COM", "LPT") for i in range(1, 10))}


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def safe_path(root: Path, relative: str) -> Path:
    parts = relative.split("/")
    for part in parts:
        if (not re.fullmatch(r"[A-Za-z0-9_.-]+", part) or part.endswith(".")
                or part.split(".")[0].upper() in WINDOWS_DEVICES):
            raise ValueError(f"invalid snapshot path: {relative!r}")
    path = root.joinpath(*parts)
    if path.resolve() != path:
        raise ValueError(f"snapshot path contains a link: {relative!r}")
    return path


def _safe_output(out):
    for parent in (out, *out.parents):
        for name, format_name in (("manifest.json", "snapshot|observatory|columnar"), ("workspace.json", "workspace"),
                                  ("feed.json", "drift-feed")):
            path = parent / name
            if path.is_file():
                try:
                    value = json.loads(path.read_bytes())
                except (ValueError, OSError):
                    continue
                match = isinstance(value, dict) and re.fullmatch(
                    rf"biomount\.({format_name})\.v[0-9]+", str(value.get("format")))
                if match:
                    raise ValueError(f"output would modify an immutable {match[1]}")


def _feed_root():
    from .config import CONFIG
    return safe_path(CONFIG.data_dir.resolve(), "drift")


def _private_output(path):
    """Keep local review products out of public feeds and sealed evaluations."""
    target = path.resolve()
    _safe_output(target)
    if _feed_root() in (target, *target.parents):
        raise ValueError("keep private outputs outside the public feed store")
    if any((p / "claims.json").is_file() and (p / "current.reads.json").is_file()
           for p in target.parents):
        raise ValueError("store outputs outside the immutable evaluation")


@contextmanager
def locked(path):
    """Serialize cooperating writers across CLI and server processes."""
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with os.fdopen(os.open(path, os.O_RDWR | os.O_CREAT, 0o600), "r+b") as lock:
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(lock.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def atomic_json(path, value):
    fd, name = tempfile.mkstemp(dir=path.parent)
    tmp = Path(name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as out:
            json.dump(value, out, ensure_ascii=True, sort_keys=True)
            out.write("\n")
            out.flush()
            os.fsync(out.fileno())
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)
