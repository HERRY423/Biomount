"""Replay a small, digest-pinned public exercise without touching the installed streams."""

from hashlib import sha256
from importlib import resources
import io
import json
from pathlib import Path
import tempfile
import zipfile

from . import advisory, execution
from .advisory_audit import Index
from .snapshots import Snapshot, safe_path

# Review before changing these independent pins. Rebuild via examples/public-drift/build_watch_demo.py.
ARCHIVE = "c448b4c3de91775457fe0d09a748922af1fc51cd42756f9918ef9ae68c5b91bf"
FEED = "66fcf4aa4644275a1e40a2814611e65572896795a6d19b70c6e464f711fa1811"


def _replay(raw, root):
    if sha256(raw).hexdigest() != ARCHIVE:
        raise ValueError("bundled watch exercise failed its package pin")
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        names = archive.namelist()
        if (len(names) != len(set(names)) or len(names) > 64
                or sum(member.file_size for member in archive.infolist()) > 512 * 1024):
            raise ValueError("unexpected exercise size")
        feed = advisory.decode(archive.read("feed.json"), FEED)
        manifest = archive.read("snapshot/manifest.json")
        files = json.loads(manifest)["files"]
        if set(names) != {"feed.json", "NOTICE.txt", "snapshot/manifest.json",
                          *("snapshot/" + name for name in files)}:
            raise ValueError("unexpected exercise contents")
        for name in ("manifest.json", *files):
            path = safe_path(root, name)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as handle:
                handle.write(archive.read("snapshot/" + name))
    snap = Snapshot(root)
    if snap.contains_sample_data or json.loads(snap.read("project.json")[1]).get("privacy") == "private":
        raise ValueError("expected a public exercise")
    # The same scan verifies every snapshot member and matches the archived
    # assembly, accession, revision and value. No user-provided file is read.
    result = Index(feed).scan(snap, labels=True)
    result.pop("audit_id")
    result["demo"] = {
        "notice": "Bundled historical exercise only. Not an official feed or a clinical interpretation.",
        "source": "NCBI ClinVar",
        "archive_sha256": ARCHIVE,
        "trust": "package digest pins, no publisher signature",
        "observed": feed["observed"],
        "coverage": "VCV000598618 only. VCV000587514 is outside this panel.",
    }
    return {**result, "audit_id": execution.digest(result)}


def run():
    raw = resources.files("biomount").joinpath("data").joinpath("watch-demo.zip").read_bytes()
    with tempfile.TemporaryDirectory() as folder:
        return _replay(raw, Path(folder).resolve())
