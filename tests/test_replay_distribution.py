"""The recipient package is a pinned, review-only subset of the producer's sources."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import zipfile

import pytest

from biomount import study
from scripts import stage_replay
from test_attest import keys

ROOT = Path(__file__).resolve().parents[1]


def _package(tmp_path):
    wheel = tmp_path / "example.whl"
    files = (ROOT / "distribution/replay-files.txt").read_text().splitlines()
    with zipfile.ZipFile(wheel, "w") as z:
        for name in files:
            z.write(ROOT / "biomount" / name, "biomount/" + name)
        for name in ["LICENSE", "NOTICE"]:
            z.write(ROOT / name, "biomount-0.dist-info/licenses/" + name)
        z.writestr("biomount/experimental/new_tool.py", b"unreviewed code")
    app = tmp_path / "replay.pyz"
    app.write_bytes(stage_replay.build(wheel))
    assert app.read_bytes() == stage_replay.build(wheel)
    with zipfile.ZipFile(app) as z:
        for name in z.namelist():
            if name.endswith("/"):
                continue
            assert not name.endswith((".R", ".pl", ".so"))
            assert not any(x in name for x in ("/experimental/", "/_analysis/", "/rna", "/spatial", "sandbox",
                                                "inciteful", "peer_", "/mcp_", "new_tool", "server.py"))
    return app


def _check(tmp_path, sign=(), trust=()):
    app, root = _package(tmp_path), tmp_path / "study"
    study.init_pair(root)
    assert study.lock([str(root)]) == 0
    lock = root / "biomount.lock"
    crate = root / "crate"
    assert study.locked("publish", ["--locked", str(lock), "--out", str(crate), *sign]) == 0
    doc = (crate / "statement.json").read_bytes()
    command = [sys.executable, "-I", "-S", app, root, *trust, "--expect-lock",
               sha256(lock.read_bytes()).hexdigest(), "--expect-statement", sha256(doc).hexdigest()]
    success = subprocess.run(command, cwd=tmp_path, capture_output=True, check=True, timeout=30)
    result = json.loads(success.stdout)
    assert result["replayed"] and result["evaluation_id"] == json.loads(doc)["predicate"]["evaluation_id"]
    bad = subprocess.run([*command[:-1], "0" * 64], cwd=tmp_path, capture_output=True, timeout=30)
    assert bad.returncode and not bad.stdout and b"Replay blocked" in bad.stderr


def test_minimal_public_app(tmp_path):
    _check(tmp_path)


def test_signed_public_app(tmp_path, keys):
    _check(tmp_path, *keys)


def test_reject_incomplete_package(tmp_path):
    wheel = tmp_path / "incomplete.whl"
    with zipfile.ZipFile(wheel, "w") as archive:
        archive.writestr("biomount/__init__.py", "")
    with pytest.raises(ValueError, match="missing"):
        stage_replay.build(wheel)
