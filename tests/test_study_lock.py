"""Replay the guided study across both command names and check refusal boundaries."""

from hashlib import sha256
import json
import os
from pathlib import Path
import shutil

import pytest

from biomount import brief_cli, claims, study
from biomount.__main__ import main
from biomount.projects import json_bytes

ROOT = Path(__file__).resolve().parents[1]


def _run(capsys, *args, entry=main, code=0):
    assert entry(["--mode", "offline", *map(str, args)]) == code
    return capsys.readouterr().out


def test_help_and_quick_review(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    help_text = _run(capsys, "--help")
    assert len(help_text.splitlines()) <= 24
    _run(capsys, "init", "study")
    monkeypatch.chdir("study")
    assert Path(".review-key").stat().st_size == 32
    if os.name != "nt":
        assert not Path(".review-key").stat().st_mode & 0o077
    pin = json.loads(_run(capsys, "lock", entry=brief_cli.main))["sha256"]
    assert pin == sha256(Path("biomount.lock").read_bytes()).hexdigest()
    _run(capsys, "lock", "--check", "--expect", pin)
    locked = ["--locked", "biomount.lock", "--expect-lock", pin]
    token = [*locked, "--key", ".review-key"]
    draft = _run(capsys, "cite", *token, entry=brief_cli.main)
    Path("draft.txt").write_text(draft, encoding="utf-8")
    checked = json.loads(_run(capsys, "verify", "--grounded", *token, "draft.txt"))
    assert checked["verified"] and checked["grounded_entities"] == checked["total_entities"] == 4
    Path("draft.txt").write_text(draft.replace("stars 2", "stars 4"), encoding="utf-8")
    assert not json.loads(_run(capsys, "verify", "--grounded", *token, "draft.txt", code=1))["verified"]
    for args in (["claim", *locked, "--out", "proof"], ["verify", *locked, "--verify", "proof"],
                 ["watch", *locked], ["trace", *locked], ["publish", *locked, "--out", "crate"],
                 ["publish", *locked, "--verify", "crate"]):
        result = json.loads(_run(capsys, *args, entry=brief_cli.main))
        assert result["evaluation_id"] == checked["evaluation_id"]
        assert result["summary"] == {"now_false": 1, "still_holds": 1, "baseline_false": 0, "undetermined": 0}
    assert result["replayed"]
    assert not any(f.name.startswith(".") for f in Path("crate").iterdir())
    assert claims.study_pins.get() is None


def test_schema_and_lock_tampering(tmp_path, capsys):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    study.init_pair(tmp_path / "data")
    root = tmp_path / "data"
    _run(capsys, "lock", root)
    lock = root / "biomount.lock"
    schema = validator(json.loads((ROOT / "schemas/lock-v1.schema.json").read_bytes()))
    obj = json.loads(lock.read_bytes())
    schema.validate(obj)
    assert not schema.is_valid({**obj, "baseline": "abc"})
    assert not schema.is_valid({**obj, "path": "elsewhere"})
    _run(capsys, "lock", root, code=2)
    _run(capsys, "init", root, code=2)
    _run(capsys, "watch", "--locked", lock, "--expect-lock", "0" * 64, code=2)
    lock.write_bytes(json_bytes({**obj, "claims": []}))
    _run(capsys, "watch", "--locked", lock, code=2)
    lock.write_bytes(json_bytes(obj))
    (root / "current/gene/BRAF/record.json").write_bytes(b"{}")
    _run(capsys, "claim", "--locked", lock, "--out", tmp_path / "bad", code=2)
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("swap", ["review.claim", "current"])
def test_change_between_verification_and_evaluation_is_blocked(tmp_path, monkeypatch, capsys, swap):
    root = tmp_path / "review"
    study.init_pair(root)
    _run(capsys, "lock", root)
    original = study._check

    def change(path, expected):
        original(path, expected)
        if swap == "review.claim":
            (root / swap).write_bytes((study.SOURCE + "\n").encode())
        else:
            (root / swap).rename(root / "replaced")
            shutil.copytree(root / "baseline", root / "current")

    monkeypatch.setattr(study, "_check", change)
    _run(capsys, "publish", "--locked", root / "biomount.lock", "--out", root / "crate", code=2)
    assert not (root / "crate").exists() and claims.study_pins.get() is None


@pytest.mark.parametrize("mode", ["private", "unknown"])
def test_nonpublic_execution_cannot_export_labels_or_crate(tmp_path, capsys, mode):
    root = tmp_path / "study"
    study.init_pair(root)
    path = root / "baseline/manifest.json"
    doc = json.loads(path.read_bytes())
    doc.pop("snapshot_id")
    doc["execution"]["mode"] = mode
    path.write_bytes(json_bytes({**doc, "snapshot_id": sha256(json_bytes(doc)).hexdigest()}))
    assert not _run(capsys, "lock", root, code=2)
    assert not (root / "biomount.lock").exists()
    assert not _run(capsys, "publish", "--baseline", root / "baseline", "--current", root / "current",
                    "--rules", root / "review.claim", "--out", root / "crate", code=2)
    assert not (root / "crate").exists()
