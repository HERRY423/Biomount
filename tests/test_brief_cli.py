"""The short commands use the same policy and exit codes as the full CLI."""

import json
from pathlib import Path

import pytest

from biomount import brief_cli
from biomount.config import CONFIG


@pytest.mark.parametrize("command,route", [
    ("watch", ["audit", "advisories"]),
    ("claim", ["impact", "evaluate"]),
    ("verify", ["verify"]),
    ("serve", ["serve"]),
    ("admin", []),
])
def test_routes_preserve_argv_and_exit_code(monkeypatch, command, route):
    tail = ["check"] if command == "admin" else ["--out", "a path", "--fail-on", "any"]
    calls = []
    monkeypatch.setattr(brief_cli.cli, "main", lambda args: calls.append(args) or 77)
    assert brief_cli.main(["--private", command, *tail]) == 77
    assert calls == [["--private", *route, *tail]]


def test_admin_mode_cannot_be_relaxed(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    assert brief_cli.main(["--mode=offline", "--mode", "open", "admin", "check"]) == 0
    assert json.loads(capsys.readouterr().out)["mode"] == "offline"
    with pytest.raises(SystemExit) as error:
        brief_cli.main(["--mode", "offline", "admin", "--mode=open", "check"])
    assert error.value.code == 2


def test_help_never_starts_a_server(capsys):
    assert brief_cli.main([]) == 0
    assert "watch" in capsys.readouterr().out
    assert brief_cli.main(["admin"]) == 0
    assert "biomount" in capsys.readouterr().out
    with pytest.raises(SystemExit) as help_exit:
        brief_cli.main(["watch", "--help"])
    assert help_exit.value.code == 0
    assert "--stream" in capsys.readouterr().out


def test_offline_snapshot_and_missing_feed(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    sample = Path(__file__).resolve().parents[1] / "sample"
    snapshot = next(sample.glob("*/manifest.json")).parent
    assert brief_cli.main(["verify", str(snapshot), "--expect", snapshot.name]) == 0
    assert capsys.readouterr().out.strip() == snapshot.name
    assert brief_cli.main(["watch", "--stream", "missing", "--all"]) == 2
