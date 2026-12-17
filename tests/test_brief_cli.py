"""The short commands use the same policy and exit codes as the full CLI."""

import json
from pathlib import Path

import pytest

from biomount import brief_cli
from biomount.config import CONFIG


@pytest.mark.parametrize("command,route", [
    ("watch", ["audit", "advisories"]),
    ("claim", ["impact", "evaluate", "--graph"]),
    ("data", ["data"]),
    ("serve", ["serve"]),
    ("report", ["report"]),
])
def test_routes_preserve_argv_and_exit_code(monkeypatch, command, route):
    tail = ["--out", "a path", "--fail-on", "any"]
    calls = []
    monkeypatch.setattr(brief_cli.cli, "main", lambda args: calls.append(args) or 77)
    assert brief_cli.main(["--private", command, *tail]) == 77
    assert calls == [["--private", *route, *tail]]


def test_data_mode_cannot_be_relaxed(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    assert brief_cli.main(["--mode=offline", "--mode", "open", "data", "check"]) == 0
    assert json.loads(capsys.readouterr().out)["mode"] == "offline"
    with pytest.raises(SystemExit) as error:
        brief_cli.main(["--mode", "offline", "data", "--mode=open", "check"])
    assert error.value.code == 2


def test_help_never_starts_a_server(capsys):
    assert brief_cli.main([]) == 0
    assert "watch" in capsys.readouterr().out
    assert brief_cli.main(["report"]) == 0
    assert "bm report verify" in capsys.readouterr().out
    with pytest.raises(SystemExit) as help_exit:
        brief_cli.main(["watch", "--help"])
    assert help_exit.value.code == 0
    assert "--stream" in capsys.readouterr().out


def test_offline_snapshot_and_missing_feed(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path)
    sample = Path(__file__).resolve().parents[1] / "sample"
    snapshot = next(sample.glob("*/manifest.json")).parent
    assert brief_cli.main(["data", "verify-snapshot", str(snapshot), "--expect", snapshot.name]) == 0
    assert capsys.readouterr().out.strip() == snapshot.name
    assert brief_cli.main(["watch", "--stream", "missing", "--all"]) == 2


def test_public_help_and_explicit_opt_in(capsys, monkeypatch):
    assert tuple(brief_cli.ROUTES) == ("init", "lock", "cite", "claim", "verify", "watch", "trace", "publish")
    assert brief_cli.main([]) == 0
    text = capsys.readouterr().out
    assert all(word in text for word in brief_cli.ROUTES)
    assert not any(word in text for word in ("sandbox", "omics", "admin", "fragility", " exp "))
    assert brief_cli.main(["exp", "--help"]) == 0
    assert "sandbox" in capsys.readouterr().out
    calls = []
    monkeypatch.setattr(brief_cli.cli, "main", lambda args: calls.append(args) or 0)
    for args in (["admin", "check"], ["sandbox"], ["claim", "adjudicate"], ["exp", "--mode=open"],
                 ["verify", "report"], ["exp", "call"], ["report", "verify"]):
        with pytest.raises(SystemExit) as exc:
            brief_cli.main(args)
        assert exc.value.code == 2
    assert not calls
    brief_cli.main(["--mode=offline", "exp", "sandbox", "doctor"])
    brief_cli.main(["report", "verify", "--rules", "rules.json"])
    assert calls == [["--mode", "offline", "sandbox", "doctor"], ["report", "verify", "--rules", "rules.json"]]


def test_source_layers_have_unique_modules_and_isolated_imports():
    import subprocess
    import sys
    from biomount import _SOURCE_DIRS, execution
    root = Path(__file__).resolve().parents[1] / "biomount"
    catalog = execution._installed()
    for name in _SOURCE_DIRS:
        for item in (root / name).glob("*.py"):
            assert (f"{name}/{item.name}" if item.name == "__init__.py" else item.name) in catalog
    code = """
import sys
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path
import biomount
from biomount.brief_cli import main
assert "experimental" not in {Path(folder).name for folder in biomount.__path__}
assert all(find_spec("biomount." + name) is None for name in biomount._LEGACY_EXPERIMENTS)
assert main(["watch", "--demo"]) == 0
assert not any(m.startswith("biomount.experimental") for m in sys.modules)
assert all("biomount." + m not in sys.modules for m in (
    "action_cache", "adjudication", "badges", "writeback", "contribution", "fragility",
    "temporal", "sandbox", "backing", "domain_evidence", "omics", "omics_graph", "omics_rna"))
from biomount import adjudication as first_request
assert "biomount.experimental.omics" not in sys.modules
assert biomount.experimental.omics.__name__ == "biomount.experimental.omics"
from biomount.experimental import adjudication, omics
from biomount.experimental.adjudication import command
from biomount import adjudication as legacy
assert first_request is legacy is adjudication and legacy.command is command
assert adjudication.__name__ == "biomount.experimental.adjudication"
for name in biomount.experimental.__all__:
    module = import_module("biomount.experimental." + name)
    assert module is getattr(biomount, name)
    if name in biomount._LEGACY_EXPERIMENTS:
        assert module.__name__ == "biomount.experimental." + name
        assert find_spec("biomount." + name) is None
from biomount.experimental.local.rna import _fields
from biomount.local.rna import _fields as core_fields
assert _fields is core_fields
for name in ("arrays", "projections", "rna", "rna_objects"):
    assert import_module("biomount.experimental.local." + name) is import_module("biomount.local." + name)
assert find_spec("biomount.experimental.local.tenx") is None
assert biomount.fragility.Snapshot is biomount.snapshots.Snapshot
assert omics.__file__.replace(chr(92), "/").endswith("/experimental/omics.py")
"""
    subprocess.run([sys.executable, "-c", code], check=True, cwd=root.parent, capture_output=True, timeout=30)
