"""Exact line/identifier bindings. A review lead never establishes claim truth."""

import json

import pytest

from biomount import brief_cli, execution
from test_watch import installed, isolated


def test_lock_drives_watch_locally_and_rejects_drift(tmp_path, installed, capsys):
    feed, _ = installed
    file = tmp_path / "manuscript.md"
    file.write_text("private study\nVCV000000002 and PMID:123\nVCV000000002\n")
    lock, out = tmp_path / "claims.lock", tmp_path / "audit"
    create = ["claim", "lock", str(file), "--out", str(lock), "--bind", "private-claim", "2",
              "VCV000000002", "private-figure", "--bind", "other", "2", "PMID:123", "fig2"]
    assert brief_cli.main(create) == 0
    pin = json.loads(capsys.readouterr().out)["lock_id"]
    assert pin == execution.digest(json.loads(lock.read_bytes()))
    args = ["watch", str(file), "--claims", str(lock), "--expect", feed, "--expect-lock", pin]
    assert brief_cli.main([*args, "--fail-on", "review", "--text"]) == 1
    assert "1 claims | 1 outputs" in capsys.readouterr().out
    assert brief_cli.main([*args, "--out", str(out), "--show-local-labels"]) == 0
    assert "private" not in capsys.readouterr().out
    result = json.loads((out / "audit.json").read_bytes())
    assert result["dependencies_sha256"] == pin
    linked = [f for f in result["findings"] if f["claims"]]
    assert linked and all(f["record"] == "line-2" and f["claims"] == {"private-claim": "REVIEW"}
                          and f["outputs"] == ["private-figure"] for f in linked)
    assert any(f["record"] == "line-3" and not f["claims"] for f in result["findings"])
    assert brief_cli.main(args) == 0
    assert "private" not in capsys.readouterr().out
    assert brief_cli.main([*args[:-1], "0"*64]) == 2
    file.write_text(file.read_text().replace("private study", "revision"))
    assert brief_cli.main([*args, "--out", str(tmp_path / "refused")]) == 2
    assert not (tmp_path / "refused").exists()
    assert brief_cli.main([*create, "--bind", "bad", "3", "PMID:123", "f"]) == 2


def test_lock_never_falls_back_to_plain_demo_or_vcf(tmp_path):
    for suffix in (["--demo"], ["example.vcf"]):
        with pytest.raises(SystemExit):
            brief_cli.main(["watch", *suffix, "--claims", str(tmp_path / "lock")])
