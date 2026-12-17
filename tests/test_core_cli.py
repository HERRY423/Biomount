"""Both launchers expose one workflow and replay the same typed rule."""

import json
import subprocess
import sys

import pytest

from benchmarks.report_adversarial import hybrid
from biomount import brief_cli, build_report, claim_v3, evaluate_claims, workspace
from biomount.__main__ import main


def test_shared_first_run_and_route_help(capsys):
    for command in ("", *brief_cli.ROUTES):
        args = [command, "--help"] if command else ["--help"]
        outputs = []
        for entry in (main, brief_cli.main):
            try:
                assert entry(args) == 0
            except SystemExit as done:
                assert done.code == 0
            outputs.append(capsys.readouterr().out)
        assert outputs[0] and outputs[0] == outputs[1]
        if not command:
            assert all(f"  {verb} " in outputs[0] for verb in brief_cli.ROUTES)
            assert "bm watch --demo --text" in outputs[0]
        if command == "claim":
            assert "--rules review.claim" in outputs[0]
            assert "v2" not in outputs[0] and "v3" not in outputs[0]
        if command in ("", "data"):
            assert not any(word in outputs[0] for word in ("omics", "sandbox", "import-rna", "inciteful", "exp "))


def test_long_entrypoint_keeps_stdio_default_and_locked_policy(monkeypatch, capsys):
    from biomount import policy, server

    calls = []
    monkeypatch.delenv("BIOMOUNT_PROJECT", raising=False)
    monkeypatch.delenv("BIOMOUNT_SNAPSHOT", raising=False)
    monkeypatch.setattr(server, "serve_stdio", lambda **kw: calls.append(policy.current().mode))
    assert brief_cli.main([]) == 0
    assert not calls
    assert main(["--mode", "offline", "--mode=open"]) == 0
    assert calls == ["offline"]
    for entry in (main, brief_cli.main):
        assert entry(["--mode=offline", "data", "check", "--mode", "open"]) == 0
        assert '"mode": "offline"' in capsys.readouterr().out
        with pytest.raises(SystemExit) as invalid:
            entry(["claim", "badge"])
        assert invalid.value.code == 2


def test_root_help_does_not_load_evidence_adapters():
    code = """
import sys
from biomount.__main__ import main
assert main(["--help"]) == 0
assert not any(name.startswith("biomount.experimental") for name in sys.modules)
assert not {"biomount.projects", "biomount.tools", "biomount.impact"} & sys.modules.keys()
"""
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True, timeout=30)


@pytest.mark.parametrize("condition", [
    "clinvar.review_stars(VCV000018088, gene=APP) >= 2",
    "not(clinvar.review_stars(VCV000018088, gene=APP) < 2)",
])
def test_source_replays_compiled_rules_across_cli_sdk_and_report(tmp_path, capsys, condition):
    snapshot = hybrid(tmp_path)
    view = tmp_path / "comparison"
    workspace.build(snapshot, snapshot, view)
    source, compiled, out = (tmp_path / name for name in ("review.claim", "rules.json", "proof"))
    source.write_text(f"claim reviewed: {condition}.", encoding="utf-8-sig")
    assert brief_cli.main(["claim", "--baseline", str(snapshot), "--current", str(snapshot),
                           "--rules", str(source), "--out", str(out)]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["summary"]["still_holds"] == 1
    assert main(["claim", "compile", "--input", str(source), "--baseline", str(snapshot),
                 "--out", str(compiled)]) == 0
    assert json.loads(capsys.readouterr().out)["rules_sha256"] == summary["rules_sha256"]
    check = ["--workspace", str(view), "--verify", str(out), "--expect", summary["evaluation_id"]]
    for command, rules in [(["claim"], source), (["impact", "evaluate"], compiled)]:
        assert main([*command, *check, "--rules", str(rules)]) == 0
        assert json.loads(capsys.readouterr().out) == summary
    assert evaluate_claims(source, workspace=view, verify=out)["evaluation_id"] == summary["evaluation_id"]
    assert build_report(source, workspace=view)["evaluation_id"] == summary["evaluation_id"]
    source.write_text("claim reviewed: clinvar.review_stars(VCV000018088, gene=APP) < 1.", encoding="utf-8")
    assert main(["claim", *check, "--rules", str(source)]) == 2


def test_source_rejects_ambiguous_evidence_and_oversized_input(tmp_path, capsys):
    snapshot = hybrid(tmp_path)
    source, out = tmp_path / "review.claim", tmp_path / "proof"
    args = ["--baseline", str(snapshot), "--current", str(snapshot), "--rules", str(source), "--out", str(out)]
    # This accession appears on both a gene and a variant record in the archive.
    source.write_text("claim check: clinvar.review_stars(VCV000018088) < 2.", encoding="utf-8")
    assert main(["claim", *args]) == 2
    assert "one matching" in capsys.readouterr().err
    source.write_bytes(b" " * (claim_v3.MAX_BYTES + 1))
    assert brief_cli.main(["claim", *args]) == 2
    assert "oversized" in capsys.readouterr().err
    assert main(["report", "verify", *args]) == 2
    assert json.loads(capsys.readouterr().err)["error"]["code"] == "oversized_rules"
    assert not out.exists()
