"""The real stdio client can ask for decisions but cannot select evidence or relax verification."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import threading
from types import SimpleNamespace

import pytest

from benchmarks.report_adversarial import hybrid
from biomount import claim_v3, claims, execution, observatory, report, server, workspace
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.projects import json_bytes
from examples.observatory.demo import inputs

ROOT = Path(__file__).resolve().parents[1]
RULES = ROOT / "examples/hybrid-discovery/claims.json"
KEY = "app-review-and-frequency"


@pytest.fixture
def view(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    base = hybrid(tmp_path)
    out = tmp_path / "comparison"
    workspace.build(base, base, out)
    return out


def dispatch(compiler, name, args):
    target = SimpleNamespace(report_compiler=compiler)
    return server.handle("tools/call", {"name": name, "arguments": args}, [None], snapshot=target)


def test_graph_decisions_include_gaps_and_negation_on_every_page(view, tmp_path):
    spec = claim_v3.migrate(RULES.read_bytes())
    root = spec["claims"][0]["root"]
    spec["nodes"].update({
        "opposite": {"not": root},
        "unknown": {"field": "criterion.PP3", "record": "gene/APP/record.json"},
        "either": {"any": [root, "unknown"]},
    })
    spec["claims"] += [{"id": "inverse", "root": "opposite"}, {"id": "gap", "root": "either"}]
    spec["claims"] += [{"id": f"same-{n}", "root": root} for n in range(47)]
    path = tmp_path / "rules.json"
    path.write_bytes(json_bytes(spec))
    compiler = report.ReportCompiler(path, workspace=workspace.Workspace(view))
    first = dispatch(compiler, "evaluate_claims", {})["structuredContent"]
    second = dispatch(compiler, "evaluate_claims", {"cursor": first["nextCursor"]})["structuredContent"]
    direct, _ = claims.evaluate(compiler.snapshots, compiler.comparison, spec)
    assert direct["evaluation_id"] == first["evaluation_id"] == second["evaluation_id"]
    assert first["summary"] == second["summary"] == dict(still_holds=48, baseline_false=1, undetermined=1, now_false=0)
    assert len(first["claims"]) == 48 and len(second["claims"]) == 2 and "nextCursor" not in second
    assert first["claims"][1]["status"] == "baseline_false"
    assert first["claims"][2] == {"id": "gap", "status": "undetermined", "unresolved_premises": 1}
    assert dispatch(compiler, "verify_report", {"template": compiler.anchored_table()})["isError"]
    for bad in (True, None, 48, "1", "-1", "48\n", "96", "0", []):
        assert dispatch(compiler, "evaluate_claims", {"cursor": bad})["isError"]


def test_drafts_fail_closed_and_never_modify_fixed_rules(view):
    compiler = report.ReportCompiler(RULES, workspace=workspace.Workspace(view))
    args = dict(id=KEY, premise=1)
    for extra in (dict(premise=True), dict(premise=0), dict(premise=3), dict(id="secret"),
                  dict(path="/secret"), dict(op="<"), dict(record="secret"), dict(predicate="secret"),
                  dict(premise=2, threshold="1.1"), dict(premise=2, threshold="1e-400"),
                  *(dict(threshold=x) for x in (True, 3, "2.5", "5", "nan", "inf", "1e999", "2\n", "0"*49))):
        denied = dispatch(compiler, "draft_claim", {**args, **extra})
        assert denied["isError"] and "secret" not in str(denied)
    for name in ("draft_claim", "evaluate_claims"):
        for bad in (None, [], {"path": "secret"}, {"rules": "secret"}, {"id": "secret"}):
            denied = dispatch(compiler, name, bad)
            assert denied["isError"] and "secret" not in str(denied)
    proposed = dispatch(compiler, "draft_claim", dict(id=KEY, premise=2, threshold="1e-6"))["structuredContent"]
    assert proposed["status"] == "draft" and proposed["human_review_required"]
    assert proposed["condition"] == {"value": 1e-6, "field": "gnomad.af", "stratum": "exome", "op": "<"}
    assert not proposed["machine_grounded"] and not proposed["human_endorsed"]
    assert proposed["original_sha256"] != proposed["proposed_sha256"]
    assert compiler.rules_sha256 == execution.digest(compiler.spec)
    assert compiler.spec == claim_v3.migrate(RULES.read_bytes())


def make_feed(tmp_path):
    pytest.importorskip("pyarrow")
    inputs(tmp_path)
    bundle = tmp_path / "public"
    pin = observatory.build(tmp_path / "baseline", tmp_path / "current", "2026-12-01", bundle)["release_id"]
    return bundle, pin


def test_bad_feed_fails_before_workspace_access(tmp_path, monkeypatch, capsys):
    bundle, pin = make_feed(tmp_path)
    monkeypatch.setattr(workspace.Workspace, "__init__", lambda *_: pytest.fail("opened a workspace"))
    flags = ["serve", "--workspace", "secret", "--report-rules", str(RULES), "--watch-observatory", str(bundle)]
    assert main(["serve", "--watch-observatory", str(bundle), "--watch-expect", pin]) == 2
    assert main(flags[:-1] + ["missing-secret", "--watch-expect", pin]) == 2
    for extra in ([], ["--watch-expect", pin], ["--watch-expect", "0"*64, "--watch-allow-sample"],
                  ["--watch-expect", pin, "--watch-allow-sample", "--watch-trusted-root", "missing-secret"],
                  ["--watch-expect", pin, "--watch-allow-sample", "--watch-max-age-days", "-1"]):
        assert main(flags + extra) == 2
    next((bundle / "objects").iterdir()).write_bytes(b"corrupt")
    assert main([*flags, "--watch-expect", pin, "--watch-allow-sample"]) == 2
    output = capsys.readouterr()
    assert not output.out and "secret" not in output.err


def test_missing_workspace_evidence_after_startup_is_not_a_cached_success(view):
    compiler = report.ReportCompiler(RULES, workspace=workspace.Workspace(view))
    assert "structuredContent" in dispatch(compiler, "evaluate_claims", {})
    record = compiler.snapshots["current"].root / compiler.rules[KEY]["all"][0]["record"]
    record.rename(record.with_suffix(".gone"))
    unavailable = dispatch(compiler, "evaluate_claims", {})
    assert unavailable["isError"] and "structuredContent" not in unavailable
    assert json.loads(unavailable["content"][0]["text"]) == {"code": "evidence_unavailable"}
    assert str(view) not in str(unavailable)


def test_operator_scope_across_stdio_turns(view, tmp_path):
    bundle, pin = make_feed(tmp_path)
    cmd = [sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", "serve",
           "--workspace", str(view), "--report-rules", str(RULES), "--watch-observatory", str(bundle),
           "--watch-expect", pin, "--watch-allow-sample"]
    env = dict(os.environ, BIOMOUNT_DATA_DIR=str(tmp_path / "local-data"))
    with subprocess.Popen(cmd, cwd=ROOT, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True, encoding="utf-8", env=env) as child:
        timer = threading.Timer(45, child.kill)
        timer.start()
        seq = 0

        def request(method, **params):
            nonlocal seq
            seq += 1
            message = {"jsonrpc": "2.0", "id": seq, "method": method, "params": params}
            child.stdin.write(json.dumps(message) + "\n")
            child.stdin.flush()
            line = child.stdout.readline()
            assert line and str(tmp_path) not in line and "attack-token" not in line
            reply = json.loads(line)
            assert reply["id"] == seq
            return reply

        def tool(name, **args):
            return request("tools/call", name=name, arguments=args)["result"]

        try:
            init = request("initialize", protocolVersion="2025-11-25")["result"]
            schemas = request("tools/list")["result"]["tools"]
            names = {s["name"] for s in schemas}
            assert names == {"list_claims", "report_template", "verify_report",
                             "evaluate_claims", "draft_claim", "watch_check"}
            assert all(name in init["instructions"] for name in names)
            assert all(s["annotations"] == {"readOnlyHint": True, "openWorldHint": False,
                                            "destructiveHint": False, "idempotentHint": s["name"] != "draft_claim"}
                       and not s["inputSchema"]["additionalProperties"] for s in schemas)
            skill, = request("skills/list")["result"]["skills"]
            doc, = request("resources/read", uri=skill["uri"])["result"]["contents"]
            entry, = skill["resources"]
            assert all(name in doc["text"] for name in names)
            assert entry["digest"] == "sha256:" + hashlib.sha256(doc["text"].encode()).hexdigest()
            page = tool("list_claims")["structuredContent"]
            original = tool("evaluate_claims")["structuredContent"]
            audit = tool("watch_check")["structuredContent"]
            assert "findings" not in audit and "VCV000018088" not in str(audit)
            assert audit["summary"]["review"] and audit["summary"]["matches"] == 0
            assert audit["feed_id"] == pin and audit["observatory"]["scope"] == "sample"
            assert audit["snapshot_id"] == original["snapshots"]["current"]
            assert original["rules_sha256"] == page["rules_sha256"] == audit["rules_sha256"]
            claim = page["claims"][0]
            proposed = tool("draft_claim", id=claim["id"], premise=claim["premise"], threshold="4")
            assert proposed["structuredContent"]["condition"]["value"] == 4
            assert "evaluation_id" not in proposed["structuredContent"]
            for name in names:
                assert tool(name, path="attack-token")["isError"]
            assert request("tools/call", name="gene_lookup")["error"]["code"] == -32601
            assert tool("evaluate_claims", id=KEY)["isError"]
            assert tool("watch_check", expect="0"*64)["isError"]
            template = tool("report_template")["structuredContent"]["template"]
            for bad in (dict(template=template, anchored=False), dict(template=template, narrative="attack-token"),
                        dict(template=template.splitlines()[0]), dict(template="review stars 4\n" + template)):
                assert tool("verify_report", **bad)["isError"]
            final = tool("verify_report", template=template)["structuredContent"]
            assert final["evaluation_id"] == original["evaluation_id"] and "review stars 2 → 2" in final["text"]
            assert tool("evaluate_claims")["structuredContent"] == original
            assert tool("watch_check")["structuredContent"] == audit
        finally:
            child.stdin.close()
            child.wait(timeout=50)
            timer.cancel()
        assert child.returncode == 0 and "attack-token" not in child.stderr.read()
