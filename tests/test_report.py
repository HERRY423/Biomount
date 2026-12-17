"""End-to-end grounded report and MCP regression tests, without remote inputs."""

import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import threading
from unittest.mock import patch

import pytest

from biomount import __main__, claims, mount, policy, report, server, snapshots, workspace
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.readset import ReadSet

SOURCE = Path(__file__).resolve().parents[1] / "examples/hybrid-discovery"
RULES = SOURCE / "claims.json"
KEY = "app-review-and-frequency"
SLOT = "{{bio:" + KEY + ":"
TEXT = (SLOT + "1.entity}} review stars " + SLOT + "1.current}}, AF " + SLOT + "2.current|sci2}}. "
        "Source {{bio:pmid:1671712}}. " + SLOT + "status}}.")
EXPECTED = "VCV000018088 review stars 2, AF 1.37e-06. Source PMID:1671712. still_holds."


@pytest.fixture
def frozen(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    root = tmp_path / (SOURCE / "baseline.id").read_text().strip()
    with tarfile.open(SOURCE / "baseline.tar.gz") as archive:
        for member in archive:
            if member.isfile():
                path = snapshots.safe_path(tmp_path, member.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(member).read())
    with policy.mount("offline"), patch("biomount.fetch._http", side_effect=AssertionError("unexpected network")):
        yield root


def compiler(frozen):
    return report.ReportCompiler(RULES, baseline=frozen, current=frozen)


def test_render_replay_and_tampering(frozen, tmp_path, capsys):
    template = tmp_path / "input"
    template.write_text(TEXT, encoding="utf-8")
    out = tmp_path / "report"
    prefix = ["report", "verify", "--rules", str(RULES), "--baseline", str(frozen), "--current", str(frozen)]
    # The default CLI cannot silently fall back to field-only verification.
    assert main([*prefix, "--template", str(template), "--out", str(out)]) == 2
    assert not out.exists()
    capsys.readouterr()
    prefix += ["--legacy-slots"]
    build = [*prefix, "--template", str(template), "--out", str(out)]
    assert main(build) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["slots"] == 5 and summary["signature"] == "unsigned"
    assert (out / "report.txt").read_text() == EXPECTED
    proof = json.loads((out / "proof.json").read_bytes())
    assert proof["report_id"] == summary["report_id"]
    assert proof["scope"] == "machine_grounded_slots_only"
    assert main([*prefix[:-1], "--verify", str(out)]) == 2
    verify = [*prefix, "--verify", str(out)]
    assert main([*verify, "--expect", proof["report_id"]]) == 0
    assert main([*verify, "--expect", "0" * 64]) == 2
    assert main(build) == 2
    for side in ("baseline", "current"):
        snap = snapshots.Snapshot(frozen)
        reads = ReadSet(snap, out / (side + ".reads.json")).verified(require=[KEY])
        assert set(proof["bindings"][2]["receipts"][side]) <= set(reads["citations"][KEY])
        assert len(proof["bindings"][2]["receipts"][side]) == 2
        ReadSet(snap, out / (side + ".papers.json")).verified(require=["PMID1671712"])
    for name in ("report.html", "report.txt", "proof.json", "template.txt", "current.reads.json", "review.tsv"):
        path = out / name
        original = path.read_bytes()
        path.write_bytes(original + b" ")
        assert main(verify) == 2
        path.write_bytes(original)
    (frozen / "project.json").write_text("{}")
    assert main(verify) == 2


def test_input_diagnostics_and_content_safety(frozen, tmp_path, capsys):
    engine = compiler(frozen)
    for invalid, expected in [
        ("", "no_slots"), ("{{bio:bad}}", "invalid_slot"), ("{{bio:x:status}}", "unknown_claim"),
        ("{{bio:pmid:1}}", "unknown_or_ambiguous_paper"), (SLOT + "3.current}}", "unknown_premise"),
        (SLOT + "2.current|f2}}", "rounding_to_zero"), (SLOT + "1.entity|sci2}}", "format_requires_number"),
        ("－" + SLOT + "1.current}}", "ambiguous_slot_boundary"),
        ("− " + SLOT + "1.current}}", "ambiguous_slot_boundary"),
        ("PMID_" + SLOT + "1.current}}", "ambiguous_slot_boundary"),
        ("-" + SLOT + "1.current}}", "ambiguous_slot_boundary"), ("{{bio:x:1.current|evil}}", "invalid_slot"),
        ("q=０.１ " + TEXT, "unbound_number_or_id"), ("VCV123 " + TEXT, "unbound_number_or_id"),
        ("GRCh37 " + TEXT, "unbound_number_or_id"), ("q=1.2e-5 " + TEXT, "unbound_number_or_id"),
        (TEXT + "\u202e", "control_character"), (TEXT + "{{", "invalid_slot"),
        ("a" * report.LIMIT + TEXT, "invalid_template_size"),
    ]:
        with pytest.raises(report.Refusal, match=expected):
            engine.render(invalid, anchored=False)
    _, files = engine.render("<script>untrusted()</script> " + TEXT, anchored=False)
    assert b"<script>" not in files["report.html"] and b"&lt;script&gt;" in files["report.html"]
    template = tmp_path / "input"
    template.write_text("PRIVATE_ID 87654321 " + TEXT)
    for flags, expected in (([], 20), (["--legacy-slots"], 11)):
        assert main(["report", "verify", *flags, "--rules", str(RULES), "--baseline", str(frozen),
                     "--current", str(frozen), "--template", str(template), "--out", str(tmp_path / "bad")]) == 2
        log = capsys.readouterr().err
        assert "87654321" not in log and "PRIVATE" not in log
        assert json.loads(log)["error"]["offset"] == expected
        assert not (tmp_path / "bad").exists()


@pytest.mark.skipif(not shutil.which("ssh-keygen"), reason="optional OpenSSH")
def test_trusted_replay_and_no_signature_downgrade(frozen, tmp_path):
    key, allowed = tmp_path / "key", tmp_path / "allowed"
    subprocess.run(["ssh-keygen", "-t", "ed25519", "-q", "-N", "", "-f", str(key)], check=True)
    allowed.write_text("reviewer " + key.with_suffix(".pub").read_text())
    name = ["--identity", "reviewer"]
    out = tmp_path / "out"
    template = tmp_path / "input"
    template.write_text(TEXT)
    prefix = ["report", "verify", "--baseline", str(frozen), "--current", str(frozen), "--rules", str(RULES)]
    prefix += ["--legacy-slots"]
    assert main([*prefix, "--template", str(template), "--out", str(out), *name, "--key", str(key)]) == 0
    replay = [*prefix, "--verify", str(out)]
    trusted = [*replay, *name, "--allowed-signers", str(allowed)]
    assert main(trusted) == 0
    assert main(replay) == 2
    assert main([*replay, "--identity", "other", "--allowed-signers", str(allowed)]) == 2
    (out / "proof.sig").unlink()
    assert main(replay) == 2 and main(trusted) == 2


def test_workspace_service_is_opt_in_read_only(frozen, tmp_path, monkeypatch):
    directory = tmp_path / "comparison"
    workspace.build(frozen, frozen, directory)
    view = workspace.Workspace(directory)
    assert server.handle("tools/list", {}, [None], snapshot=view) == {"tools": []}
    calls = []
    monkeypatch.setattr(server, "serve_stdio", lambda snapshot: calls.append((snapshot, policy.current().mode)))
    assert main(["serve", "--workspace", str(directory), "--report-rules", str(RULES)]) == 0
    (active, mode), = calls
    assert mode == "offline"

    def rpc(method, **kw):
        return server.handle(method, kw, [None], snapshot=active)
    greeting = rpc("initialize")
    assert "tools" in greeting["capabilities"]
    tools = {t["name"]: t for t in rpc("tools/list")["tools"]}
    assert set(tools) == {"verify_report", "list_claims", "report_template", "evaluate_claims", "draft_claim"}
    with pytest.raises(server.RpcError):
        rpc("tools/call", name="watch_check")
    assert all(t["annotations"] == {"readOnlyHint": True, "openWorldHint": False,
                                    "destructiveHint": False, "idempotentHint": t["name"] != "draft_claim"} and
               not t["inputSchema"]["additionalProperties"] and t["name"] in greeting["instructions"]
               for t in tools.values())
    tool = tools["verify_report"]
    assert tool["name"] == "verify_report" and tool["annotations"]["readOnlyHint"]
    assert tool["inputSchema"]["properties"]["anchored"]["default"] is True
    assert rpc("tools/call", name="verify_report", arguments={"template": TEXT})["isError"]
    template = compiler(frozen).anchored_table()
    result = rpc("tools/call", name="verify_report", arguments={"template": template})
    assert result["structuredContent"]["scope"] == "machine_grounded_fields"
    assert result["structuredContent"]["report_id"] == compiler(frozen).render(template)[0]["report_id"]
    page = rpc("tools/call", name="list_claims")["structuredContent"]
    assert page["total_premises"] == 2
    assert [(r["id"], r["premise"], r["label"]) for r in page["claims"]] == [
        (KEY, 1, "review stars"), (KEY, 2, "exome allele frequency")]
    assert str(directory) not in str(page) and "nextCursor" not in page
    for layout in ("current", "sentences"):
        draft = rpc("tools/call", name="report_template", arguments={"layout": layout})["structuredContent"]
        assert draft["rules_sha256"] == page["rules_sha256"] and "report_id" not in draft
        assert all(r["current"] in draft["template"] for r in page["claims"])
        verified = rpc("tools/call", name="verify_report", arguments={"template": draft["template"]})
        assert verified["structuredContent"]["evaluation_id"] == result["structuredContent"]["evaluation_id"]
    for tool_name in ("list_claims", "report_template"):
        for args in ({"rules": str(RULES)}, {"claim": KEY}, {"layout": "legacy"}, {"cursor": False},
                     {"out": str(tmp_path / "write")}, None, []):
            assert rpc("tools/call", name=tool_name, arguments=args)["isError"]
    assert rpc("tools/call", name="verify_report", arguments={"template": template, "anchored": False})["isError"]
    for extra in ("rules", "out", "shell", "snapshot", "key"):
        request = {"template": TEXT, extra: str(tmp_path / "write")}
        assert rpc("tools/call", name="verify_report", arguments=request)["isError"]
    assert not (tmp_path / "write").exists()
    with pytest.raises(server.RpcError):
        rpc("tools/call", name="gene_lookup")
    assert main(["serve", "--snapshot", str(frozen), "--report-rules", str(RULES)]) == 2


def test_incomplete_rule_cannot_publish_its_valid_field(frozen, tmp_path):
    path = tmp_path / "partial.claim"
    path.write_text("claim partial: clinvar.review_stars(VCV000018088, gene=APP) >= 2, "
                    "PP3(record=gene/APP/record.json).")
    engine = report.ReportCompiler(path, baseline=frozen, current=frozen)
    with pytest.raises(report.Refusal, match="incomplete_citation"):
        engine.render(engine.anchored_table())
    with pytest.raises(report.Refusal, match="invalid_anchor"):
        engine.render("{{bio:partial:1.current}}", anchored=False)

    # Replaying the old slot renderer also requires a complete citation.
    legacy = tmp_path / "partial.json"
    legacy.write_text(json.dumps({"format": claims.FORMAT, "claims": [engine.rules["partial"]]}))
    old = report.ReportCompiler(legacy, baseline=frozen, current=frozen)
    for part in ("1.current", "status"):
        with pytest.raises(report.Refusal, match="incomplete_citation"):
            old.render("{{bio:partial:" + part + "}}", anchored=False)


def test_progress_matches_token_zero_and_stops():
    progress, got = [], threading.Event()
    def send(message):
        progress.append(message)
        got.set()
    tracker = server._Progress(send, .005)
    for token in (0, "job"):
        got.clear()
        with tracker.track({"method": "tools/call", "params": {"_meta": {"progressToken": token}}}):
            assert got.wait(1)
        last = progress[-1]
        assert last["method"] == "notifications/progress"
        assert last["params"]["progressToken"] == token and last["params"]["progress"] > 0
    for token in (None, True, [], {}, "bad\n", "x" * 257):
        got.clear()
        with tracker.track({"method": "resources/read", "params": {"_meta": {"progressToken": token}}}):
            assert not got.wait(.01)
    tracker.close()
    assert not tracker.thread.is_alive()


def test_duplicate_modes_take_strictest_before_dispatch(tmp_path, monkeypatch):
    monkeypatch.setattr(__main__, "_main", lambda *args: policy.current().mode)
    assert __main__.main(["--mode", "offline", "--mode=open", "call"]) == "offline"
    assert __main__.main(["check", "--mode=offline", "--mode=open"]) == "offline"
    assert __main__.main(["--mode=", "--mode=open", "call"]) == 2
    with pytest.raises(ValueError, match="unmanaged peer"):
        mount.run([str(tmp_path / "mnt"), "--mode", "offline", "--mode", "open", "--with-biomcp"], [])


def test_rule_minimization_and_rounding(frozen, tmp_path):
    original = json.loads(RULES.read_bytes())
    original["claims"].append({**original["claims"][0], "id": "omit-this-id"})
    original["claims"][0]["all"][1]["value"] = 1.37e-6
    rules = tmp_path / "rules.json"
    rules.write_text(json.dumps(original))
    engine = report.ReportCompiler(rules, baseline=frozen, current=frozen)
    with pytest.raises(report.Refusal, match="rounding_changes_predicate"):
        engine.render(TEXT, anchored=False)
    _, files = engine.render(TEXT.replace("|sci2", ""), anchored=False)
    assert b"omit-this-id" not in b"".join(files.values())


@pytest.mark.parametrize("flag,reason", [(True, "retracted_paper"), (None, "unknown_or_ambiguous_paper")])
def test_changed_frozen_paper_state(frozen, tmp_path, flag, reason):
    from biomount.projects import json_bytes
    # Local synthetic derivative, with a new ID. Integrity alone cannot establish trust.
    new = shutil.copytree(frozen, tmp_path / "synthetic")
    name = "paper/1671712/record.json"
    doc = json.loads((new / name).read_bytes())
    doc["papers"][0]["is_retracted"] = flag
    raw = json_bytes(doc)
    (new / name).write_bytes(raw)
    manifest = json.loads((new / "manifest.json").read_bytes())
    manifest.pop("snapshot_id")
    manifest["files"][name].update(size=len(raw), sha256=snapshots.digest(raw))
    manifest["snapshot_id"] = snapshots.digest(json_bytes(manifest))
    (new / "manifest.json").write_bytes(json_bytes(manifest))
    engine = report.ReportCompiler(RULES, baseline=frozen, current=new)
    with pytest.raises(report.Refusal, match=reason):
        engine.render(TEXT, anchored=False)


def test_fixed_table_regenerated_on_replay(frozen, tmp_path):
    prefix = ["report", "verify", "--baseline", str(frozen), "--current", str(frozen), "--rules", str(RULES)]
    out = tmp_path / "table"
    assert main([*prefix, "--table", "--out", str(out)]) == 0
    assert main([*prefix, "--table", "--verify", str(out)]) == 0
    lines = (out / "report.txt").read_text().splitlines()
    assert lines[1] == "VCV000018088 | clinvar.review_status | 2 | 2 | still_holds"
    assert "gnomad.af" in lines[2]
    other = tmp_path / "prose"
    template = tmp_path / "template"
    template.write_text(TEXT)
    assert main([*prefix, "--legacy-slots", "--template", str(template), "--out", str(other)]) == 0
    assert main([*prefix, "--table", "--verify", str(other)]) == 2
