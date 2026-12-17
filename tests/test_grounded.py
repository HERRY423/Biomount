"""A receipt covers one role in one complete sentence in a fixed public comparison."""

import asyncio
import hashlib
import json
from pathlib import Path
import re
from types import SimpleNamespace

import pytest

from benchmarks.report_adversarial import hybrid
from biomount import grounded as g, policy, server, verification_tools

RULES = Path(__file__).resolve().parents[1] / "examples/hybrid-discovery/claims.json"
KEY = bytes(range(32))


@pytest.fixture
def compiler(tmp_path):
    base = hybrid(tmp_path)
    with policy.mount("offline"):
        yield g.ReportCompiler(RULES, baseline=base, current=base)


def test_subject_role_and_scope_are_authenticated(compiler):
    draft = g.cite(compiler, KEY)
    text = draft["text"]
    first, second = text.splitlines()
    tags = re.findall("⟦bm:[a-f0-9]{64}⟧", text)
    assert len(set(tags)) == 4 and "VCV000018088" in first
    assert all(e["pointer"] and e["receipt"] for e in draft["citations"][1]["sources"])
    valid = g.verify_report(compiler, KEY, second + "\r\n" + first)
    assert valid["verified"] and valid["grounded_entities"] == valid["total_entities"] == 4
    assert valid["evaluation_id"] == draft["evaluation_id"]
    for edit in (text.replace(tags[1], tags[0]), text.replace(tags[1], tags[3]),
                 text.replace("stars 2", "stars 3"), text.replace("VCV000018088", "VCV000018089"),
                 text + first, first, "", "not " + text, text + "\u202e", text + "reviewed"):
        verdict = g.verify_report(compiler, KEY, edit)
        assert verdict["verified"] is False and verdict["grounding_coverage"] < 1
    assert not g.verify_report(compiler, bytes(32), text)["verified"]
    with pytest.raises(g.Refusal, match="expected_32_byte_key"):
        g.cite(compiler, b"short")
    with pytest.raises(g.Refusal, match="invalid_template_size"):
        g.verify_report(compiler, KEY, "é" * 32769)


def test_unbound_entity_diagnostics_never_echo_text(compiler):
    draft = g.cite(compiler, KEY)
    text = draft["text"] + "BRCA1 VCV000598618 pathogenic p=1e-5 q＝０．０５ ２"
    verdict = g.verify_report(compiler, KEY, text)
    assert verdict["issues"] == [{"line": 3, "entities": 6, "kinds": [
        "classification", "identifier", "number", "significance", "variant"]}]
    assert verdict["grounding_coverage"] == 4 / 10
    assert "BRCA1" not in json.dumps(verdict)


def test_mcp_verifier_is_bound_to_a_fixed_compiler(compiler):
    view = SimpleNamespace(report_compiler=compiler)

    def call(name, **args):
        return server.handle("tools/call", {"name": name, "arguments": args}, [None], snapshot=view)

    tools = {t["name"]: t for t in verification_tools.schemas(view)}
    assert "receipts" in tools["report_template"]["inputSchema"]["properties"]["layout"]["enum"]
    draft = call("report_template", layout="receipts")["structuredContent"]
    text = draft["template"]
    proof = call("verify_report", template=text, require_receipts=True)["structuredContent"]
    assert proof["verified"] and proof["text"] == text and proof["grounding_coverage"] == 1
    assert proof["text_sha256"] == hashlib.sha256(text.encode()).hexdigest()
    assert proof["evaluation_id"] == call("evaluate_claims")["structuredContent"]["evaluation_id"]
    for args in ({"anchored": False}, {"key": "untrusted"}, {"rules": "untrusted"}):
        assert call("verify_report", template=text, require_receipts=True, **args)["isError"]
    assert call("verify_report", template=text, require_receipts=False)["isError"]
    assert call("report_template", layout="receipts", claim="subset")["isError"]
    assert call("verify_report", template=compiler.anchored_table(), require_receipts=True)["isError"]
    view.report_compiler = g.ReportCompiler(RULES, **{s: snap.root for s, snap in compiler.snapshots.items()})
    denied = call("verify_report", template=text, require_receipts=True)
    assert denied["isError"] and json.loads(denied["content"][0]["text"])["grounding_coverage"] == 0


def test_sdk_filters_sync_and_async_text(compiler):
    text = g.cite(compiler, KEY)["text"]

    @g.grounded(compiler, KEY)
    def write(body):
        return body

    @g.grounded(compiler, KEY)
    async def draft(body):
        return body

    assert write(text) == asyncio.run(draft(text)) == text
    with pytest.raises(g.Refusal, match="unbound_report"):
        write(text + "BRCA2")
    with pytest.raises(g.Refusal, match="unbound_report"):
        asyncio.run(draft(text + "BRCA2"))


def test_context_view_is_bounded_and_expands_one_pinned_response(compiler):
    view = SimpleNamespace(report_compiler=compiler, watch_summary={})
    workspace = {t["name"] for t in verification_tools.schemas(view)}
    assert set(g.TOKEN_BUDGETS) == workspace.union(server.TOOLS)
    with policy.mount("offline"):
        result = server.call_tool("gene_lookup", {"gene": "HBB"}, None)
    raw = g.agent_view("gene_lookup", result)
    page = json.loads(raw)
    assert page["summary"]["symbol"] == "HBB" and "/hgnc_id" in page["pointers"]
    assert len(raw.encode()) <= page["token_budget"]
    one = g.agent_view("gene_lookup", result, pointer="/hgnc_id", expect=page["response_sha256"])
    assert json.loads(one)["value"] == result["structuredContent"]["hgnc_id"]
    result["structuredContent"]["hgnc_id"] = "wrong"
    with pytest.raises(g.Refusal, match="expected_response_digest"):
        g.agent_view("gene_lookup", result, pointer="/hgnc_id", expect=page["response_sha256"])
    data = {"structuredContent": {"text": "A" * 4096}}
    pin = json.loads(g.agent_view("protein_sequence", data))["response_sha256"]
    with pytest.raises(g.Refusal, match="context_budget_exceeded"):
        g.agent_view("protein_sequence", data, pointer="/text", expect=pin)


def test_cli_exit_codes(tmp_path, compiler, capsys):
    key = tmp_path / "test-key"
    key.write_bytes(KEY)
    root = str(compiler.snapshots["current"].root)
    args = ["--key", str(key), "--rules", str(RULES), "--baseline", root, "--current", root]
    assert g.main(["cite", *args]) == 0
    raw = capsys.readouterr().out
    report = tmp_path / "report"
    report.write_bytes(raw.encode())
    key.write_bytes(KEY.hex().encode() + b"\n")
    assert g.main(["verify", *args, str(report)]) == 0
    assert json.loads(capsys.readouterr().out)["verified"]
    report.write_text(raw + "HBB", encoding="utf-8")
    assert g.main(["verify", *args, str(report)]) == 1
    key.write_text("short")
    assert g.main(["cite", *args]) == 2
