"""A dedicated agent connection reads only one fully replayed, host-selected report."""

import asyncio
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

import biomount as bm
from biomount.brief_cli import main

NAMES = {"review_report", "verify_claim", "find_evidence_gaps", "explain_change", "monitor_study", "accept_evidence"}


@pytest.fixture
def study(tmp_path):
    paper, earlier, data = tmp_path / "secret.md", tmp_path / "earlier.csv", tmp_path / "secretdata.csv"
    paper.write_text(
        "gene:PrivateID padj < .05.\n"
        "gene:PrivateID is downregulated (log2FC > -2).\n"
        "gene:PrivateID padj < .05, proving a universal benefit.\n"
        "The mechanism remains unknown.\n",
        encoding="utf-8",
    )
    earlier.write_text("gene,padj,log2FC\nPrivateID,0.02,-1.1\n")
    data.write_text("gene,padj,log2FC\nPrivateID,0.02762,1.2\n")
    _, pin = bm.review_report(paper, [data], baseline=[earlier], out=tmp_path / "draft")
    root = tmp_path / "active"
    from biomount import report_review

    _, pin = report_review.update(tmp_path / "draft", expect=pin, out=root, confirm_all=True)
    return root, pin


def _args(view, i):
    s = view["statements"][i]
    return {"claim_id": s["id"], "review_sha256": view["review_sha256"], "span_sha256": s["span_sha256"]}


def test_default_readonly_no_leaks_and_both_pins_needed(study):
    folder, pin = study
    agent = bm.open_review(folder, expect=pin)
    start = agent.review_report(limit=2)
    assert start["redacted"] and start["next_offset"] == 2 and start["total"] == 4
    page = agent.call("review_report", {"offset": 2})
    assert page["next_offset"] is None and page["statements"][0]["id"] == "S0003"
    receipt = agent.accept_evidence(**_args(start, 0))
    assert receipt["accepted"] and receipt["session_sha256"] and receipt["evidence"][0]["current"]["row_sha256"]
    assert agent.explain_change("S0002")["statement"]["event"] == "now_false"
    assert agent.verify_claim("S0002")["statement"]["blocked_by"] == ["direction_mismatch", "falsified"]
    assert agent.monitor_study()["total"] == 3
    assert agent.find_evidence_gaps()["total"] == 3
    for view in [start, page]:
        for i in range(2):
            item = agent.accept_evidence(**_args(view, i))
            if not (view is start and i == 0):
                assert not item["accepted"] and not item["evidence"] and item["blocked_by"]
    tools = agent.tools
    assert {t["name"] for t in tools} == NAMES and all(t["annotations"]["readOnlyHint"] for t in tools)
    assert "text" not in tools[0]["inputSchema"]["properties"]
    outputs = [
        agent.call(
            name,
            {"claim_id": "S0002"}
            if name in ("verify_claim", "explain_change")
            else _args(start, 0)
            if name == "accept_evidence"
            else {},
        )
        for name in NAMES
    ]
    encoded = json.dumps(outputs)
    for phrase in ("secret", "PrivateID", "0.02762", "universal", str(folder), "padj", "log2FoldChange"):
        assert phrase not in encoded
    start["statements"][0]["admissible"] = False
    agent.verify_claim("S0001")["statement"]["parts"].clear()
    receipt["evidence"][0]["status"] = "bad"
    assert agent.verify_claim("S0001")["statement"]["parts"] and agent.accept_evidence(**_args(start, 0))["accepted"]
    for bad in ("span_sha256", "review_sha256"):
        with pytest.raises(ValueError, match="pin"):
            agent.accept_evidence(**dict(_args(start, 0), **{bad: "0" * 64}))
    with pytest.raises(ValueError, match="pin"):
        bm.open_review(folder, expect="0" * 64)


def test_drafts_are_separately_authorized_untrusted_and_never_admitted(study):
    folder, pin = study
    text = "gene:PrivateID is downregulated."
    restricted = bm.open_review(folder, expect=pin, share_excerpts=True)
    assert "PrivateID" in restricted.review_report()["statements"][0]["text"]
    with pytest.raises(ValueError, match="disabled"):
        restricted.verify_claim(text=text)
    agent = bm.open_review(folder, expect=pin, allow_drafts=True, share_excerpts=True)
    (folder / "report.md").write_text("modified after startup")
    result = agent.verify_claim(text=text)
    assert result["draft_sha256"] and result["statement"]["state"] == "falsified"
    assert result["statement"]["evidence"][0]["current"]["value"] == 1.2
    draft = agent.review_report(text="gene:PrivateID upregulated. gene:PrivateID padj < .05.")
    assert draft["total"] == 2 and all(s["state"] == "supported" and not s["admissible"] for s in draft["statements"])
    with pytest.raises(ValueError, match="unknown pinned"):
        agent.accept_evidence(**_args(draft, 0))
    assert agent.verify_claim("S0001")["statement"]["admissible"]
    for bad in (
        {"text": "a. b."},
        {"text": "x" * 8193},
        {"text": text, "claim_id": "S0002"},
        {"text": ""},
        {"text": 5},
    ):
        with pytest.raises(ValueError):
            agent.call("verify_claim", bad)
    with ThreadPoolExecutor(max_workers=4) as pool:
        outputs = list(pool.map(lambda _: agent.verify_claim(text=text), range(8)))
    assert all(x == result for x in outputs)
    with pytest.raises(ValueError):
        bm.open_review(folder, expect=pin)


@pytest.mark.parametrize(
    "name,args",
    [
        ("report_review", {}),
        ("review_report", {"path": "secret.md"}),
        ("accept_evidence", {"claim_id": "S0001"}),
        ("verify_claim", {"claim_id": "R0001"}),
        ("verify_claim", {"text": "find a row"}),
        ("review_report", {"offset": True}),
        ("review_report", {"limit": 0}),
        ("review_report", {"limit": 26}),
        ("review_report", {"offset": -1}),
        ("monitor_study", {"limit": None}),
        ("__dict__", {}),
        ("_get", {"claim_id": "S0001"}),
        ("review_report", []),
    ],
)
def test_never_dispatch_arbitrary_methods_and_paths(study, name, args):
    folder, pin = study
    agent = bm.open_review(folder, expect=pin)
    with pytest.raises(ValueError):
        agent.call(name, args)


def _command(study):
    folder, pin = study
    return ["-m", "biomount", "report", "review", "--serve", str(folder), "--expect", pin]


def test_real_stdio_isolated_and_strict(study):
    calls = [
        ("initialize", {"protocolVersion": "2025-11-25"}),
        ("tools/list", {}),
        ("resources/list", {}),
        ("tools/call", {"name": "review_report"}),
        ("tools/call", {"name": "gene_lookup", "arguments": {"gene": "PrivateID"}}),
        ("tools/call", {"name": "verify_claim", "arguments": {"claim_id": "S0002"}}),
        ("tools/call", {"name": "monitor_study", "task": {}}),
        ("tools/call", {"name": "review_report", "arguments": {"text": "secret"}}),
    ]
    payload = "".join(
        json.dumps({"jsonrpc": "2.0", "id": i, "method": m, "params": p}) + "\n" for i, (m, p) in enumerate(calls)
    )
    payload += '{"jsonrpc":"2.0","method":"ping","id":55,"id":66}\n'
    result = subprocess.run(
        [sys.executable, *_command(study)],
        input=payload,
        capture_output=True,
        text=True,
        cwd=Path(__file__).resolve().parents[1],
        check=True,
        timeout=60,
    )
    assert "PrivateID" not in result.stdout and "secret" not in result.stdout
    replies = {line["id"]: line for line in map(json.loads, result.stdout.splitlines())}
    assert replies[0]["result"]["serverInfo"]["version"] == "0.5.0"
    assert {s["name"] for s in replies[1]["result"]["tools"]} == NAMES
    assert replies[2]["error"]["code"] == -32601 and replies[None]["error"]["code"] == -32700
    assert all(replies[i]["result"]["isError"] for i in (4, 6, 7))
    assert replies[3]["result"]["structuredContent"]["redacted"]
    assert replies[5]["result"]["structuredContent"]["statement"]["state"] == "falsified"


def test_mcp_python_sdk_end_to_end(study):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client

    async def run():
        env = {"PYTHONPATH": str(Path(__file__).resolve().parents[1])}
        params = mcp.StdioServerParameters(command=sys.executable, args=[*_command(study), "--allow-drafts"], env=env)
        async with stdio_client(params) as (reader, writer), mcp.ClientSession(reader, writer) as client:
            await client.initialize()
            assert {t.name for t in (await client.list_tools()).tools} == NAMES

            async def call(name, **kwargs):
                reply = await client.call_tool(name, kwargs)
                assert not reply.isError
                data = json.loads(reply.content[0].text)
                if hasattr(reply, "structuredContent"):
                    assert data == reply.structuredContent
                return data

            report = await call("review_report")
            assert (await call("verify_claim", claim_id="S0003"))["statement"]["coverage"] == "partial"
            assert (await call("verify_claim", text="gene:PrivateID upregulated."))["statement"]["id"] == "D0001"
            assert (await call("explain_change", claim_id="S0002"))["statement"]["changed"]
            assert (await call("monitor_study"))["total"] == 3
            assert (await call("find_evidence_gaps"))["total"] == 3
            assert (await call("accept_evidence", **_args(report, 0)))["accepted"]
            assert not (await call("accept_evidence", **_args(report, 1)))["accepted"]

    asyncio.run(run())


def test_server_options_are_not_general_file_access(study, capsys):
    folder, pin = study
    for cmd in (
        ["--serve", str(folder)],
        ["--serve", str(folder), "--expect", pin, "--json"],
        ["--allow-drafts"],
        ["--share-excerpts"],
    ):
        with pytest.raises(SystemExit) as exc:
            main(["review", *cmd])
        assert exc.value.code == 2
    assert main(["review", "--serve", str(folder), "--expect", "0" * 64]) == 2
    assert "Traceback" not in capsys.readouterr().err


@pytest.mark.parametrize("client", ["mcp", "biomni", "langchain", "codex"])
def test_client_settings_are_scoped_and_replayed_before_export(study, capsys, client):
    folder, pin = study
    args = ["review", "--serve", str(folder), "--expect", pin, "--allow-drafts", "--client-config", client]
    assert main(args) == 0
    output = capsys.readouterr().out
    assert "PrivateID" not in output and "--share-excerpts" not in output
    if client == "codex":
        assert output.startswith("[mcp_servers.biomount_review]\n")
        options = json.loads(output.partition("args = ")[2])
    else:
        config = json.loads(output)
        if client == "biomni":
            options = config["mcp_servers"]["biomount_review"]["command"][1:]
        elif client == "langchain":
            assert config["biomount_review"]["transport"] == "stdio"
            options = config["biomount_review"]["args"]
        else:
            options = config["mcpServers"]["biomount_review"]["args"]
    assert options == ["-I", *_command(study), "--allow-drafts"]
    (folder / "review.html").write_text("stale")
    assert main(args) == 2
    assert not capsys.readouterr().out


def test_manifest_of_lost_monitors_is_paged_and_never_releases_old_prose(study, tmp_path):
    from biomount import report_review

    folder, pin = study
    paper = tmp_path / "new.md"
    paper.write_text("gene:PrivateID padj < .05.\n")
    view, new_pin = report_review.update(folder, expect=pin, out=tmp_path / "revised", revise=paper)
    agent = bm.open_review(tmp_path / "revised", expect=new_pin)
    summary = agent.review_report()
    assert summary["revision"]["removed_monitored"] == 2 and not view["summary"]["revision"]["pending"]
    assert summary["revision_parent_sha256"] == pin
    first = agent.monitor_study(limit=1)
    second = agent.monitor_study(offset=first["next_offset"], limit=1)
    assert first["removed_checks"][0]["id"] == "R0002"
    assert second["removed_checks"][0]["id"] == "R0003" and second["next_offset"] is None
    assert "PrivateID" not in json.dumps([first, second])
    assert agent.verify_claim("S0001")["statement"]["evidence"][0]["revision"]["status"] == "retained"
    assert main(["review", "--verify", str(tmp_path / "revised"), "--expect", new_pin, "--fail-on", "revision"]) == 1


def test_protocol_errors_limits_tool_schemas_and_read_only_replies(study):
    from biomount.server import RpcError

    folder, pin = study
    for settings in [{"allow_drafts": 1}, {"share_excerpts": "yes"}]:
        with pytest.raises(ValueError):
            bm.open_review(folder, expect=pin, **settings)
    agent = bm.open_review(folder, expect=pin, allow_drafts=True, share_excerpts=True)
    version = [None]

    def request(method, **kwargs):
        return agent.handle_bus(method, kwargs, version)

    with pytest.raises(RpcError):
        request("tools/list")
    assert request("initialize", protocolVersion="2025-11-25")["serverInfo"]["version"] == bm.__version__
    assert request("ping") == {}
    for method in ("resources/read", "resources/templates/list", "tools/unsupported"):
        with pytest.raises(RpcError):
            request(method)
    names = {tool["name"] for tool in request("tools/list")["tools"]}
    assert names == NAMES
    for params in (
        {"name": "review_report", "task": {}},
        {"name": "write_file"},
        {"name": "verify_claim", "arguments": []},
        {},
    ):
        assert request("tools/call", **params)["isError"]
    data = request("tools/call", name="review_report", arguments={})
    assert not data["isError"] and json.loads(data["content"][0]["text"]) == data["structuredContent"]
    assert "PrivateID" in data["content"][0]["text"]
    with pytest.raises(ValueError, match="split"):
        agent.review_report(text="gene:PrivateID padj < .05.\n" * 129)


def test_mcp_schemas_match_detached_payloads(study):
    schema = pytest.importorskip("jsonschema")
    folder, pin = study
    for allow_drafts in (False, True):
        agent = bm.open_review(folder, expect=pin, allow_drafts=allow_drafts)
        view = agent.review_report()
        for spec in agent.tools:
            name = spec["name"]
            args = (
                {"claim_id": "S0002"}
                if name in ("verify_claim", "explain_change")
                else (_args(view, 0) if name == "accept_evidence" else {})
            )
            schema.validate(args, spec["inputSchema"])
            schema.validate(agent.call(name, args), spec["outputSchema"])
            with pytest.raises(schema.ValidationError):
                schema.validate(dict(args, path="new.csv"), spec["inputSchema"])
            if name == "verify_claim":
                answer = _args(view, 0)
                request = {"claim_id": answer.pop("claim_id"), "answer": dict(answer, verdict="supported")}
                schema.validate(request, spec["inputSchema"])
                reply = agent.call(name, request)
                schema.validate(reply, spec["outputSchema"])
                assert reply["delivery"]["status"] == "attached"
                for invalid in (dict(request, text="draft"), {"text": "draft", "answer": request["answer"]}):
                    with pytest.raises(schema.ValidationError):
                        schema.validate(invalid, spec["inputSchema"])
                    with pytest.raises(ValueError):
                        agent.call(name, invalid)
