"""Run a real Streamable HTTP client against the fixed, public APP workspace."""

import asyncio
from datetime import timedelta
import json
from threading import Event
from time import time

import pytest

from benchmarks.report_adversarial import KEY, RULES, hybrid
from biomount import mcp_http, report, verification_tools, workspace
from biomount.config import CONFIG
from biomount.mcp_oauth import Resource

mcp = pytest.importorskip("mcp")
transport = pytest.importorskip("mcp.client.streamable_http")
if not hasattr(transport, "streamable_http_client"):
    pytest.skip("requires the MCP SDK with injectable HTTP clients", allow_module_level=True)
httpx = pytest.importorskip("httpx")
jwt = pytest.importorskip("jwt")
pytest.importorskip("cryptography")
from cryptography.hazmat.primitives.asymmetric import rsa
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat


@pytest.fixture
def comparison_for_sdk(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    source = hybrid(tmp_path)
    workspace.build(source, source, tmp_path / "comparison")
    return tmp_path / "comparison"


@pytest.fixture
def endpoint(tmp_path, comparison_for_sdk):
    view = workspace.Workspace(comparison_for_sdk)
    view.report_compiler = report.ReportCompiler(RULES, workspace=view)

    key = rsa.generate_private_key(public_exponent=65537, key_size=2048)
    (tmp_path / "test.pem").write_bytes(key.public_key().public_bytes(Encoding.PEM, PublicFormat.SubjectPublicKeyInfo))
    resource = Resource({"resource": "https://bio.example.org/mcp", "issuer": "https://issuer.example.org",
                         "origins": [], "public_key": "test.pem"}, tmp_path)
    now = int(time())
    token = jwt.encode({"iss": resource.issuer, "aud": resource.resource, "scope": "biomount:read",
                        "sub": "reviewer", "client_id": "sdk", "iat": now, "exp": now + 120, "jti": "local"},
                       key, algorithm="RS256", headers={"typ": "at+jwt"})
    return mcp_http.Endpoint(view, resource), {"Authorization": "Bearer " + token}


def test_client_validates_json_and_receives_sse_progress(endpoint, monkeypatch):
    app, headers = endpoint
    started = Event()
    progress = []
    media = set()
    evaluate = verification_tools._evaluate

    # ASGITransport buffers complete responses. Wait for the first server-side
    # event before running the real evaluator, then check delivery via the SDK.
    def slow_evaluation(compiler, args):
        assert started.wait(timeout=8)
        return evaluate(compiler, args)

    monkeypatch.setattr(verification_tools, "_evaluate", slow_evaluation)

    async def observed(scope, receive, send):
        async def forward(event):
            if event.get("status") == 200:
                media.add(dict(event["headers"])[b"content-type"].split(b";")[0])
            if event.get("more_body") and b"notifications/progress" in event["body"]:
                started.set()
            await send(event)
        await app(scope, receive, forward)

    async def on_progress(value, total, message):
        progress.append(value)

    async def check_workspace(client, session_id):
        init = await client.initialize()
        assert init.protocolVersion in mcp_http.VERSIONS and session_id() is None
        assert init.capabilities.tools and init.capabilities.resources is None
        tools = (await client.list_tools()).tools
        assert {t.name for t in tools} == {"list_claims", "evaluate_claims", "report_template", "verify_report"}
        assert all(t.outputSchema and t.annotations.readOnlyHint for t in tools)
        page = (await client.call_tool("list_claims")).structuredContent
        assert page["claims"][0]["id"] == KEY
        checked = await client.call_tool("evaluate_claims", progress_callback=on_progress)
        assert progress and progress == list(range(1, len(progress) + 1))
        result = checked.structuredContent
        assert result == json.loads(checked.content[0].text)
        assert result["rules_sha256"] == page["rules_sha256"]
        assert result["summary"]["still_holds"] == 1
        template = (await client.call_tool("report_template")).structuredContent["template"]
        proof = (await client.call_tool("verify_report", {"template": template})).structuredContent
        assert proof["evaluation_id"] == result["evaluation_id"]
        assert "review stars 2 → 2" in proof["text"]
        refused = await client.call_tool("verify_report", {"template": template, "anchored": False})
        assert refused.isError and refused.structuredContent is None
        assert json.loads(refused.content[0].text)["code"] == "strict_mode_required"
        with pytest.raises(mcp.McpError) as denied:
            await client.call_tool("draft_claim", {"id": KEY, "premise": 1})
        assert denied.value.error.code == -32601

    async def run():
        async with httpx.AsyncClient(transport=httpx.ASGITransport(app=observed), headers=headers) as http:
            async with transport.streamable_http_client(app.resource.resource, http_client=http) as streams:
                read, write, session_id = streams
                async with mcp.ClientSession(read, write, read_timeout_seconds=timedelta(seconds=15)) as client:
                    await check_workspace(client, session_id)

    asyncio.run(run())
    assert media == {b"application/json", b"text/event-stream"}


def test_auth_is_checked_on_every_post_and_resource_browsing_is_unavailable(endpoint):
    app, bearer = endpoint
    url = app.resource.resource
    accept = {"Accept": "application/json, text/event-stream"}
    headers = {**accept, **bearer}
    ping = {"jsonrpc": "2.0", "id": 3, "method": "ping"}

    async def run():
        async with httpx.AsyncClient(transport=httpx.ASGITransport(app=app)) as client:
            metadata = await client.get("https://bio.example.org" + app.resource.metadata_path)
            assert metadata.status_code == 200 and metadata.json() == app.resource.metadata
            assert (await client.get(url, headers=bearer)).status_code == 405
            assert (await client.post(url, headers=headers, json=ping)).json()["result"] == {}
            denied = await client.post(url, headers=accept, json=ping)
            assert denied.status_code == 401 and app.resource.metadata_path in denied.headers["www-authenticate"]
            for extra, code in [({"Origin": "null"}, 403), ({"Host": "localhost"}, 403),
                                ({"Authorization": "Bearer example"}, 401), ({"Accept": "*/*"}, 406),
                                ({"Content-Type": "text/plain"}, 415), ({"MCP-Protocol-Version": "2099"}, 400)]:
                reply = await client.post(url, headers={**headers, **extra}, json=ping)
                assert reply.status_code == code and not reply.content
            duplicate = [*headers.items(), ("Authorization", "Bearer placeholder")]
            assert (await client.post(url, headers=duplicate, json=ping)).status_code == 400
            notify = {"jsonrpc": "2.0", "method": "notifications/initialized"}
            assert (await client.post(url, headers=headers, json=notify)).status_code == 202
            assert (await client.post(url + "?access_token=example", headers=headers, json=ping)).status_code == 400
            for method in ("resources/list", "resources/read", "tasks/list", "tools/call"):
                msg = {**ping, "method": method, "params": {"name": "gene_lookup"}}
                reply = await client.post(url, headers=headers, json=msg)
                assert reply.json()["error"]["code"] == -32601
            for body, code in [(b'{"method":0,"method":"ping"}', 400), (b'[]', 400), (b'NaN', 400),
                               (b' ' * (mcp_http.MAX_BODY + 1), 413)]:
                reply = await client.post(url, headers={**headers, "Content-Type": "application/json"}, content=body)
                assert reply.status_code == code
    asyncio.run(run())


def test_server_never_binds_an_external_interface(endpoint, tmp_path, monkeypatch):
    uvicorn = pytest.importorskip("uvicorn")
    app, _ = endpoint
    config = tmp_path / "http.json"
    config.write_text(json.dumps(dict(resource=app.resource.resource, issuer=app.resource.issuer,
                                      origins=[], public_key="test.pem")))
    seen = []
    monkeypatch.setattr(uvicorn, "run", lambda app, **kw: seen.append(kw))
    assert mcp_http.serve(app.view, config, 0) == 2
    assert mcp_http.serve(app.view, config, 8765) == 0
    config.write_text("{}")
    assert mcp_http.serve(app.view, config) == 2
    opts, = seen
    assert opts["host"] == "127.0.0.1" and opts["port"] == 8765
    assert not opts["access_log"] and not opts["proxy_headers"]


def test_real_stdio_sdk_elicitation_retains_draft_status(comparison_for_sdk):
    import sys
    from mcp.client.stdio import stdio_client
    from mcp.types import ElicitResult

    asked = []

    async def review(context, params):
        asked.append(params)
        return ElicitResult(action="accept", content={"confirm": True})

    async def run():
        program = mcp.StdioServerParameters(command=sys.executable, args=[
            "-m", "biomount", "--mode", "offline", "serve", "--workspace", str(comparison_for_sdk),
            "--report-rules", str(RULES)])
        async with stdio_client(program) as (reader, writer):
            async with mcp.ClientSession(reader, writer, elicitation_callback=review,
                                         read_timeout_seconds=timedelta(seconds=12)) as client:
                await client.initialize()
                await client.list_tools()
                response = await client.call_tool("draft_claim", {"id": KEY, "premise": 1, "threshold": "4"})
                draft = response.structuredContent
                prompt, = asked
                assert draft["proposed_sha256"] in prompt.message and prompt.requestedSchema["required"] == ["confirm"]
                assert draft["review"]["status"] == "confirmed_for_review"
                assert draft["human_review_required"] and not draft["human_endorsed"]
    asyncio.run(run())


def test_sdk_task_returns_the_same_evidence_as_a_sync_lookup(tmp_path):
    import sys
    from mcp.client.stdio import stdio_client
    from mcp.types import CallToolResult

    async def run():
        program = mcp.StdioServerParameters(
            command=sys.executable, args=["-m", "biomount", "--mode", "offline", "serve"],
            env={"BIOMOUNT_DATA_DIR": str(tmp_path / "data"), "BIOMOUNT_CACHE_DIR": str(tmp_path / "cache")})
        async with stdio_client(program) as (reader, writer):
            async with mcp.ClientSession(reader, writer, read_timeout_seconds=timedelta(seconds=15)) as client:
                init = await client.initialize()
                assert init.capabilities.tasks.requests.tools.call
                tools = (await client.list_tools()).tools
                assert len(tools) == 14 and all(tool.execution.taskSupport == "optional" for tool in tools)
                args = {"gene": "HBB"}
                first = await client.call_tool("gene_lookup", args)
                tasks = client.experimental
                ticket = await tasks.call_tool_as_task("gene_lookup", args)
                key = ticket.task.taskId
                result = await tasks.get_task_result(key, CallToolResult)
                assert not result.isError and not first.isError
                assert result.structuredContent["entrez_id"] == first.structuredContent["entrez_id"] == 3043
                assert (await tasks.get_task(key)).status == "completed"
                assert [t.taskId for t in (await tasks.list_tasks()).tasks] == [key]
    asyncio.run(run())
