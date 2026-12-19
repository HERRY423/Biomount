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
            command=sys.executable, args=["-m", "biomount", "--mode", "offline", "serve", "--classic"],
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


def test_code_http_oauth_has_only_public_read_operations(endpoint, tmp_path):
    from biomount import code_channel, session, open_session
    classic, headers = endpoint
    path = tmp_path / "data.tsv"
    path.write_text("id\tx\nK\t2\n")
    with session("paper", root=tmp_path / "paper", public=True) as s:
        table = s.bind_table(path, key="id")
        s.claim("positive", table["K"].x > 0)
    view = open_session(s.lock, expect_lock=s.receipt["sha256"])
    for opts in (dict(lookup=True), dict(daemon=tmp_path)):
        with pytest.raises(ValueError):
            mcp_http.Endpoint(code_channel.CodeChannel(review=view, **opts), classic.resource)
    app = mcp_http.Endpoint(code_channel.CodeChannel(review=view, workspace=classic.view), classic.resource)

    async def run():
        url = app.resource.resource
        async with httpx.AsyncClient(transport=httpx.ASGITransport(app=app)) as http:
            ping = dict(jsonrpc="2.0", id=1, method="tools/list")
            assert (await http.post(url, headers={"Accept": "application/json, text/event-stream"}, json=ping)).status_code == 401
        async with httpx.AsyncClient(transport=httpx.ASGITransport(app=app), headers=headers) as http:
            async with transport.streamable_http_client(url, http_client=http) as streams:
                async with mcp.ClientSession(*streams[:2], read_timeout_seconds=timedelta(seconds=20)) as client:
                    await client.initialize()
                    tools = (await client.list_tools()).tools
                    assert [t.name for t in tools] == ["schema_search", "epistemic_exec"]
                    assert all(t.annotations.readOnlyHint and not t.annotations.openWorldHint for t in tools)
                    reply = await client.call_tool("epistemic_exec", {"script": [
                        dict(op="batch", table="@e1", rule=[">", "x", 0]),
                        dict(op="workspace", name="list_claims"),
                        dict(op="report", template="Figure 1 @status:positive")]})
                    a, b, c = reply.structuredContent["results"]
                    assert a["current"]["supported"] == 1 and b["claims"] and c["markdown"] == "Figure 1 supported"
                    for step in (dict(op="workspace", name="draft_claim", arguments={"id": KEY, "premise": 1}),
                                 dict(op="lookup", name="gene_lookup"), dict(op="propose"),
                                 dict(op="daemon", uri="file://no"), dict(op="receive")):
                        assert (await client.call_tool("epistemic_exec", {"script": [step]})).isError
    asyncio.run(run())


def test_signed_delivery_and_oauth_reads_share_a_replica_not_credentials(endpoint, tmp_path):
    pytest.importorskip("rfc8785")
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
    from biomount import a2a_facts as wire, code_channel, fact_bus, fact_signer, fact_transport
    from examples.discovery.facts import AS_OF, PACK, SCOPE, make_editions

    classic, oauth = endpoint
    sender, host = "https://issuer.example/a2a", "https://bio.example.org"
    private, recipient = Ed25519PrivateKey.generate(), Ed25519PrivateKey.generate()
    signer = fact_signer(sender, private)
    card = fact_signer(host + "/a2a", recipient).card
    bus = fact_bus({sender: private.public_key()}, packs=[PACK], scope=SCOPE, as_of=AS_OF, require_bh=True)
    a2a = fact_transport.Endpoint(bus, card, recipient.public_key())
    channel = code_channel.CodeChannel(receiver=bus, a2a=a2a)
    app = mcp_http.Endpoint(channel, classic.resource)
    assert "receive" not in channel.operations
    yes, no = [signer.issue(v, "signal", entity="HGNC:6407", scope=SCOPE, pack=PACK)
               for v in make_editions(tmp_path)]

    async def run():
        async with httpx.AsyncClient(transport=httpx.ASGITransport(app=app), base_url=host) as http:
            assert (await http.get(fact_transport.DISCOVERY)).json() == card
            async def submit(part):
                params = signer.delivery(card, recipient.public_key(), [part])
                req = dict(jsonrpc="2.0", method="SendMessage", id=42, params=params)
                response = await http.post("/a2a", json=req)
                return response.json()["result"]["message"]["parts"][0]["data"]
            async def invoke(step, credentials):
                params = dict(name="epistemic_exec", arguments={"script": [step]})
                req = dict(jsonrpc="2.0", method="tools/call", id=1, params=params)
                return await http.post("/mcp", headers={**credentials, "Accept": "application/json, text/event-stream"},
                                       json=req)
            unsigned = dict(jsonrpc="2.0", method="SendMessage", id=42, params={"message": wire.message(yes)})
            assert "error" in (await http.post("/a2a", headers=oauth, json=unsigned)).json()
            assert not bus.inventory()
            first = await submit(yes)
            check = dict(op="decision", proposition=first["results"][0]["group"]["proposition"])
            assert (await invoke(check, {})).status_code == 401
            assert (await invoke(check, oauth)).json()["result"]["structuredContent"]["results"][0]["authorized"]
            refused = await invoke(dict(op="receive", card=signer.card, message=wire.message(no)), oauth)
            assert refused.json()["result"]["isError"] and len(bus.inventory()) == 1
            assert not (await submit(no))["authorized"]
            final = (await invoke(check, oauth)).json()["result"]["structuredContent"]["results"][0]
            assert final["status"] == "conflicted" and not final["authorized"] and final["facts"] == 2
    asyncio.run(run())
