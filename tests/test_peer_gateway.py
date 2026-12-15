"""Transport tests run with no public network, including the broker integration."""

import io
import json
import os
import shutil
import subprocess
import sys
import textwrap

import pytest

from biomount import fetch, ledger, mount, peer_proxy, policy
from biomount.config import CONFIG
from biomount.projects import Project


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "audit.jsonl"))


def message(ident, method, params=None):
    return {"jsonrpc": "2.0", "id": ident, "method": method, "params": params or {}}


def test_peer_stdout_noise_and_invalid_json_do_not_end_session():
    gateway = peer_proxy.Gateway("probe", "offline")
    child = subprocess_mock(
        'startup log\n[]\n{}\n{"id":true,"result":{"bad":1}}\n'
        '{"id":1,"result":{"bad":NaN}}\n{"id":1,"result":{"ok":true}}\n'
    )
    reply = gateway.exchange(message("client", "ping"), child)
    assert reply == {"jsonrpc": "2.0", "id": "client", "result": {"ok": True}}


def subprocess_mock(output):
    from types import SimpleNamespace

    return SimpleNamespace(stdin=io.StringIO(), stdout=io.StringIO(output))


def test_interleaved_gateway(tmp_path):
    # A blocking exchange would deadlock here. The peer needs both requests before it replies.
    script = tmp_path / "peer.py"
    script.write_text(
        textwrap.dedent("""
        import sys, json
        def read():
            raw = sys.stdin.readline()
            assert "private" not in raw, raw
            return json.loads(raw)
        def send(**value):
            print(json.dumps(dict(jsonrpc="2.0", **value)), flush=True)
        a, b = read(), read()
        print("a log message", flush=True)
        send(id=b["id"], result={"resources":[{"uri":"local://a"}]})
        send(method="notifications/progress", params=dict(progressToken=a["params"]["_meta"]["progressToken"],
            progress=2, total=5, message="opaque"))
        send(method="notifications/tools/list_changed", params={"opaque":"secret"})
        send(id=a["id"], result={"tools":[{"name":"gone"}],"nextCursor":"bad"})
        sys.stdin.read()
    """)
    )
    incoming = [
        message("private-a", "tools/list", {"_meta": {"progressToken": "private-token"}}),
        message("private-b", "resources/list"),
    ]
    gateway = peer_proxy.Gateway("test", "offline")
    out = io.StringIO()
    with subprocess.Popen([sys.executable, str(script)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as child:
        try:
            peer_proxy.serve(
                gateway,
                child,
                io.BytesIO(b"".join(json.dumps(x).encode() + b"\n" for x in incoming)),
                out,
                timeout=4,
            )
        finally:
            child.stdin.close()
    replies = [json.loads(line) for line in out.getvalue().splitlines()]
    assert [x.get("id", x.get("method")) for x in replies] == [
        "private-b",
        "notifications/progress",
        "notifications/tools/list_changed",
        "private-a",
    ]
    assert replies[1]["params"] == dict(progressToken="private-token", progress=2, total=5)
    assert "secret" not in out.getvalue()
    assert gateway.prepare("tools/call", {"name": "gone"}) is None
    assert gateway.prepare("tools/list", {"cursor": "bad"}) is None
    assert gateway.prepare("resources/read", {"uri": "local://a"})
    assert "private-token" not in ledger.path().read_text()


def project(**fields):
    return Project.parse(
        dict(
            format="biomount.project.v1",
            name="public",
            assembly="GRCh38",
            genes=["TP53", "SUBJECT01"],
            proteins=["P04637"],
            **fields,
        )
    )


def test_typed_lookups_require_explicit_approval_and_exact_catalog_match():
    from biomount.peer_public import Lookups

    valid = {"entity": "gene", "id": "TP53", "json": True}
    for source in (
        None,
        project(),
        project(allow_public_ids=True, sample_derived=["genes"]),
        project(allow_public_ids=True, privacy="offline"),
    ):
        with pytest.raises(ValueError):
            Lookups("private", source)
    with pytest.raises(ValueError):
        Lookups("offline", project(allow_public_ids=True))
    untrusted = peer_proxy.Gateway("wide", "private")
    untrusted.observe("tools/list", {"tools": [{"name": "get"}]})
    assert not untrusted.prepare("tools/call", dict(name="get", arguments=valid))
    broker = Lookups("private", project(allow_public_ids=True))
    proxy = peer_proxy.Gateway("wide", "private", broker)
    assert not proxy.prepare("tools/call", dict(name="get", arguments=valid))
    proxy.observe("tools/list", {"tools": [{"name": "get"}, {"name": "biomcp"}]})
    for bad in (
        {"id": "SUBJECT01"},
        {"id": "EGFR"},
        {"id": "TP53\n"},
        {"id": "rs123"},
        {"entity": "variant"},
        {"id": ["TP53"]},
        {"json": 1},
        {"sample_id": "patient"},
        {"url": "https://example.org"},
        {"sections": ["all"]},
        {"command": "get gene TP53"},
    ):
        reply = proxy.submit(
            message("a", "tools/call", dict(name="get", arguments={**valid, **bad})),
            lambda _: pytest.fail("unsafe request"),
            5,
        )
        assert reply["error"]["code"] == -32003
    assert not proxy.prepare("tools/call", dict(name="biomcp", arguments={"command": "get gene TP53"}))
    sent = []
    proxy.submit(message("b", "tools/call", dict(name="get", arguments=valid)), sent.append, 5)
    assert sent[0]["params"]["arguments"] == valid
    assert not broker.take("/uniprotkb/P04637.json")
    proxy.receive({"id": sent[0]["id"], "result": {}}, sent.append)
    assert not broker.active
    for value in ("TP53", "patient", "SUBJECT01"):
        assert value not in ledger.path().read_text()


def test_lookups_are_one_shot_and_never_pass_through_child_urls():
    from biomount.peer_public import Lookups

    lookups = Lookups("private", project(allow_public_ids=True))
    proxy = peer_proxy.Gateway("wide", "private", lookups)
    proxy.observe("tools/list", {"tools": [{"name": "get"}]})
    call = message("client", "tools/call", dict(name="get", arguments=dict(entity="protein", id="P04637")))
    assert proxy.submit(call, lambda _: None, 2) is None
    path = "/uniprotkb/P04637.json"
    for wrong in (path + "?sample=secret", "//extra" + path, "/uniprotkb/P00001.json", "http://example.com" + path):
        assert lookups.take(wrong) is None
    req = lookups.take(path).request
    assert (req.source, req.url, req.input_class) == ("UniProt REST", "https://rest.uniprot.org" + path, "S0")
    assert lookups.take(path) is None


def test_real_biomcp_in_isolated_namespace(tmp_path, monkeypatch):
    """Runs in the federation job. The outer namespace also has no network."""
    from biomount import peer_public

    cmd = shutil.which("biomcp")
    unshare = mount._network_namespace()
    if not cmd or not unshare:
        pytest.skip("requires biomcp-cli 0.9.3 and Linux user network namespaces")
    source = project(allow_public_ids=True)
    broker = peer_public.Lookups("private", source)
    gateway = peer_proxy.Gateway("wide", "private", broker)
    received = []

    def respond(req, wire):
        assert policy.current().mode == "private" and policy.current().public_ids
        assert not req.allow_redirects
        received.append((req.source, wire.full_url))
        if req.source == "MyGene.info":
            data = {
                "total": 1,
                "hits": [
                    {"symbol": "TP53", "taxid": 9606, "name": "test-gene", "entrezgene": "7157", "_id": "7157"}
                ],
            }
        else:
            data = {
                "primaryAccession": "P04637",
                "proteinDescription": {"recommendedName": {"fullName": {"value": "test-protein"}}},
            }
        return io.BytesIO(json.dumps(data).encode())

    monkeypatch.setattr(fetch, "_open_request", respond)
    env = {"HOME": str(tmp_path), "PATH": os.environ["PATH"], "LANG": "C.UTF-8", "TMPDIR": str(tmp_path)}
    with peer_public.launch(unshare, [cmd, "serve"], broker) as (args, handles):
        with subprocess.Popen(
            args, env=env, stdin=subprocess.PIPE, stdout=subprocess.PIPE, pass_fds=handles[:1], text=True
        ) as child:
            try:
                with peer_public.broker(handles, broker):

                    def exchange(method, params):
                        return gateway.exchange(message("client", method, params), child)["result"]

                    exchange("initialize", {"protocolVersion": "2025-06-18"})
                    gateway.exchange({"method": "notifications/initialized"}, child)
                    discovery = exchange("tools/list", {})
                    assert {r["name"] for r in discovery["tools"]} == {"get", "search"}
                    assert "TP53" not in json.dumps(discovery)
                    for entity, value, expected in [
                        ("gene", "TP53", "test-gene"),
                        ("protein", "P04637", "test-protein"),
                    ]:
                        reply = exchange("tools/call", {"name": "get", "arguments": dict(entity=entity, id=value)})
                        assert not reply["isError"] and expected in reply["content"][0]["text"]
                    reply = exchange(
                        "tools/call", {"name": "search", "arguments": dict(entity="gene", query="TP53", json=True)}
                    )
                    assert not reply["isError"] and "test-gene" in reply["content"][0]["text"]
            finally:
                child.terminate()
    assert [key for key, _ in received] == ["MyGene.info", "UniProt REST", "MyGene.info"]
    assert received[0][1].startswith("https://mygene.info/v3/query?q=symbol%3A%22TP53%22&")
    assert received[1][1] == "https://rest.uniprot.org/uniprotkb/P04637.json"
    assert received[2][1].startswith("https://mygene.info/v3/query?q=%28symbol%3ATP53+OR+alias%3ATP53%29&")
    report = ledger.report(verify=True)
    assert report["allowed"] == 9 and report["denied"] >= 1
    assert report["hosts"]["wide"]["denied"] == report["denied"]
    assert "TP53" not in ledger.path().read_text()


def test_timeout_and_cancellation_revoke_route_and_ignore_late_results():
    from biomount.peer_public import Lookups

    lookups = Lookups("private", project(allow_public_ids=True))
    gateway = peer_proxy.Gateway("wide", "private", lookups)
    gateway.observe("tools/list", {"tools": [{"name": "get"}]})
    call = message("patient", "tools/call", dict(name="get", arguments=dict(entity="gene", id="TP53")))
    sent = []
    gateway.submit(call, sent.append, 2)
    assert lookups.active
    gateway.submit(
        {"method": "notifications/cancelled", "params": {"requestId": "patient", "reason": "private"}},
        sent.append,
        2,
    )
    assert sent[-1]["params"] == {"requestId": 1}
    assert not lookups.active and not gateway.pending
    assert not gateway.receive({"id": 1, "result": {}}, sent.append)
    out = io.StringIO()
    with subprocess.Popen(
        [sys.executable, "-c", "import sys;sys.stdin.read()"], stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as child:
        try:
            peer_proxy.serve(gateway, child, io.BytesIO((json.dumps(call) + "\n").encode()), out, timeout=0.1)
        finally:
            child.stdin.close()
    assert json.loads(out.getvalue())["error"]["code"] == -32001
    assert not lookups.active and not gateway.pending


def test_explicit_public_mount_binds_profile_to_command_and_project(tmp_path, monkeypatch):
    from biomount import peer_public

    source = tmp_path / "project.json"
    spec = project(allow_public_ids=True)
    source.write_text(json.dumps(spec.spec()))
    args = [str(tmp_path / "target"), "--project", str(source), "--biomcp-public"]
    with pytest.raises(ValueError, match="--govern-peers"):
        mount.run(args, [])
    args += ["--with-biomcp", "--govern-peers"]
    with pytest.raises(ValueError, match="live project"):
        mount.run(args + ["--mode", "offline"], [])
    monkeypatch.setenv("MCPFS_FUSEFS", "/mock/mcpfs")
    monkeypatch.setattr(mount, "_require_runtime", lambda binary, options: None)
    monkeypatch.setattr(mount, "_network_namespace", lambda: "/mock/unshare")
    created = []

    def launched(exe, cmd, env):
        created.extend(cmd)
        raise SystemExit(0)

    monkeypatch.setattr(mount.os, "execvpe", launched)
    with pytest.raises(SystemExit):
        mount.run(args + ["--mode", "private"], [])
    expected = [
        "private",
        "wide",
        "--biomcp-public",
        str(source),
        peer_public.fingerprint(spec),
        "/mock/unshare",
        "biomcp",
        "serve",
    ]
    assert created[-len(expected) :] == expected
    source.write_text(json.dumps(project().spec()))
    with pytest.raises(ValueError, match="changed before launch"):
        peer_proxy.main(expected)


def test_discovery_notifications_clear_permissions_and_filter_secrets():
    gateway = peer_proxy.Gateway("probe", "private")
    meta = {
        "capabilities": {
            "tools": {"listChanged": True, "other": True},
            "resources": {"listChanged": True, "subscribe": True},
            "prompts": {},
        }
    }
    gateway.observe("initialize", meta)
    assert meta["capabilities"] == {"tools": {"listChanged": True}, "resources": {"listChanged": True}}
    gateway.observe("resources/list", {"resources": [{"uri": "local://old"}], "nextCursor": "next"})
    gateway.observe("resources/templates/list", {"nextCursor": "more"})
    change = "notifications/resources/list_changed"
    assert gateway.receive({"method": change, "params": {"opaque": "client-token"}}, None) == {
        "jsonrpc": "2.0",
        "method": change,
    }
    assert not gateway.prepare("resources/read", {"uri": "local://old"})
    assert not gateway.prepare("resources/list", {"cursor": "next"})
    assert not gateway.prepare("resources/templates/list", {"cursor": "more"})
    sent = []
    gateway.receive({"method": "roots/list", "id": "callback"}, sent.append)
    assert sent[0]["error"]["code"] == -32601


def test_broker_denials_are_audited_and_do_not_reach_transport(monkeypatch):
    from biomount.peer_public import Lookups

    broker = Lookups("private", project(allow_public_ids=True))
    monkeypatch.setattr(fetch, "open_stream", lambda _: pytest.fail("unauthorized send"))
    assert broker.read("/query?q=client-sensitive-id") is None
    assert ledger.report(verify=True)["denied"] == 1
    assert "client-sensitive-id" not in ledger.path().read_text()
    proxy = peer_proxy.Gateway("wide", "private", broker)
    proxy.observe("tools/list", {"tools": [{"name": "search"}]})
    for bad in ["SUBJECT01", "TP53 AND HBB", "ENSG00000141510", "TP53/extra"]:
        assert proxy.prepare("tools/call", dict(name="search", arguments=dict(entity="gene", query=bad))) is None
    assert proxy.prepare("tools/call", dict(name="search", arguments=dict(entity="gene", id="TP53"))) is None


def test_no_redirect_even_on_open_mount(monkeypatch):
    from biomount.peer_public import Lookups
    import urllib.request

    broker = Lookups("open", project(allow_public_ids=True))
    request = broker.route("get", dict(entity="protein", id="P04637")).request

    def intercept(opener, wire, **kwargs):
        redirect = next(h for h in opener.handlers if isinstance(h, urllib.request.HTTPRedirectHandler))
        redirect.redirect_request(wire, None, 302, "", {}, "https://rest.uniprot.org/second")
        pytest.fail("the user approved one exact path")

    monkeypatch.setattr(urllib.request.OpenerDirector, "open", intercept)
    with pytest.raises(policy.PolicyDenied):
        fetch.open_stream(request)
    assert ledger.report(verify=True)["denied"] == 1
