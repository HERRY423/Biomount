"""A proposed rule stays a draft even if a client acknowledges the form."""

from contextlib import contextmanager
import json
import os
import subprocess
import sys
import threading

import pytest

from benchmarks.report_adversarial import KEY, RULES, hybrid
from biomount import workspace
from biomount.config import CONFIG
from biomount.mcp_review import ReviewForms

DRAFT = {"name": "draft_claim", "arguments": {"id": KEY, "premise": 1, "threshold": "4"}}
YES = {"action": "accept", "content": {"confirm": True}}


@contextmanager
def channel(tmp_path, *options):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_DATA_DIR=str(tmp_path / "data"), BIOMOUNT_CACHE_DIR=str(tmp_path / "cache"))
    with subprocess.Popen([sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", "serve", *options],
                          env=env, text=True, encoding="utf-8", stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE) as child:
        timer = threading.Timer(30, child.kill)
        timer.start()

        def send(i, method=None, **params):
            msg = {"jsonrpc": "2.0"}
            if i is not None:
                msg["id"] = i
            msg.update({"method": method, "params": params} if method else {"result": params})
            child.stdin.write(json.dumps(msg) + "\n")
            child.stdin.flush()

        def read():
            raw = child.stdout.readline()
            assert raw, child.stderr.read()
            return json.loads(raw)

        try:
            yield send, read
        finally:
            child.stdin.close()
            child.wait()
            timer.cancel()
            assert not child.returncode, child.stderr.read()


@pytest.fixture
def comparison(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    frozen = hybrid(tmp_path)
    view = tmp_path / "comparison"
    workspace.build(frozen, frozen, view)
    return ("--workspace", view, "--report-rules", RULES)


def test_form_is_bound_to_the_requested_change_and_never_endorses_it(tmp_path, comparison):
    with channel(tmp_path, *comparison) as (send, read):
        send(1, "initialize", protocolVersion="2025-11-25", capabilities={"elicitation": {"form": {}}})
        assert "tasks" not in read()["result"]["capabilities"]
        send(None, "notifications/initialized")
        send(2, "tools/call", name="evaluate_claims")
        original = read()["result"]
        send(3, "tools/call", **DRAFT)
        prompt = read()
        assert prompt["method"] == "elicitation/create"
        params = prompt["params"]
        assert params["mode"] == "form" and params["requestedSchema"]["required"] == ["confirm"]
        assert KEY in params["message"] and '"value": 4' in params["message"]
        assert str(tmp_path) not in str(prompt)
        send("wrong-id", **YES)
        send(4, "ping")
        assert read()["id"] == 4
        send(prompt["id"], **YES)
        reply = read()
        assert reply["id"] == 3
        draft = reply["result"]["structuredContent"]
        assert draft == json.loads(reply["result"]["content"][0]["text"])
        assert draft["review"]["status"] == "confirmed_for_review"
        assert draft["proposed_sha256"] in params["message"]
        assert draft["status"] == "draft" and draft["human_review_required"]
        assert not draft["human_endorsed"] and not draft["machine_grounded"]
        for i, answer in enumerate([{"action": "decline"}, {"action": "cancel"}, {"action": "accept"},
                                    {"action": "accept", "content": {"confirm": 1}}], 5):
            send(i, "tools/call", **DRAFT)
            current = read()
            assert current["id"] != prompt["id"]
            send(prompt["id"], **YES)
            send(current["id"], **answer)
            result = read()["result"]
            assert result["isError"] and "structuredContent" not in result
        send(10, "tools/call", name="evaluate_claims")
        assert read()["result"] == original
        send(11, "tools/call", name="draft_claim", arguments={"id": "unknown"})
        assert read()["result"]["isError"]


def test_cancel_pending_form_leaves_service_available(tmp_path, comparison):
    with channel(tmp_path, *comparison) as (send, read):
        send(1, "initialize", protocolVersion="2025-06-18", capabilities={"elicitation": {}})
        assert read()["id"] == 1
        send(2, "tools/call", **DRAFT)
        prompt = read()
        assert prompt["method"] == "elicitation/create" and "mode" not in prompt["params"]
        send(None, "notifications/cancelled", requestId=2)
        cancelled = read()
        assert cancelled["method"] == "notifications/cancelled" and cancelled["params"]["requestId"] == prompt["id"]
        send(prompt["id"], **YES)
        send(3, "ping")
        assert read()["id"] == 3


def test_timeout_never_returns_a_confirmed_draft(monkeypatch):
    from types import SimpleNamespace
    sent = []
    forms = ReviewForms(sent.append)
    forms.negotiate("2025-11-25", {"elicitation": {"url": {}}})
    assert forms.version is None
    forms.negotiate("2025-11-25", {"elicitation": {}})
    monkeypatch.setattr(forms, "timeout", .01)
    out = forms.review({"structuredContent": {"id": KEY, "premise": 1, "condition": {}, "proposed_sha256": "abc"}},
                       SimpleNamespace(rules={KEY: {"all": [{}]}}))
    assert out["isError"] and "review_timeout" in str(out) and not forms.pending
    assert sent[-1]["params"]["requestId"] == sent[0]["id"]


def test_classic_catalog_hides_and_refuses_optional_tools(tmp_path):
    for options in (["--classic"], ["--full-catalog"]):
        with channel(tmp_path, *options) as (send, read):
            send(0, "initialize", protocolVersion="2025-11-25")
            read()
            send(1, "tools/list")
            page = read()["result"]
            tools = page["tools"]
            if "--full-catalog" in options:
                send(2, "tools/list", cursor=page["nextCursor"])
                tools.extend(read()["result"]["tools"])
                assert len(tools) == 29
                assert len([t for t in tools if "execution" in t]) == 14
                send(5, "tools/call", name="rna_qc", arguments={}, task={})
                assert read()["error"]["code"] == -32601
                assert {"rna_qc", "spatial_qc", "literature_network"} <= {t["name"] for t in tools}
            else:
                assert len(tools) == 14 and "nextCursor" not in page
                for seq, name in enumerate(("rna_qc", "spatial_qc", "literature_network"), 5):
                    send(seq, "tools/call", name=name, arguments={})
                    assert read()["error"]["code"] == -32602
                send(4, "tools/list", cursor="spatial-v1")
                assert read()["error"]["code"] == -32602


def test_http_requires_an_operator_selected_public_workspace(monkeypatch, capsys):
    from biomount import brief_cli, server
    monkeypatch.setattr(server, "serve_stdio", lambda **kw: pytest.fail("HTTP requested, unexpected stdio"))
    for args in (["--http-port", "8765"], ["--http-config", "server.json"],
                 ["--http-config", "server.json", "--workspace", "sensitive-path"],
                 ["--http-config", "server.json", "--workspace", "sensitive-path", "--report-rules", "rules",
                  "--full-catalog"]):
        assert brief_cli.main(["serve", *args]) == 2
        assert "sensitive-path" not in capsys.readouterr().err
