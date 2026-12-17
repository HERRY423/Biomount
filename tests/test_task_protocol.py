"""Exercise MCP task negotiation over actual newline-delimited JSON-RPC."""

import json
import os
from pathlib import Path
import subprocess
import sys
import threading

import pytest

ROOT = Path(__file__).resolve().parents[1]
CALL = {"name": "gnomad_variant", "arguments": {"variant": "rs334"}}
RELATED = "io.modelcontextprotocol/related-task"
SCRIPT = """
import os, time
from pathlib import Path
from biomount import fetch, server
from biomount.local import vep

root = Path(os.environ["BIOMOUNT_CACHE_DIR"])

def delayed(req):
    assert req.source == "gnomAD GraphQL"
    with (root / "requests").open("a") as f:
        f.write("request\\n")
    end = time.monotonic() + 12
    while not (root / "ready").exists():
        assert time.monotonic() < end
        time.sleep(.01)
    return b'{"data":{"variant":null}}'

fetch._http = delayed
vep.prewarm = lambda assemblies: None
server.serve_stdio()
"""


@pytest.fixture
def wire(tmp_path):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_CACHE_DIR=str(tmp_path), BIOMOUNT_DATA_DIR=str(tmp_path / "empty"),
               BIOMOUNT_WORKERS="4", BIOMOUNT_DEADLINE="0.04")
    with subprocess.Popen([sys.executable, "-c", SCRIPT], cwd=ROOT, env=env,
                          text=True, encoding="utf-8", stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE) as child:
        timer = threading.Timer(20, child.kill)
        timer.start()

        def send(seq, method, **params):
            request = {"jsonrpc": "2.0", "method": method, "params": params}
            if seq is not None:
                request["id"] = seq
            child.stdin.write(json.dumps(request) + "\n")
            child.stdin.flush()

        def read():
            raw = child.stdout.readline()
            assert raw, child.stderr.read()
            return json.loads(raw)

        try:
            yield send, read
        finally:
            (tmp_path / "ready").touch()
            child.stdin.close()
            child.wait()
            timer.cancel()
            assert child.returncode == 0, child.stderr.read()


def initialize(wire, version="2025-11-25"):
    send, read = wire
    send(0, "initialize", protocolVersion=version, clientInfo={"name": "test", "version": "1"}, capabilities={})
    result = read()["result"]
    assert result["protocolVersion"] == version
    send(None, "notifications/initialized")
    send(1, "tools/list")
    tools = read()["result"]["tools"]
    offered = {tool["name"] for tool in tools
               if tool.get("execution", {}).get("taskSupport") == "optional"}
    if version == "2025-11-25":
        assert result["capabilities"]["tasks"] == {"requests": {"tools": {"call": {}}}, "list": {}, "cancel": {}}
        assert len(offered) == 14 and offered == {t["name"] for t in tools}
        assert {"gene_lookup", "gnomad_variant", "clinvar_search"} <= offered
    else:
        assert not offered and "tasks" not in result["capabilities"]


def test_stdio_pending_legacy_and_task_completion_share_one_upstream_request(wire, tmp_path):
    send, read = wire
    initialize(wire)
    send(2, "tools/call", **CALL)
    assert read()["result"]["_meta"]["biomount/status"] == "pending"

    send(3, "tools/call", **CALL, task={}, _meta={"progressToken": "query"})
    ack = read()
    assert ack["id"] == 3
    task = ack["result"]["task"]
    assert task["status"] == "working"
    params = {"taskId": task["taskId"]}
    send(4, "tasks/result", **params)
    # Progress comes after the original call's deadline and before the result.
    progress = read()
    assert progress["method"] == "notifications/progress"
    assert progress["params"]["progressToken"] == "query"
    assert progress["params"]["_meta"][RELATED] == params
    send(5, "tasks/get", **params)
    assert read()["result"]["status"] == "working"
    (tmp_path / "ready").touch()
    status = read()
    while status.get("method") == "notifications/progress":
        status = read()
    assert status["method"] == "notifications/tasks/status"
    assert status["params"]["status"] == "completed" and status["params"]["taskId"] == task["taskId"]
    reply = read()
    assert reply["id"] == 4
    assert reply["result"]["structuredContent"]["found"] is False
    assert reply["result"]["_meta"][RELATED] == params
    assert (tmp_path / "requests").read_text().splitlines() == ["request"]
    send(6, "tasks/list")
    assert read()["result"]["tasks"] == [status["params"]]


def test_stdio_cancel_during_saturated_result_waits_keeps_dispatch_available(wire):
    send, read = wire
    initialize(wire)
    send(2, "tools/call", **CALL, task={"ttl": None})
    params = {"taskId": read()["result"]["task"]["taskId"]}
    for seq in range(3, 6):
        send(seq, "tasks/result", **params)
    send(6, "ping")
    assert read()["id"] == 6
    send(7, "tasks/cancel", **params)
    replies = [read() for _ in range(5)]
    rows = {r["id"]: r for r in replies if "id" in r}
    assert rows[7]["result"]["status"] == "cancelled"
    assert all(rows[i]["error"]["code"] == -32000 for i in range(3, 6))
    assert [r["params"]["status"] for r in replies if "method" in r] == ["cancelled"]
    send(8, "tasks/cancel", **params)
    assert read()["error"]["code"] == -32602


def test_stdio_task_eligibility_and_error_status(wire):
    send, read = wire
    initialize(wire)
    send(2, "tools/call", name="unknown", arguments={}, task={})
    assert read()["error"]["code"] == -32602
    send(3, "tools/call", **CALL, task={"ttl": True})
    assert read()["error"]["code"] == -32602
    send(4, "tools/call", name="gnomad_variant", arguments=[], task={})
    assert read()["error"]["code"] == -32602
    send(5, "tools/call", name="gnomad_variant", arguments={}, task={})
    ack = read()
    assert ack["id"] == 5 and ack["result"]["task"]["status"] == "working"
    status = read()
    assert status["method"] == "notifications/tasks/status" and status["params"]["status"] == "failed"
    send(6, "tasks/result", taskId=ack["result"]["task"]["taskId"])
    assert read()["result"]["isError"]


def test_legacy_client_cannot_use_task_methods_and_keeps_normal_call_behavior(wire):
    send, read = wire
    initialize(wire, "2025-06-18")
    send(2, "tasks/list")
    assert read()["error"]["code"] == -32601
    send(3, "tools/call", **CALL, task={})
    assert read()["result"]["_meta"]["biomount/status"] == "pending"
