"""MCP task retention, session isolation and worker races."""

from concurrent.futures import CancelledError, Future, ThreadPoolExecutor
from contextvars import ContextVar
from threading import Event, RLock

import pytest

from biomount import fetch, mcp_tasks
from biomount.server import RpcError


@pytest.fixture
def tasks():
    session = mcp_tasks.Tasks(lambda msg: None)
    try:
        yield session
    finally:
        session.close()


def create(session, fn, **task):
    return session.create({"task": task}, fn)["task"]["taskId"]


def assert_error(code, fn, *args):
    with pytest.raises(RpcError) as caught:
        fn(*args)
    assert caught.value.code == code
    return caught.value


def test_progress_and_terminal_status_follow_creation_and_preserve_context(monkeypatch):
    monkeypatch.setattr(mcp_tasks, "INTERVAL", .005)
    messages = []
    progress, done, running, finish = Event(), Event(), Event(), Event()
    scope = ContextVar("scope", default=None)
    created_by = Event()
    lock = RLock()

    def notify(message):
        messages.append(message)
        (progress if message["method"] == "notifications/progress" else done).set()

    def tool():
        assert scope.get() == "pinned"
        assert fetch.request_cancelled.get() is not created_by
        running.set()
        assert finish.wait(5)
        return {"structuredContent": {"ok": True}, "_meta": {"other": 1}}

    scope_token = scope.set("pinned")
    flag_token = fetch.request_cancelled.set(created_by)
    session = mcp_tasks.Tasks(notify, output_lock=lock)
    try:
        with lock:
            ack = session.create({"task": {}, "_meta": {"progressToken": 0}}, tool)
            assert running.wait(2)
            assert not progress.wait(.025)
            assert not messages
        fetch.request_cancelled.reset(flag_token)
        scope.reset(scope_token)
        created_by.set()
        key = ack["task"]["taskId"]
        related = {mcp_tasks.RELATED: {"taskId": key}}
        assert ack["task"]["status"] == "working"
        assert ack["task"]["createdAt"].endswith("Z")
        assert ack["task"]["ttl"] == mcp_tasks.DEFAULT_TTL
        assert ack["_meta"] == related
        assert progress.wait(2)
        with ThreadPoolExecutor(max_workers=1) as pool:
            waiting = pool.submit(session.handle, "tasks/result", {"taskId": key})
            assert not waiting.done()
            finish.set()
            result = waiting.result(timeout=2)
        assert done.wait(2)
        assert messages[-1]["method"] == "notifications/tasks/status"
        assert messages[-1]["params"]["status"] == "completed"
        assert messages[-1]["params"]["taskId"] == key
        for tick, message in enumerate(messages[:-1], start=1):
            assert message == {"jsonrpc": "2.0", "method": "notifications/progress",
                               "params": {"progressToken": 0, "progress": tick, "_meta": related}}
        assert result == {"structuredContent": {"ok": True}, "_meta": {**related, "other": 1}}
        result["structuredContent"].clear()
        assert session.handle("tasks/result", {"taskId": key})["structuredContent"]["ok"]
        assert_error(-32602, session.handle, "tasks/cancel", {"taskId": key})
    finally:
        finish.set()
        session.close()


def test_cancel_task_interrupts_waiter_without_cancelling_shared_fetch(tasks):
    started, stopped = Event(), Event()
    shared = Future()

    def tool():
        started.set()
        try:
            fetch.start_call(10).wait(shared)
        finally:
            stopped.set()
        return {}

    params = {"taskId": create(tasks, tool)}
    assert started.wait(2)
    with ThreadPoolExecutor(max_workers=1) as pool:
        wait = pool.submit(tasks.handle, "tasks/result", params)
        assert tasks.handle("tasks/cancel", params)["status"] == "cancelled"
        assert_error(-32000, wait.result, 2)
    assert stopped.wait(2)
    assert not shared.done()
    assert tasks.handle("tasks/get", params)["status"] == "cancelled"
    assert_error(-32602, tasks.handle, "tasks/cancel", params)


def test_cancelled_result_request_does_not_cancel_task(tasks):
    finish = Event()
    params = {"taskId": create(tasks, lambda: {"ok": finish.wait(5)})}
    cancelled = Event()

    def wait():
        fetch.request_cancelled.set(cancelled)
        return tasks.handle("tasks/result", params)

    with ThreadPoolExecutor(max_workers=1) as pool:
        waiter = pool.submit(wait)
        cancelled.set()
        with pytest.raises(CancelledError):
            waiter.result(2)
    assert tasks.handle("tasks/get", params)["status"] == "working"
    finish.set()
    assert tasks.handle("tasks/result", params)["ok"]


def test_task_isolation_and_expiry_without_polling(tasks):
    seen = Event()

    def slow():
        if fetch.request_cancelled.get().wait(3):
            seen.set()
        return {"secret": True}

    key = create(tasks, slow, ttl=200)
    with_invalid_meta = {"taskId": key, "_meta": {mcp_tasks.RELATED: {"taskId": "other"}}}
    other = mcp_tasks.Tasks(lambda msg: None)
    try:
        for method in ("tasks/get", "tasks/cancel", "tasks/result"):
            assert_error(-32602, other.handle, method, {"taskId": key})
        assert other.handle("tasks/list", {})["tasks"] == []
        assert tasks.handle("tasks/list", {})["tasks"] == [tasks.handle("tasks/get", with_invalid_meta)]
        assert seen.wait(2)
        assert tasks.handle("tasks/list", {}) == {"tasks": []}
        assert_error(-32602, tasks.handle, "tasks/result", {"taskId": key})
    finally:
        other.close()


def test_protocol_error_tool_error_and_oversized_response_are_distinct(tasks, monkeypatch):
    def rpc_error():
        raise RpcError(-32602, "bad argument", {"field": "gene"})

    key = create(tasks, rpc_error)
    error = assert_error(-32602, tasks.handle, "tasks/result", {"taskId": key})
    assert str(error) == "bad argument" and error.data == {"field": "gene"}
    assert tasks.handle("tasks/get", {"taskId": key})["status"] == "failed"
    key = create(tasks, lambda: {"isError": True, "content": []})
    assert tasks.handle("tasks/result", {"taskId": key})["isError"]
    assert tasks.handle("tasks/get", {"taskId": key})["status"] == "failed"
    monkeypatch.setattr(mcp_tasks, "MAX_RESULT", 100)
    key = create(tasks, lambda: {"text": "a" * 200})
    error = assert_error(-32603, tasks.handle, "tasks/result", {"taskId": key})
    assert "too large" in str(error)
    key = create(tasks, lambda: {}["secret"])
    error = assert_error(-32603, tasks.handle, "tasks/result", {"taskId": key})
    assert "secret" not in str(error)


def test_malformed_and_oversized_requests_are_rejected_before_execution(tasks, monkeypatch):
    calls = []
    for value in (None, [], True, {"unknown": 1}, {"ttl": 0}, {"ttl": 1.5}, {"ttl": True}, {"ttl": -1}):
        assert_error(-32602, tasks.create, {"task": value}, lambda: calls.append(1))
    for meta in (None, [], {"progressToken": False}, {"progressToken": []}, {"progressToken": 2**53}):
        assert_error(-32602, tasks.create, {"task": {}, "_meta": meta}, lambda: calls.append(1))
    for key in ("missing", {}, None, [], True):
        assert_error(-32602, tasks.handle, "tasks/get", {"taskId": key})
    assert_error(-32602, tasks.handle, "tasks/list", {"cursor": "missing"})
    monkeypatch.setattr(mcp_tasks, "MAX_REQUEST", 40)
    assert_error(-32602, tasks.create, {"task": {}, "arguments": "a" * 50}, lambda: calls.append(1))
    assert tasks.handle("tasks/list", {}) == {"tasks": []}
    assert not calls


def test_capacity_counts_cancelled_workers_and_retained_results(tasks, monkeypatch):
    monkeypatch.setattr(mcp_tasks, "MAX_RUNNING", 1)
    monkeypatch.setattr(mcp_tasks, "MAX_RETAINED", 2)
    running, finish = Event(), Event()

    def ignores_cancel():
        running.set()
        finish.wait(4)
        return {"late": True}

    key = create(tasks, ignores_cancel, ttl=10**9)
    assert tasks.handle("tasks/get", {"taskId": key})["ttl"] == mcp_tasks.MAX_TTL
    assert running.wait(2)
    tasks.handle("tasks/cancel", {"taskId": key})
    assert_error(-32001, create, tasks, dict)
    finish.set()
    with tasks.changed:
        assert tasks.changed.wait_for(lambda: tasks.running == 0, timeout=2)
    assert tasks.handle("tasks/get", {"taskId": key})["status"] == "cancelled"
    next_id = create(tasks, dict)
    tasks.handle("tasks/result", {"taskId": next_id})
    assert_error(-32001, create, tasks, dict)
    assert len(tasks.handle("tasks/list", {})["tasks"]) == 2

def test_sdk_null_ttl_uses_server_default_and_close_interrupts_workers(tasks):
    running, stopped = Event(), Event()

    def tool():
        running.set()
        if fetch.request_cancelled.get().wait(3):
            stopped.set()
        return {}

    key = create(tasks, tool, ttl=None)
    assert tasks.handle("tasks/get", {"taskId": key})["ttl"] == mcp_tasks.DEFAULT_TTL
    assert running.wait(2)
    tasks.close()
    assert stopped.is_set()
    assert_error(-32602, tasks.handle, "tasks/get", {"taskId": key})
    assert_error(-32001, create, tasks, dict)
