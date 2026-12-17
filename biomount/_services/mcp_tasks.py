"""Bounded MCP 2025-11-25 tasks owned by one trusted stdio connection."""

from __future__ import annotations

import json
import secrets
import threading
from concurrent.futures import CancelledError, ThreadPoolExecutor
from contextvars import copy_context
from dataclasses import dataclass, field
from datetime import datetime, timezone
from time import monotonic

from .fetch import request_cancelled

CAPABILITIES = {"list": {}, "cancel": {}, "requests": {"tools": {"call": {}}}}
RELATED = "io.modelcontextprotocol/related-task"
MAX_RUNNING = 4
MAX_RETAINED = 32
MAX_REQUEST = 1024 * 1024
MAX_RESULT = 2 * 1024 * 1024
DEFAULT_TTL = 60_000
MAX_TTL = 300_000
INTERVAL = 1.0


def _utc():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds").replace("+00:00", "Z")


def _encode(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


@dataclass
class _Task:
    info: dict
    expires: float
    token: str | int | None
    due: float
    flag: threading.Event = field(default_factory=threading.Event)
    ticks: int = 0
    result: bytes | None = None
    error: bytes | None = None


class Tasks:
    """Hold the transport's RLock across create() and the creation response.

    Execution uses a separate pool so tasks/result waiters cannot occupy the
    threads needed to complete their own requests. No task outlives its session.
    """

    def __init__(self, send, *, output_lock=None):
        self.send = send
        self.output_lock = output_lock or threading.RLock()
        self.changed = threading.Condition()
        self.records = {}
        self.pool = ThreadPoolExecutor(max_workers=MAX_RUNNING, thread_name_prefix="biomount-task")
        self.running = 0
        self.timer = None
        self.closed = False

    def create(self, params, run):
        from .server import RpcError
        task = params.get("task") if isinstance(params, dict) else None
        if not isinstance(task, dict) or task.keys() - {"ttl"}:
            raise RpcError(-32602, "expected a task object with optional ttl")
        # Some SDKs serialize an unset optional duration as null. Always
        # communicate the actual bounded lifetime in creation and status replies.
        ttl = DEFAULT_TTL if task.get("ttl") is None else task["ttl"]
        if type(ttl) is not int or ttl <= 0:
            raise RpcError(-32602, "task ttl must be a positive integer in milliseconds")
        ttl = min(ttl, MAX_TTL)
        meta = params.get("_meta", {})
        if not isinstance(meta, dict):
            raise RpcError(-32602, "expected a metadata object")
        token = meta.get("progressToken")
        if "progressToken" in meta and not (
                (type(token) is int and abs(token) < 2**53) or
                (isinstance(token, str) and 0 < len(token) <= 256 and token.isprintable())):
            raise RpcError(-32602, "invalid progress token")
        try:
            if len(_encode(params)) > MAX_REQUEST:
                raise RpcError(-32602, "task request too large")
        except (ValueError, TypeError, RecursionError):
            raise RpcError(-32602, "invalid task request") from None

        with self.changed:
            now = monotonic()
            self._expire(now)
            if self.closed or self.running >= MAX_RUNNING or len(self.records) >= MAX_RETAINED:
                raise RpcError(-32001, "task capacity reached")
            key, created = secrets.token_urlsafe(24), _utc()
            info = {"taskId": key, "status": "working", "ttl": ttl, "pollInterval": int(INTERVAL * 1000),
                    "createdAt": created, "lastUpdatedAt": created}
            record = _Task(info, now + ttl / 1000, token, now + INTERVAL)
            self.records[key] = record
            self.running += 1
            if self.timer is None:
                self.timer = threading.Thread(target=self._tick, name="biomount-task-clock", daemon=True)
                self.timer.start()
            self.pool.submit(copy_context().run, self._execute, key, record, run)
            self.changed.notify_all()
            return {"task": dict(info), "_meta": {RELATED: {"taskId": key}}}

    def _expire(self, now):
        for key, item in list(self.records.items()):
            if now >= item.expires:
                item.flag.set()
                item.result = item.error = None
                del self.records[key]
                self.changed.notify_all()

    def _tick(self):
        # One clock for expiration and progress, including tasks nobody polls.
        while True:
            with self.changed:
                if self.closed:
                    return
                now = monotonic()
                self._expire(now)
                ready = []
                deadlines = []
                for key, item in self.records.items():
                    deadlines.append(item.expires)
                    if item.token is not None and item.info["status"] == "working":
                        if now >= item.due:
                            item.due = now + INTERVAL
                            item.ticks += 1
                            ready.append((key, item))
                        deadlines.append(item.due)
                if not ready:
                    self.changed.wait(min(deadlines) - now if deadlines else None)
                    continue
            for key, item in ready:
                with self.output_lock:
                    with self.changed:
                        if self.closed or item.info["status"] != "working" or item.expires <= monotonic():
                            continue
                    self._notify("notifications/progress", {"progressToken": item.token,
                                 "progress": item.ticks, "_meta": {RELATED: {"taskId": key}}})

    def _notify(self, method, params):
        try:
            self.send({"jsonrpc": "2.0", "method": method, "params": params})
        except (OSError, ValueError):
            pass  # Reader disconnected. Shutdown will also discard retained results.

    @staticmethod
    def _run(key, run):
        from .server import RpcError
        result = error = None
        failed = True
        try:
            value = run()
        except RpcError as exc:
            # Preserve the original protocol error without retaining its traceback.
            error = _encode([exc.code, str(exc), exc.data])
        else:
            failed = bool(value.get("isError"))
            result = _encode({**value, "_meta": {**value.get("_meta", {}), RELATED: {"taskId": key}}})
        if len(error or result) > MAX_RESULT:
            return True, None, _encode([-32603, "task result too large", None])
        return failed, result, error

    def _execute(self, key, item, run):
        # copy_context preserves mount and egress policy, but the short-lived
        # creation request must not control the lifetime of the new task.
        request_cancelled.set(item.flag)
        failed, result, error = True, None, _encode([-32603, "task execution interrupted", None])
        try:
            if not item.flag.is_set():
                failed, result, error = self._run(key, run)
        except Exception:
            pass  # Never store unexpected exception text or upstream credentials.
        finally:
            with self.output_lock:
                with self.changed:
                    self.running -= 1
                    self._expire(monotonic())
                    publish = not self.closed and not item.flag.is_set()
                    if publish:
                        item.result, item.error = result, error
                        item.info.update(status="failed" if failed else "completed", lastUpdatedAt=_utc())
                        if failed:
                            item.info["statusMessage"] = "Retrieve tasks/result for details"
                    self.changed.notify_all()
                if publish:
                    self._notify("notifications/tasks/status", dict(item.info))

    def handle(self, method, params):
        from .server import RpcError
        if method not in ("tasks/get", "tasks/list", "tasks/result", "tasks/cancel"):
            raise RpcError(-32601, "unknown task method")
        if not isinstance(params, dict):
            raise RpcError(-32602, "expected task parameters")
        key = params.get("taskId")
        flag = request_cancelled.get()
        with self.changed:
            while True:
                self._expire(monotonic())
                if method == "tasks/list":
                    # Retention bounds a single page, no continuation is issued.
                    if "cursor" in params:
                        raise RpcError(-32602, "invalid task cursor")
                    return {"tasks": [dict(t.info) for t in self.records.values()]}
                item = self.records.get(key) if isinstance(key, str) else None
                if item is None:
                    raise RpcError(-32602, "unknown or expired task")
                if method == "tasks/get":
                    return dict(item.info)
                if method == "tasks/cancel":
                    if item.info["status"] != "working":
                        raise RpcError(-32602, "task already terminal")
                    item.flag.set()
                    item.info.update(status="cancelled", lastUpdatedAt=_utc())
                    self.changed.notify_all()
                    break
                if flag is not None and flag.is_set():
                    raise CancelledError()
                if item.info["status"] == "cancelled":
                    raise RpcError(-32000, "task cancelled")
                if item.error:
                    raise RpcError(*json.loads(item.error))
                if item.result:
                    payload = item.result
                    break
                left = item.expires - monotonic()
                self.changed.wait(min(.05, left) if flag is not None else left)
        if method == "tasks/cancel":
            with self.output_lock:
                self._notify("notifications/tasks/status", dict(item.info))
            return dict(item.info)
        return json.loads(payload)

    def close(self):
        with self.changed:
            self.closed = True
            for item in self.records.values():
                item.flag.set()
            self.records.clear()
            self.changed.notify_all()
        self.pool.shutdown(wait=True)
        if self.timer:
            self.timer.join()
