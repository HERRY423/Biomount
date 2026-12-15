"""Bounded stdio MCP gateway for trusted local peers in separate network namespaces."""

import io
import json
import math
import os
import queue
import re
import subprocess
import sys
import tempfile
import threading
import time
from contextlib import suppress
from dataclasses import dataclass
from itertools import count

from . import ledger, policy
from .fetch import Request

LISTS = {
    "tools/list": ("tools", "name"),
    "resources/list": ("resources", "uri"),
    "resources/templates/list": ("resourceTemplates", None),
    "prompts/list": ("prompts", None),
}
VERSIONS = {"2024-11-05", "2025-03-26", "2025-06-18", "2025-11-25", "2026-07-28"}


MAX_FRAME = 8 * 1024 * 1024
MAX_PENDING = 32
CHANGES = {"notifications/" + name + "/list_changed": name for name in ("tools", "resources")}


@dataclass
class Pending:
    client_id: object
    method: str
    token: object
    generation: int
    deadline: float


def _error(ident, code, message):
    return {"jsonrpc": "2.0", "id": ident, "error": {"code": code, "message": message}}


def _identifier(value):
    return type(value) in (int, str)


def _finite(value):
    return type(value) is int or (type(value) is float and math.isfinite(value))


class Gateway:
    def __init__(self, name, mode, lookups=None):
        self.lookups = lookups
        self.name = name
        self.mode = policy.mode_name(mode)
        self.advertised = {"tools": set(), "resources": set()}
        self.cursors = {}
        self.ids = count(1)
        self.pending = {}
        self.generation = dict.fromkeys(LISTS, 0)

    def prepare(self, method, params):
        return self._prepare(method, params)[0]

    def _prepare(self, method, params):
        if (
            self.lookups
            and method == "tools/call"
            and isinstance(params, dict)
            and params.get("name") in ("get", "search")
        ):
            name = params["name"]
            if name in self.advertised["tools"] and params.keys() <= {"name", "arguments", "_meta"}:
                args = params.get("arguments")
                route = self.lookups.route(name, args)
                if route:
                    return {"name": name, "arguments": dict(args)}, route
            return None, None
        return self._local(method, params), None

    def _local(self, method, params):
        """Rebuild wire parameters. Client metadata, identifiers and callbacks never cross the boundary."""
        if params is None:
            params = {}
        if not isinstance(params, dict):
            return None
        # SDKs attach protocol metadata to discovery requests. Never pass it to the peer.
        params = {key: value for key, value in params.items() if key != "_meta"}
        if method == "initialize":
            version = params.get("protocolVersion")
            if not isinstance(version, str) or version not in VERSIONS:
                return None
            return {
                "protocolVersion": version,
                "capabilities": {},
                "clientInfo": {"name": "Biomount", "version": "1"},
            }
        if method in ("notifications/initialized", "ping") and not params:
            return {}
        if method in LISTS:
            if not params or params == {"cursor": None}:
                return {}
            if (
                set(params) == {"cursor"}
                and isinstance(params["cursor"], str)
                and params["cursor"] in self.cursors.get(method, ())
            ):
                return {"cursor": params["cursor"]}
        if method == "resources/read" and set(params) == {"uri"}:
            if isinstance(params["uri"], str) and params["uri"] in self.advertised["resources"]:
                return {"uri": params["uri"]}
        if method == "tools/call" and set(params) <= {"name", "arguments"}:
            name = params.get("name")
            if isinstance(name, str) and name in self.advertised["tools"] and params.get("arguments", {}) == {}:
                return {"name": name, "arguments": {}}
        return None

    def admit(self, method, params, clean, *, route=None):
        input_class = "S0" if route and clean else policy.peer_input_class(params, recognized=clean is not None)
        is_allowed = clean is not None and input_class == "S0"
        known = (
            *LISTS,
            "ping",
            "initialize",
            "notifications/cancelled",
            "notifications/initialized",
            "resources/read",
            "tools/call",
        )
        label = method if method in known else "unknown"
        if method == "tools/call" and isinstance(params, dict):
            name = params.get("name")
            if (
                isinstance(name, str)
                and name in self.advertised["tools"]
                and re.fullmatch(r"[A-Za-z0-9_.-]{1,128}", name)
            ):
                label += "/" + name
        raw = json.dumps(
            [method, clean if is_allowed else params], separators=(",", ":"), ensure_ascii=True
        ).encode()
        args = params.get("arguments") if isinstance(params, dict) else None
        inputs = tuple(
            args[key]
            for key in ("variant", "coordinate", "sample_id")
            if isinstance(args, dict) and isinstance(args.get(key), str)
        )
        if route and is_allowed:
            inputs = route.request.audit_inputs
        request = Request(
            "stdio://" + self.name, "MCP stdio peer", body=raw, input_class=input_class, audit_inputs=inputs
        )
        ledger.record(request, "peer/" + label, self.mode, is_allowed)
        return is_allowed

    def observe(self, method, result):
        if method == "initialize":
            # Only expose capabilities that the gateway actually mediates.
            caps = result.get("capabilities", {})
            caps = caps if isinstance(caps, dict) else {}
            result["capabilities"] = {
                key: {"listChanged": True} if caps[key].get("listChanged") is True else {}
                for key in self.advertised
                if isinstance(caps.get(key), dict)
            }
        if method == "tools/list" and self.lookups:
            rows = result.get("tools")
            result["tools"] = list(self.lookups.tools(rows)) if isinstance(rows, list) else []
        if method in LISTS:
            key, field = LISTS[method]
            if field and isinstance(result.get(key), list):
                self.advertised[key].update(
                    row[field]
                    for row in result.get(key, [])
                    if isinstance(row, dict) and isinstance(row.get(field), str) and len(row[field]) <= 8192
                )
            cursor = result.get("nextCursor")
            if isinstance(cursor, str) and len(cursor) <= 8192:
                self.cursors.setdefault(method, set()).add(cursor)

    def submit(self, message, send, timeout):
        """Only this event loop owns discovery and pending state."""
        if not isinstance(message, dict) or not isinstance(message.get("method"), str):
            return _error(None, -32600, "Invalid request")
        method = message["method"]
        params = message.get("params", {})
        notification = "id" not in message
        ident = message.get("id")
        if not notification and (
            not _identifier(ident) or any(p.client_id == ident for p in self.pending.values())
        ):
            return _error(None, -32600, "Invalid or duplicate request id")
        if notification and method == "notifications/cancelled" and isinstance(params, dict):
            target = params.get("requestId")
            for wire_id, pending in self.pending.items():
                if _identifier(target) and target == pending.client_id and pending.method != "initialize":
                    self.admit(method, params, {"requestId": wire_id})
                    self.finish(wire_id)
                    send(_cancel(wire_id))
                    return
        if not notification and len(self.pending) >= MAX_PENDING:
            return _error(ident, -32001, "Too many pending peer requests")
        clean, route = None, None
        if notification == (method == "notifications/initialized"):
            clean, route = self._prepare(method, params)
        if not self.admit(method, params, clean, route=route):
            if not notification:
                return _error(ident, -32003, "BIOMOUNT_POLICY_DENIED: input is outside the stdio peer contract")
            return
        outgoing = {"jsonrpc": "2.0", "method": method, "params": clean}
        if not notification:
            wire_id = outgoing["id"] = next(self.ids)
            meta = params.get("_meta") if isinstance(params, dict) else None
            token = meta.get("progressToken") if isinstance(meta, dict) else None
            if _identifier(token):
                clean["_meta"] = {"progressToken": wire_id}
            self.pending[wire_id] = Pending(
                ident, method, token, self.generation.get(method, 0), time.monotonic() + timeout
            )
            if route:
                self.lookups.grant(wire_id, route)
        send(outgoing)

    def finish(self, wire_id):
        if self.lookups:
            self.lookups.revoke(wire_id)
        return self.pending.pop(wire_id)

    def receive(self, answer, send):
        if not isinstance(answer, dict) or answer.get("jsonrpc", "2.0") != "2.0":
            return
        wire_id = answer.get("id")
        if "method" in answer:
            if "id" in answer:
                if _identifier(wire_id):
                    send(_error(wire_id, -32601, "Client callbacks disabled"))
                return
            method = answer["method"]
            if not isinstance(method, str):
                return
            if method in CHANGES:
                key = CHANGES[method]
                self.advertised[key].clear()
                for name in LISTS:
                    if name.startswith(key + "/"):
                        self.generation[name] += 1
                        self.cursors.pop(name, None)
                return {"jsonrpc": "2.0", "method": method}
            params = answer.get("params")
            if method == "notifications/progress" and isinstance(params, dict):
                token = params.get("progressToken")
                pending = self.pending.get(token) if type(token) is int else None
                if pending and _identifier(pending.token) and _finite(params.get("progress")):
                    clean = {"progressToken": pending.token, "progress": params["progress"]}
                    if _finite(params.get("total")):
                        clean["total"] = params["total"]
                    return {"jsonrpc": "2.0", "method": method, "params": clean}
            return
        if type(wire_id) is not int or wire_id not in self.pending:
            return
        if ("result" in answer) == ("error" in answer):
            return
        pending = self.finish(wire_id)
        reply = {"jsonrpc": "2.0", "id": pending.client_id}
        if isinstance(answer.get("error"), dict):
            reply["error"] = answer["error"]
        elif isinstance(answer.get("result"), dict):
            if pending.generation != self.generation.get(pending.method, 0):
                return _error(pending.client_id, -32002, "Peer listing changed, retry discovery")
            reply["result"] = answer["result"]
            self.observe(pending.method, reply["result"])
        else:
            return _error(pending.client_id, -32603, "Invalid peer response")
        return reply

    def exchange(self, message, child):
        """Single-call interface for synchronous clients. The stdio server uses serve()."""

        def send(obj):
            _write(child.stdin, obj)

        response = self.submit(message, send, 60)
        if response is not None or not self.pending:
            return response
        for line in child.stdout:
            reply = self.receive(_parse(line), send)
            if reply and "id" in reply:
                return reply
        raise EOFError("stdio peer closed")


def _cancel(wire_id):
    return {"jsonrpc": "2.0", "method": "notifications/cancelled", "params": {"requestId": wire_id}}


def _write(stream, obj):
    stream.write(json.dumps(obj, separators=(",", ":"), ensure_ascii=True, allow_nan=False) + "\n")
    stream.flush()


def _invalid(_):
    raise ValueError("nonfinite number")


def _float(value):
    number = float(value)
    return number if math.isfinite(number) else _invalid(value)


def _parse(line):
    try:
        value = json.loads(line, parse_constant=_invalid, parse_float=_float)
        # Escaped, unpaired surrogates must not reach audit inputs or the peer.
        if (b"\\u" if isinstance(line, bytes) else "\\u") in line:
            json.dumps(value, ensure_ascii=False).encode("utf-8")
        return value
    except (ValueError, RecursionError):
        return None


def _read(stream, events, source):
    try:
        while line := stream.readline(MAX_FRAME + 1):
            if len(line) > MAX_FRAME:
                while line and not line.endswith(b"\n"):
                    line = stream.readline(MAX_FRAME + 1)
                events.put((source, None))
                continue
            events.put((source, _parse(line)))
    except (OSError, ValueError):
        pass
    finally:
        events.put((source + "_eof", None))


def _send(stream, outgoing, events):
    try:
        while (obj := outgoing.get()) is not None:
            stream.write((json.dumps(obj, separators=(",", ":"), ensure_ascii=True) + "\n").encode())
            stream.flush()
    except (OSError, ValueError):
        events.put(("peer_eof", None))


def serve(gateway, child, incoming, output, *, timeout=60):
    """A bounded duplex pump. A slow pipe never blocks the pending request timer."""
    events = queue.Queue(maxsize=16)
    outgoing = queue.Queue(maxsize=MAX_PENDING * 2)

    def send(message):
        try:
            outgoing.put_nowait(message)
        except queue.Full:
            raise BrokenPipeError("peer is not reading") from None

    for args in ((incoming, events, "client"), (child.stdout, events, "peer")):
        threading.Thread(target=_read, args=args, daemon=True).start()
    threading.Thread(target=_send, args=(child.stdin, outgoing, events), daemon=True).start()
    reading = True
    try:
        while reading or gateway.pending:
            now = time.monotonic()
            for wire_id, item in list(gateway.pending.items()):
                if item.deadline <= now:
                    gateway.finish(wire_id)
                    _write(output, _error(item.client_id, -32001, "Peer request timed out"))
                    send(_cancel(wire_id))
            if not reading and not gateway.pending:
                break
            deadline = min((p.deadline for p in gateway.pending.values()), default=None)
            try:
                source, obj = events.get(timeout=max(0, deadline - now) if deadline else None)
            except queue.Empty:
                continue
            if source == "client_eof":
                reading = False
                continue
            if source == "peer_eof":
                raise EOFError("stdio peer closed")
            if source == "peer":
                reply = gateway.receive(obj, send)
            elif obj is None:
                reply = _error(None, -32700, "Invalid JSON")
            else:
                reply = gateway.submit(obj, send, timeout)
            if reply is not None:
                _write(output, reply)
    finally:
        with suppress(queue.Full):
            outgoing.put_nowait(None)
        for wire_id in list(gateway.pending):
            pending = gateway.finish(wire_id)
            _write(output, _error(pending.client_id, -32000, "Peer disconnected"))


def main(argv):
    from . import peer_public

    mode, name, *args = argv
    lookups = None
    if args[0] == "--biomcp-public":
        from .projects import Project

        _, path, expected, *args = args
        project = Project.load(path)
        if peer_public.fingerprint(project) != expected or args[1:] != ["biomcp", "serve"]:
            raise ValueError("BioMCP project or command changed before launch")
        lookups = peer_public.Lookups(mode, project)
    unshare, *command = args
    gateway = Gateway(name, mode, lookups)
    # No inherited project, credentials, agent sockets or proxy settings in the child.
    with (
        tempfile.TemporaryDirectory(prefix="biomount-peer-") as home,
        peer_public.launch(unshare, command, lookups) as (cmd, handles),
    ):
        env = {"HOME": home, "PATH": os.environ.get("PATH", os.defpath), "LANG": "C.UTF-8", "TMPDIR": home}
        child = subprocess.Popen(
            cmd, cwd=home, env=env, pass_fds=handles[:1], stdin=subprocess.PIPE, stdout=subprocess.PIPE
        )
        try:
            # A dedicated descriptor avoids holding the interpreter's buffered stdin
            # lock if the peer exits while the client is still connected.
            try:
                incoming = os.fdopen(os.dup(sys.stdin.fileno()), "rb")
            except io.UnsupportedOperation:
                incoming = io.BytesIO(sys.stdin.read().encode())
            with peer_public.broker(handles, lookups):
                serve(gateway, child, incoming, sys.stdout)
        except (EOFError, BrokenPipeError):
            print(
                f"biomount: stdio peer {name} disconnected. Check its executable and dependencies "
                "inside the network namespace",
                file=sys.stderr,
            )
            return 1
        except (OSError, ValueError):
            print(f"biomount: cannot safely broker or audit stdio peer {name}. Session closed.", file=sys.stderr)
            return 1
        finally:
            if child.poll() is None:
                child.terminate()
            try:
                child.wait(timeout=3)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()
            with suppress(BrokenPipeError):
                child.stdin.close()
            child.stdout.close()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
