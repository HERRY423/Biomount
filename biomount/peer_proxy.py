"""A stdio MCP gateway for trusted, local, network-isolated peers."""

import json
import os
import re
import subprocess
import sys
import tempfile
from contextlib import suppress
from itertools import count

from . import ledger, policy
from .fetch import Request

LISTS = {"tools/list": ("tools", "name"), "resources/list": ("resources", "uri"),
         "resources/templates/list": ("resourceTemplates", None), "prompts/list": ("prompts", None)}
VERSIONS = {"2024-11-05", "2025-03-26", "2025-06-18", "2025-11-25", "2026-07-28"}


class Gateway:
    def __init__(self, name, mode):
        self.name = name
        self.mode = policy.mode_name(mode)
        self.advertised = {"tools": set(), "resources": set()}
        self.cursors = {}
        self.ids = count(1)

    def prepare(self, method, params):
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
            return {"protocolVersion": version, "capabilities": {},
                    "clientInfo": {"name": "Biomount", "version": "1"}}
        if method in ("notifications/initialized", "ping") and not params:
            return {}
        if method in LISTS:
            if not params or params == {"cursor": None}:
                return {}
            if set(params) == {"cursor"} and isinstance(params["cursor"], str) and params["cursor"] in self.cursors.get(method, ()):
                return {"cursor": params["cursor"]}
        if method == "resources/read" and set(params) == {"uri"}:
            if isinstance(params["uri"], str) and params["uri"] in self.advertised["resources"]:
                return {"uri": params["uri"]}
        if method == "tools/call" and set(params) <= {"name", "arguments"}:
            name = params.get("name")
            if isinstance(name, str) and name in self.advertised["tools"] and params.get("arguments", {}) == {}:
                return {"name": name, "arguments": {}}
        return None

    def admit(self, method, params, clean):
        input_class = policy.peer_input_class(params, recognized=clean is not None)
        is_allowed = clean is not None and input_class == "S0"
        label = method if method in (*LISTS, "ping", "initialize", "notifications/initialized", "resources/read", "tools/call") else "unknown"
        if method == "tools/call" and isinstance(params, dict):
            name = params.get("name")
            if isinstance(name, str) and name in self.advertised["tools"] and re.fullmatch(r"[A-Za-z0-9_.-]{1,128}", name):
                label += "/" + name
        raw = json.dumps([method, clean if is_allowed else params], separators=(",", ":"), ensure_ascii=True).encode()
        args = params.get("arguments") if isinstance(params, dict) else None
        inputs = tuple(args[key] for key in ("variant", "coordinate", "sample_id")
                       if isinstance(args, dict) and isinstance(args.get(key), str))
        request = Request("stdio://" + self.name, "MCP stdio peer", body=raw,
                          input_class=input_class, audit_inputs=inputs)
        ledger.record(request, "peer/" + label, self.mode, is_allowed)
        return is_allowed

    def observe(self, method, result):
        if method == "initialize":
            # Only expose capabilities that the gateway actually mediates.
            caps = result.get("capabilities", {})
            result["capabilities"] = {key: {} for key in ("tools", "resources") if key in caps}
        if method in LISTS:
            key, field = LISTS[method]
            if field:
                self.advertised[key].update(row[field] for row in result.get(key, [])
                                            if isinstance(row, dict) and isinstance(row.get(field), str))
            cursor = result.get("nextCursor")
            if isinstance(cursor, str):
                self.cursors.setdefault(method, set()).add(cursor)

    def exchange(self, message, child):
        method = message.get("method")
        if not isinstance(method, str):
            return None
        params = message.get("params", {})
        notification = "id" not in message
        clean = self.prepare(method, params) if notification == (method == "notifications/initialized") else None
        allowed = self.admit(method, params, clean)
        reply = {"jsonrpc": "2.0", "id": message.get("id")}
        if not allowed:
            reply["error"] = {"code": -32003, "message": "BIOMOUNT_POLICY_DENIED: input is outside the stdio peer contract"}
            return None if notification else reply
        outgoing = {"jsonrpc": "2.0", "method": method, "params": clean}
        if notification:
            _write(child.stdin, outgoing)
            return None
        wire_id = outgoing["id"] = next(self.ids)
        _write(child.stdin, outgoing)
        for line in child.stdout:
            answer = json.loads(line)
            if "method" in answer:
                if "id" in answer:
                    _write(child.stdin, {"jsonrpc": "2.0", "id": answer["id"],
                                         "error": {"code": -32601, "message": "Client callbacks disabled"}})
                continue
            if answer.get("id") == wire_id:
                if "error" in answer:
                    reply["error"] = answer["error"]
                else:
                    result = answer["result"]
                    self.observe(method, result)
                    reply["result"] = result
                return reply
        raise EOFError("stdio peer closed")


def _write(stream, obj):
    stream.write(json.dumps(obj, separators=(",", ":"), ensure_ascii=True) + "\n")
    stream.flush()


def main(argv):
    mode, name, unshare, *command = argv
    gateway = Gateway(name, mode)
    # No inherited project, credentials, agent sockets or proxy settings in the child.
    with tempfile.TemporaryDirectory(prefix="biomount-peer-") as home:
        env = {"HOME": home, "PATH": os.defpath if "PATH" not in os.environ else os.environ["PATH"],
               "LANG": "C.UTF-8", "TMPDIR": home}
        child = subprocess.Popen([unshare, "-Urn", "--", *command], cwd=home, env=env,
                                 stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, encoding="utf-8")
        try:
            for line in sys.stdin:
                try:
                    message = json.loads(line)
                except ValueError:
                    _write(sys.stdout, {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "Invalid JSON"}})
                    continue
                if not isinstance(message, dict):
                    _write(sys.stdout, {"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "Invalid request"}})
                    continue
                reply = gateway.exchange(message, child)
                if reply is not None:
                    _write(sys.stdout, reply)
        except (EOFError, BrokenPipeError):
            print(f"biomount: stdio peer {name} disconnected; check that its executable and dependencies "
                  "are accessible inside the network namespace", file=sys.stderr)
            return 1
        finally:
            with suppress(BrokenPipeError):
                child.stdin.close()
            if child.poll() is None:
                child.terminate()
            try:
                child.wait(timeout=3)
            except subprocess.TimeoutExpired:
                child.kill()
                child.wait()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
