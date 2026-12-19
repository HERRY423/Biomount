"""Stateless Streamable HTTP for a single public evidence comparison.

Each POST carries its own OAuth token. Only verification tools can run. No
workspace browsing, shared task identifiers or access to the data adapters.
"""

import asyncio
import json
from pathlib import Path
import sys

from . import policy, server
from .claims import _unique, parse_float
from .mcp_oauth import Resource

MAX_BODY = 1 << 20
VERSIONS = ("2025-11-25", "2025-06-18", "2025-03-26")
READ_TOOLS = ("list_claims", "evaluate_claims", "report_template", "verify_report", "watch_check")


def _load(raw):
    return json.loads(raw.decode("utf-8"), object_pairs_hook=_unique, parse_float=parse_float, parse_constant=parse_float)


def _dump(value):
    return json.dumps(value, allow_nan=False, separators=(",", ":")).encode("ascii")


def _error(code, message, ident=None):
    return {"jsonrpc": "2.0", "id": ident, "error": {"code": code, "message": message}}


def _dispatch(view, request, version):
    from .code_channel import CodeChannel, NAMES
    method = request["method"]
    code = type(view) is CodeChannel and view.http_safe and view._http
    allowed = NAMES if code else READ_TOOLS
    ident, params = request["id"], request.get("params", {})
    if method not in ("initialize", "ping", "tools/list", "tools/call"):
        return _error(-32601, "Method unavailable", ident)
    if method == "tools/call" and params.get("name") not in allowed:
        return _error(-32601, "Tool unavailable", ident)
    try:
        with policy.mount("offline"):
            result = server.handle(method, params, [version], snapshot=view)
        if method == "initialize":
            requested = params.get("protocolVersion")
            result["protocolVersion"] = requested if requested in VERSIONS else VERSIONS[0]
            result["capabilities"] = {"tools": {"listChanged": False}}
            if not code:
                result["instructions"] = ("Check fixed public claims with list_claims and evaluate_claims. "
                                          "Pass the complete report_template to verify_report.")
        elif method == "tools/list":
            result = {"tools": [t for t in result["tools"] if t["name"] in allowed]}
        return {"jsonrpc": "2.0", "id": ident, "result": result}
    except server.RpcError as exc:
        return _error(exc.code, "Invalid verification request", ident)
    except Exception:
        return _error(-32603, "Verification unavailable", ident)


async def _body(receive):
    data = bytearray()
    while True:
        message = await receive()
        if message["type"] == "http.disconnect":
            return None
        data.extend(message.get("body", b""))
        if len(data) > MAX_BODY:
            raise OverflowError
        if not message.get("more_body"):
            return data


class Endpoint:
    """ASGI application. Bind only to loopback behind the configured TLS proxy."""

    def __init__(self, view, resource):
        from .report import ReportCompiler
        from .workspace import Workspace
        from .code_channel import CodeChannel
        self.a2a = None
        if type(view) is CodeChannel:
            from . import fact_transport
            if view.a2a is not None:
                if (type(view.a2a) is not fact_transport.Endpoint or resource.host != view.a2a.authority
                        or resource.path in (fact_transport.PATH, fact_transport.DISCOVERY)):
                    raise ValueError("bind the signed card and OAuth endpoint to distinct paths on one HTTPS host")
                self.a2a = view.a2a
            view.restrict_http()
        elif not isinstance(view, Workspace) or not isinstance(getattr(view, "report_compiler", None), ReportCompiler):
            raise ValueError("expected a verified comparison")
        self.view, self.resource = view, resource

    async def __call__(self, scope, receive, send):
        if self.a2a is not None:
            from . import fact_transport
            if scope["path"] in (fact_transport.PATH, fact_transport.DISCOVERY):
                return await self.a2a(scope, receive, send)
        common = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}

        async def start(status, extra):
            headers = {**common, **extra}
            await send({"type": "http.response.start", "status": status,
                        "headers": [(k.lower().encode("ascii"), v.encode("ascii")) for k, v in headers.items()]})

        async def finish(status, payload=None, extra=None):
            await start(status, {**({"Content-Type": "application/json"} if payload is not None else {}),
                                 **(extra or {})})
            await send({"type": "http.response.body", "body": _dump(payload) if payload is not None else b""})

        headers = {}
        for k, v in scope["headers"]:
            name = k.decode("latin1").lower()
            if name in headers and name in ("authorization", "host", "origin", "content-type", "mcp-protocol-version"):
                return await finish(400)
            headers[name] = v.decode("latin1")
        path, method = scope["path"], scope["method"]
        if not self.resource.allowed(headers):
            return await finish(403)
        if path not in (self.resource.path, self.resource.metadata_path):
            return await finish(404)
        if scope.get("query_string"):
            return await finish(400)
        if "origin" in headers:
            common.update({"Access-Control-Allow-Origin": headers["origin"], "Vary": "Origin",
                           "Access-Control-Expose-Headers": "WWW-Authenticate"})
        metadata = path == self.resource.metadata_path
        allowed = "GET, OPTIONS" if metadata else "POST, OPTIONS"
        if method == "OPTIONS":
            return await finish(204, extra={"Access-Control-Allow-Methods": allowed,
                                           "Access-Control-Allow-Headers":
                                               "Authorization, Content-Type, Accept, MCP-Protocol-Version"})
        if metadata:
            if method == "GET":
                return await finish(200, self.resource.metadata)
            return await finish(405, extra={"Allow": allowed})
        denial = self.resource.check(headers)
        if denial:
            return await finish(denial[0], extra=denial[1])
        if method != "POST":
            return await finish(405, extra={"Allow": allowed})
        if headers.get("content-type", "").split(";")[0].strip().lower() != "application/json":
            return await finish(415)
        accept = {t.split(";")[0].strip().lower() for t in headers.get("accept", "").split(",")}
        if not {"application/json", "text/event-stream"} <= accept:
            return await finish(406)
        version = headers.get("mcp-protocol-version", "2025-03-26")
        if version not in VERSIONS:
            return await finish(400)
        try:
            raw = await asyncio.wait_for(_body(receive), timeout=15)
            if raw is None:
                return
            req = _load(raw)
        except asyncio.TimeoutError:
            return await finish(408)
        except OverflowError:
            return await finish(413)
        except (ValueError, RecursionError):
            return await finish(400, _error(-32700, "Invalid JSON"))
        if (not isinstance(req, dict) or req.get("jsonrpc") != "2.0" or not isinstance(req.get("method"), str)
                or not isinstance(req.get("params", {}), dict) or req.keys() - {"jsonrpc", "id", "method", "params"}):
            return await finish(400, _error(-32600, "Invalid request"))
        if "id" not in req and req["method"].startswith("notifications/"):
            return await finish(202)
        if type(req.get("id")) not in (int, str):
            return await finish(400, _error(-32600, "Invalid request id"))
        meta = req.get("params", {}).get("_meta")
        token = meta.get("progressToken") if isinstance(meta, dict) else None
        operation = asyncio.to_thread(_dispatch, self.view, req, version)
        if req["method"] != "tools/call" or not server.valid_progress_token(token):
            return await finish(200, await operation)

        # No long-lived GET or cross-request stream. Keep each progress token on
        # its originating POST and finish that response with the JSON-RPC reply.
        await start(200, {"Content-Type": "text/event-stream", "X-Accel-Buffering": "no"})
        job = asyncio.create_task(operation)
        count = 0
        while not job.done():
            done, _ = await asyncio.wait({job}, timeout=1)
            if not done:
                count += 1
                tick = {"jsonrpc": "2.0", "method": "notifications/progress",
                        "params": {"progressToken": token, "progress": count}}
                await send({"type": "http.response.body", "body": b"data: " + _dump(tick) + b"\n\n", "more_body": True})
        await send({"type": "http.response.body", "body": b"data: " + _dump(job.result()) + b"\n\n"})


def serve(view, config, port=None):
    try:
        import uvicorn
        path = Path(config)
        if not path.is_file() or path.stat().st_size > 16384 or (port is not None and not 1 <= port <= 65535):
            raise ValueError
        app = Endpoint(view, Resource(_load(path.read_bytes()), path.parent))
    except (ImportError, OSError, ValueError, TypeError, RecursionError):
        print("biomount: check the HTTP configuration, port, issuer key and biomount[http] installation",
              file=sys.stderr)
        return 2
    uvicorn.run(app, host="127.0.0.1", port=port or 8765, proxy_headers=False, access_log=False,
                ws="none", lifespan="off", limit_concurrency=16, log_level="warning", server_header=False)
    return 0
