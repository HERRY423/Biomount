"""A2A 1.0 SendMessage on the same HTTPS origin as MCP, with an independent sender trust boundary."""

import asyncio
from urllib.parse import urlsplit

from . import a2a_facts as wire, predicate_core

DISCOVERY = "/.well-known/agent-card.json"
PATH = "/a2a"
MEDIA = "application/vnd.biomount.receipt+json"


class Endpoint:
    """Accept recipient-bound signed batches. No private signing key is present at the receiver."""

    def __init__(self, replica, card, public_key):
        self.replica = replica
        verified = wire.verify_card(card, public_key)
        self._card, self._pin = wire.canonical(verified), wire.pin(verified)
        url = urlsplit(verified["supportedInterfaces"][0]["url"])
        if url.path != PATH:
            raise ValueError("configure the signed JSONRPC interface at /a2a")
        self.authority = url.netloc

    def _deliver(self, params):
        if (not isinstance(params, dict) or set(params) != {"message", "metadata"}
                or set(params["metadata"]) != {"biomountCard", "biomountSignature"}):
            raise ValueError("expected delivery metadata")
        msg, metadata = params["message"], params["metadata"]
        if (set(msg) != {"role", "messageId", "parts"} or msg["role"] != "ROLE_USER"
                or not isinstance(msg["parts"], list) or not 1 <= len(msg["parts"]) <= 8
                or msg["messageId"] != wire.pin([self._pin, msg["parts"]])):
            raise ValueError("misdirected or altered delivery")
        card = metadata["biomountCard"]
        issuer = card["supportedInterfaces"][0]["url"]
        key = self.replica._trusted[issuer]
        wire.verify_card(card, key)
        wire._verify(key, wire._DELIVERY, [self._pin, msg], metadata["biomountSignature"])
        receipt = self.replica.receive(card, {**msg, "role": "ROLE_AGENT"})
        # This transport acknowledgement is not transferable evidence.
        return {"message": {"role": "ROLE_AGENT", "messageId": wire.pin([msg["messageId"], receipt]),
                            "parts": [{"mediaType": MEDIA, "data": receipt}]}}

    def handle(self, request):
        ident = None
        try:
            if (not isinstance(request, dict) or set(request) != {"jsonrpc", "method", "params", "id"}
                    or request["jsonrpc"] != "2.0" or type(request["id"]) not in (str, int)
                    or type(request["id"]) is int and abs(request["id"]) >= 2**53
                    or len(str(request["id"])) > 128):
                raise ValueError
            ident = request["id"]
            if request["method"] != "SendMessage":
                return {"jsonrpc": "2.0", "id": ident, "error": {"code": -32601, "message": "Method unavailable"}}
            reply = self._deliver(request["params"])
            return {"jsonrpc": "2.0", "id": ident, "result": reply}
        except (ValueError, TypeError, KeyError, AttributeError, IndexError, RecursionError, ArithmeticError):
            return {"jsonrpc": "2.0", "id": ident,
                    "error": {"code": -32602, "message": "Untrusted or invalid delivery"}}

    async def __call__(self, scope, receive, send):
        async def finish(status, body=b""):
            await send({"type": "http.response.start", "status": status,
                        "headers": [(b"content-type", b"application/json"), (b"cache-control", b"no-store"),
                                    (b"x-content-type-options", b"nosniff")]})
            await send({"type": "http.response.body", "body": body})

        headers = {}
        for k, v in scope["headers"]:
            k = k.lower()
            if k in headers and k in (b"host", b"origin", b"content-type", b"a2a-version"):
                return await finish(400)
            headers[k] = v
        if headers.get(b"host") != self.authority.encode() or b"origin" in headers or scope.get("query_string"):
            return await finish(403)
        if scope["path"] == DISCOVERY and scope["method"] == "GET":
            return await finish(200, self._card)
        if scope["path"] != PATH or scope["method"] != "POST":
            return await finish(405)
        if (headers.get(b"content-type", b"").partition(b";")[0].lower() != b"application/json"
                or headers.get(b"a2a-version", b"1.0") != b"1.0"):
            return await finish(415)
        from .mcp_http import _body
        try:
            raw = await asyncio.wait_for(_body(receive), timeout=15)
            if raw is None:
                return
            if len(raw) > 256 << 10:
                raise OverflowError
            request = predicate_core._decode(raw)
        except (ValueError, RecursionError, asyncio.TimeoutError):
            return await finish(400)
        except OverflowError:
            return await finish(413)
        reply = await asyncio.to_thread(self.handle, request)
        return await finish(200, wire.canonical(reply))
