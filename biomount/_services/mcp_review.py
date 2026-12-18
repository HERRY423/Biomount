"""Bind a client form response to one immutable draft on one stdio connection."""

import json
import secrets
import threading
from concurrent.futures import CancelledError
from time import monotonic

from .fetch import request_cancelled


class ReviewForms:
    timeout = 120

    def __init__(self, send):
        self.send = send
        self.lock = threading.Lock()
        self.pending = {}
        self.closed = False
        self.version = None

    def negotiate(self, version, capabilities):
        option = capabilities.get("elicitation") if isinstance(capabilities, dict) else None
        if (version in ("2025-06-18", "2025-11-25") and isinstance(option, dict)
                and (not option or isinstance(option.get("form"), dict))):
            self.version = version

    def receive(self, response):
        key = response.get("id")
        if not isinstance(key, str):
            return
        with self.lock:
            waiting = self.pending.pop(key, None)
            if waiting is not None:
                event, answer = waiting
                if (response.get("jsonrpc") == "2.0" and "error" not in response
                        and isinstance(response.get("result"), dict)):
                    answer.update(response["result"])
                event.set()

    def close(self):
        with self.lock:
            self.closed = True
            for event, _ in self.pending.values():
                event.set()
            self.pending.clear()

    def review(self, result, compiler):
        if not self.version or result.get("isError"):
            return result
        draft = result["structuredContent"]
        original = compiler.rules[draft["id"]]["all"][draft["premise"] - 1]
        changes = json.dumps({"from": {k: v for k, v in original.items() if k != "record"},
                              "to": draft["condition"]}, sort_keys=True, allow_nan=False)
        if len(changes) > 2048:
            return _refusal("manual_review_required")
        prompt = {
            "message": (f'Return a draft for claim {draft["id"]}, premise {draft["premise"]}? '
                        f'The active rules stay unchanged. Proposed condition {changes}. '
                        f'Draft SHA-256 {draft["proposed_sha256"]}'),
            "requestedSchema": {
                "type": "object",
                "properties": {"confirm": {"type": "boolean", "title": "Return this draft for review"}},
                "required": ["confirm"],
            },
        }
        refusal = self._ask(prompt)
        if refusal:
            return _refusal(refusal)
        # A client can submit a form automatically. The answer authorizes returning
        # this proposal only. It cannot establish human identity or change rules.
        output = {**draft, "review": {"status": "confirmed_for_review"}}
        return {"content": [{"type": "text", "text": json.dumps(output)}], "structuredContent": output}

    def confirm(self, message, title):
        """Request one explicit confirmation on the current transport."""
        if not self.version:
            return "review_unavailable"
        return self._ask({"message": message, "requestedSchema": {"type": "object",
            "properties": {"confirm": {"type": "boolean", "title": title}}, "required": ["confirm"]}})

    def _ask(self, prompt):
        if self.version == "2025-11-25":
            prompt["mode"] = "form"
        key = "draft-" + secrets.token_urlsafe(18)
        event, answer = threading.Event(), {}
        with self.lock:
            if self.closed or len(self.pending) >= 4:
                return "review_unavailable"
            self.pending[key] = (event, answer)
        try:
            self.send({"jsonrpc": "2.0", "method": "elicitation/create", "id": key, "params": prompt})
            end = monotonic() + self.timeout
            flag = request_cancelled.get()
            while not event.wait(min(.1, max(0, end - monotonic()))):
                if flag is not None and flag.is_set():
                    self.send({"jsonrpc": "2.0", "method": "notifications/cancelled", "params": {"requestId": key}})
                    raise CancelledError()
                if monotonic() >= end:
                    self.send({"jsonrpc": "2.0", "method": "notifications/cancelled", "params": {"requestId": key}})
                    return "review_timeout"
        finally:
            with self.lock:
                self.pending.pop(key, None)
        content = answer.get("content")
        if (answer.get("action") != "accept" or not isinstance(content, dict)
                or set(content) != {"confirm"} or content["confirm"] is not True):
            return "review_declined" if answer.get("action") == "decline" else "review_unconfirmed"
        if flag is not None and flag.is_set():
            raise CancelledError()
        return None


def _refusal(code):
    return {"isError": True, "content": [{"type": "text", "text": json.dumps({"code": code})}]}
