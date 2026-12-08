"""Authenticated append-only egress decisions. Recording precedes the HTTP attempt."""

import hashlib
import hmac
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit

from .config import CONFIG
from .storage import atomic_json, locked

ROOT = "0" * 64


def path():
    return Path(CONFIG.ledger_path) if CONFIG.ledger_path else CONFIG.cache_dir / "audit" / "egress.jsonl"


def _sibling(file, suffix):
    return file.with_name(file.name + suffix)


def _key(file, create):
    supplied = os.environ.get("BIOMOUNT_LEDGER_KEY")
    if supplied:
        return supplied.encode()
    keyfile = _sibling(file, ".key")
    if not keyfile.exists() and create:
        with os.fdopen(os.open(keyfile, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as out:
            out.write(os.urandom(32))
            out.flush()
            os.fsync(out.fileno())
    key = keyfile.read_bytes()
    if len(key) != 32:
        raise ValueError("invalid egress ledger key")
    return key


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def _mac(key, domain, data):
    return hmac.new(key, domain + b"\0" + data, hashlib.sha256).hexdigest()


def payload_mac(req, key):
    return "hmac-sha256:" + _mac(key, b"payload", req.url.encode() + b"\0" + (req.body or b""))


def _empty():
    return {"offset": 0, "head": ROOT, "allowed": 0, "denied": 0, "hosts": {}}


def _checkpoint(file, key):
    stamp = _sibling(file, ".head")
    if not stamp.exists():
        return _empty()
    state = json.loads(stamp.read_bytes())
    signature = state.pop("mac", None) if isinstance(state, dict) else None
    if not isinstance(signature, str) or not hmac.compare_digest(signature, _mac(key, b"checkpoint", _json(state))):
        raise ValueError("invalid egress ledger checkpoint or key")
    return state


def _advance(state, row, size):
    state["offset"] += size
    state["head"] = row["hash"]
    decision = "allowed" if row["decision"] == "allow" else "denied"
    state[decision] += 1
    host = state["hosts"].setdefault(row["host"], {"allowed": 0, "denied": 0})
    host[decision] += 1


def _verified(line, key, previous):
    row = json.loads(line)
    signature = row.pop("hash", None) if isinstance(row, dict) else None
    if (not isinstance(signature, str) or not line.endswith(b"\n") or row.get("previous") != previous
            or not hmac.compare_digest(signature, _mac(key, b"entry", _json(row)))):
        raise ValueError("broken egress ledger chain")
    row["hash"] = signature
    return row


def _recover(file, key, state):
    size = file.stat().st_size if file.exists() else 0
    if size < state["offset"]:
        raise ValueError("truncated egress ledger")
    if size > state["offset"]:
        # A writer can stop between fsync of a signed entry and publication of its checkpoint.
        with file.open("rb") as stream:
            stream.seek(state["offset"])
            for line in stream:
                _advance(state, _verified(line, key, state["head"]), len(line))


def record(req, tool, mode, allowed):
    file = path()
    with locked(_sibling(file, ".lock")):
        key = _key(file, not file.exists() and not _sibling(file, ".head").exists())
        state = _checkpoint(file, key)
        _recover(file, key, state)
        row = {"ts": datetime.now(timezone.utc).isoformat(), "tool": tool, "source": req.source,
               "mode": mode, "host": urlsplit(req.url).hostname or "(none)", "class": req.input_class,
               "decision": "allow" if allowed else "deny", "payload_mac": payload_mac(req, key),
               "input_macs": [_mac(key, b"input", v.encode()) for v in req.audit_inputs],
               "request_body_bytes": len(req.body or b"") if allowed else 0, "previous": state["head"]}
        row["hash"] = _mac(key, b"entry", _json(row))
        raw = _json(row) + b"\n"
        with os.fdopen(os.open(file, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o600), "ab") as out:
            out.write(raw)
            out.flush()
            os.fsync(out.fileno())
        _advance(state, row, len(raw))
        atomic_json(_sibling(file, ".head"), {**state, "mac": _mac(key, b"checkpoint", _json(state))})


def request_mac(req):
    file = path()
    with locked(_sibling(file, ".lock")):
        return payload_mac(req, _key(file, not file.exists() and not _sibling(file, ".head").exists()))


def _time(value):
    parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if parsed.tzinfo is None:
        raise ValueError("audit time must include a UTC offset")
    return parsed


def report(*, verify=False, since=None, variant=None):
    file = path()
    threshold = _time(since) if since else None
    state, selected = _empty(), _empty()
    matches = {"allow": 0, "deny": 0}
    if file.exists() or _sibling(file, ".head").exists():
        with locked(_sibling(file, ".lock")):
            key = _key(file, False)
            saved = _checkpoint(file, key)
            _recover(file, key, saved)
            if verify:
                token = _mac(key, b"input", variant.encode()) if variant else None
                with file.open("rb") as stream:
                    for line in stream:
                        row = _verified(line, key, state["head"])
                        _advance(state, row, len(line))
                        if threshold is None or _time(row["ts"]) >= threshold:
                            _advance(selected, row, len(line))
                            if token in row["input_macs"]:
                                matches[row["decision"]] += 1
                if state != saved:
                    raise ValueError("egress ledger checkpoint mismatch")
            else:
                state = selected = saved
    return {"ledger": str(file), "head": state["head"], "allowed": selected["allowed"],
            "denied": selected["denied"], "hosts": selected["hosts"],
            **({"matching_decisions": matches} if variant else {})}
