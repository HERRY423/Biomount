"""Optional, chargeable HTTP adapter for external_trial.py. Keep on the solver host.

The operator supplies one provider-specific trial key and a reviewed paired plan.
No package imports, endpoint overrides, tool calls, session history, redirects or retries.
"""

from hashlib import sha256
from http.client import HTTPSConnection
import json
import os
import re
import sys

HOSTS = {"openai": "api.openai.com", "anthropic": "api.anthropic.com",
         "gemini": "generativelanguage.googleapis.com", "deepseek": "api.deepseek.com"}
OUTPUT_LIMIT = 1024
RESPONSE_LIMIT = 2 << 20


def require(condition):
    if not condition:
        raise ValueError("provider contract mismatch")


def request(name, prompt):
    service, _, model = name.partition(":")
    require(service in HOSTS and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,126}", model))
    if service == "openai":
        return service, "/v1/responses", dict(model=model, input=prompt, store=False,
                                               max_output_tokens=OUTPUT_LIMIT)
    if service == "gemini":
        return service, f"/v1beta/models/{model}:generateContent", dict(
            contents=[dict(role="user", parts=[dict(text=prompt)])],
            generationConfig=dict(maxOutputTokens=OUTPUT_LIMIT, candidateCount=1))
    return service, "/v1/messages" if service == "anthropic" else "/chat/completions", dict(
        model=model, messages=[dict(role="user", content=prompt)], max_tokens=OUTPUT_LIMIT, stream=False)


def count(value):
    require(value is None or type(value) is int and 0 <= value < 2**63)
    return value


def combined(usage, main, *extra):
    values = [count(usage.get(main)), *(count(usage.get(k, 0)) for k in extra)]
    return count(sum(values)) if None not in values else None


def response(service, doc, revision):
    """Keep only the returned answer text. Reasoning and cached tokens still count towards usage."""
    actual = doc["modelVersion" if service == "gemini" else "model"]
    require(actual == revision)
    usage = doc.get("usageMetadata" if service == "gemini" else "usage") or {}
    require(isinstance(usage, dict))
    if service == "openai":
        parts = [c["text"] for m in doc["output"] if m["type"] == "message"
                 for c in m["content"] if c["type"] == "output_text"]
        incoming, outgoing = count(usage.get("input_tokens")), count(usage.get("output_tokens"))
    elif service == "anthropic":
        parts = [block["text"] for block in doc["content"] if block["type"] == "text"]
        incoming = combined(usage, "input_tokens", "cache_creation_input_tokens", "cache_read_input_tokens")
        outgoing = count(usage.get("output_tokens"))
    elif service == "gemini":
        choices = doc.get("candidates", [])
        require(len(choices) <= 1)
        parts = [p["text"] for m in choices for p in m.get("content", {}).get("parts", [])
                 if "text" in p and not p.get("thought")]
        incoming = count(usage.get("promptTokenCount"))
        outgoing = combined(usage, "candidatesTokenCount", "thoughtsTokenCount")
    else:
        require(service == "deepseek" and len(doc["choices"]) == 1)
        parts = [doc["choices"][0]["message"].get("content") or ""]
        incoming = count(usage.get("prompt_tokens"))
        outgoing = count(usage.get("completion_tokens"))
    total = count(usage.get("totalTokenCount" if service == "gemini" else "total_tokens"))
    if total is not None and incoming is not None and outgoing is not None:
        require(incoming + outgoing == total)
    return dict(raw="".join(parts), revision=actual, input_tokens=incoming, output_tokens=outgoing)


def complete(name, revision, packet):
    require(0 < len(packet) <= 128 << 10 and sha256(packet).hexdigest() == os.getenv("BM_TRIAL_PACKET_SHA256"))
    task = json.loads(packet)
    fields = {"id", "family", "instruction", "query", "rows"}
    require(isinstance(task, dict) and set(task) in (fields, fields | {"kernel"}))
    service, path, body = request(name, packet.decode("utf-8"))
    key = os.environ[f"BM_BENCH_{service.upper()}_KEY"]
    require(key and key.isascii() and key.isprintable() and " " not in key)
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    if service == "gemini":
        headers["x-goog-api-key"] = key
    else:
        headers["Authorization"] = "Bearer " + key
    if service == "anthropic":
        headers["anthropic-version"] = "2026-10-21"
    conn = HTTPSConnection(HOSTS[service], timeout=90)
    try:
        conn.request("POST", path, body=json.dumps(body, allow_nan=False).encode(), headers=headers)
        r = conn.getresponse()
        if r.status >= 500:
            raise OSError("service unavailable")
        require(r.status == 200)
        raw = r.read(RESPONSE_LIMIT + 1)
        require(len(raw) <= RESPONSE_LIMIT)
        return response(service, json.loads(raw), revision)
    finally:
        conn.close()


if __name__ == "__main__":
    try:
        name, revision = sys.argv[1:]
        data = sys.stdin.buffer.read((128 << 10) + 2)
        require(data.endswith(b"\n"))
        print(json.dumps(complete(name, revision, data[:-1]), allow_nan=False))
    except OSError:
        sys.exit(1)
    except Exception:
        # Signal a setup/revision/protocol failure without logging prompts, secrets or error bodies.
        sys.exit(78)
