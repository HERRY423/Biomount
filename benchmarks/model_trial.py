"""Optional fresh model sessions over a bounded adapter for each real route."""

import fnmatch
import hashlib
import json
import os
import time
import urllib.error
import urllib.request

from .routes import READ_ERRORS
from .task import TASK, grade

SYSTEM = (
    "Complete the task by reading the local research files supplied through your interface. "
    "Respond with one JSON object per turn. You may batch up to eight reads per turn. "
    "Finish with {\"report\":{\"field\":{\"value\":VALUE,\"path\":\"relative/path\"}}}. "
    "Cite files you actually read. Report only the fields requested. "
    "For a chunked file repeat a single-file read with the returned next_offset until complete. "
    "Retry omitted files in a smaller batch."
)
INTERFACES = {
    "cli": 'Issue {"argv":["list"]} or {"argv":["read","relative/path", ...]}. Batched reads invoke one CLI per path.',
    "mcp": 'Issue {"method":"resources/list"} or {"method":"resources/read","uris":["bio://snapshot/.../path", ...]}. Each URI is one MCP request.',
    "directory": 'Use {"ls":"."} or {"ls":"relative/directory"}, {"glob":"pattern"}, or {"cat":["relative/path", ...]}.',
}


FILE_CHARS = 18000
REPLY_CHARS = 32000


def encode(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True)


def read_reply(reader, paths, snapshot, offset):
    if (not isinstance(paths, list) or not 1 <= len(paths) <= 8 or type(offset) is not int or offset < 0
            or (offset and len(paths) != 1)):
        raise ValueError("read one to eight files; offsets require a single file")
    if any(not isinstance(p, str) or (p != "manifest.json" and p not in snapshot.files) for p in paths):
        raise ValueError("unknown relative path")
    reply, spans = {}, []
    for path in dict.fromkeys(paths):
        data = reader.read(path)
        sha = hashlib.sha256(data).hexdigest()
        expected = hashlib.sha256(snapshot.raw_manifest).hexdigest() if path == "manifest.json" else snapshot.files[path]["sha256"]
        if sha != expected:
            raise ValueError("resource bytes differ from the selected snapshot")
        value = data.decode("utf-8")
        if offset > len(value):
            raise ValueError("offset beyond end of file")
        end = min(len(value), offset + FILE_CHARS)
        while True:
            part = value[offset:end]
            item = part if offset == 0 and end == len(value) else {
                "offset": offset, "next_offset": end if end < len(value) else None, "text": part, "length": len(value)}
            if len(encode({**reply, path: item})) <= REPLY_CHARS:
                reply[path] = item
                spans.append({"path": path, "sha256": sha, "start": offset, "end": end, "length": len(value),
                              "text_sha256": hashlib.sha256(part.encode()).hexdigest()})
                break
            if reply:
                # Leave this file for a subsequent turn. Its bytes were never displayed.
                return reply, spans
            if end - offset <= 1:
                raise ValueError("response budget cannot display this file")
            end = offset + (end - offset) // 2
    return reply, spans


def fully_shown(spans):
    by_path = {}
    for part in spans:
        by_path.setdefault((part["path"], part["sha256"], part["length"]), []).append((part["start"], part["end"]))
    complete = set()
    for (path, _, size), parts in by_path.items():
        covered = 0
        for start, end in sorted(parts):
            if start > covered:
                break
            covered = max(covered, end)
        if covered == size:
            complete.add(path)
    return complete


def action(reader, route, command, snapshot):
    if route == "cli":
        argv = command.get("argv")
        if argv == ["list"]:
            return reader.list(), []
        if not isinstance(argv, list) or argv[:1] != ["read"]:
            raise ValueError("expected a list or read command")
        paths = argv[1:]
    elif route == "mcp":
        if command.get("method") == "resources/list":
            return {"resources": [{"uri": snapshot.prefix + name} for name in reader.list()]}, []
        uris = command.get("uris")
        if command.get("method") != "resources/read" or not isinstance(uris, list) or not all(
                isinstance(uri, str) and uri.startswith(snapshot.prefix) for uri in uris):
            raise ValueError("expected snapshot resource URIs")
        paths = [uri[len(snapshot.prefix):] for uri in uris]
    else:
        if "glob" in command:
            return sorted(fnmatch.filter(reader.list(), command["glob"])), []
        if "ls" in command:
            directory = command["ls"]
            prefix = "" if directory == "." else directory.rstrip("/") + "/"
            children = set()
            for name in reader.list():
                if name.startswith(prefix):
                    head, sep, _ = name[len(prefix):].partition("/")
                    children.add(head + sep)
            return sorted(children), []
        paths = command.get("cat")
    return read_reply(reader, paths, snapshot, command.get("offset", 0))


def complete(url, model, messages):
    headers = {"Content-Type": "application/json"}
    key = os.environ.get("BIOMOUNT_MODEL_KEY")
    if key:
        headers["Authorization"] = "Bearer " + key
    request = urllib.request.Request(url, headers=headers, data=json.dumps(
        {"model": model, "messages": messages, "temperature": 0}, ensure_ascii=False).encode())
    with urllib.request.urlopen(request, timeout=120) as reply:
        result = json.load(reply)
    return result["choices"][0]["message"]["content"], result.get("usage"), result.get("model")


def trial(reader, route, snapshot, model, url):
    interface = INTERFACES.get(route, INTERFACES["directory"])
    messages = [{"role": "system", "content": SYSTEM + "\n" + interface}, {"role": "user", "content": TASK}]
    started = time.perf_counter()
    turns, report, stop = [], {}, "turn_limit"
    delivered, pending, fetched, errors = [], [], [], []
    for turn_number in range(1, 17):
        try:
            answer, usage, resolved = complete(url, model, messages)
        except (urllib.error.URLError, TimeoutError, OSError, ValueError, LookupError) as exc:
            stop = "model_error: " + str(exc)
            errors.append({"turn": turn_number, "stage": "delivery", "error": type(exc).__name__})
            break
        # A successful client response acknowledges the preceding outbound message.
        if pending:
            turns[-1]["displayed_ranges"] = [[p["path"], p["start"], p["end"], p["length"]] for p in pending]
            delivered.extend(pending)
            pending = []
        messages.append({"role": "assistant", "content": answer or ""})
        turn = {"usage": usage, "returned_model": resolved, "answer": answer}
        turns.append(turn)
        offset = len(reader.operations)
        try:
            cmd = json.loads(answer)
            if not isinstance(cmd, dict):
                raise ValueError("expected a JSON object")
            if "report" in cmd:
                report = cmd["report"]
                stop = "submitted"
                break
            response, spans = action(reader, route, cmd, snapshot)
        except (TypeError, *READ_ERRORS) as exc:
            response, spans = {"error": str(exc)}, []
            errors.append({"turn": turn_number, "stage": "command", "error": type(exc).__name__})
        fetched.extend({"turn": turn_number, **op} for op in reader.operations[offset:] if op["operation"] == "read")
        text = encode(response)
        if len(text) > REPLY_CHARS:
            preview = text[:FILE_CHARS]
            while len(encode({"preview": preview, "truncated": True})) > REPLY_CHARS and preview:
                preview = preview[:len(preview) // 2]
            text = encode({"preview": preview, "truncated": True})
            spans = []
        turn["response"] = text
        turn["displayed_ranges"] = []
        pending = [{"turn": turn_number, **p} for p in spans]
        messages.append({"role": "user", "content": turn["response"]})
    seen = fully_shown(delivered)
    score = grade(report, seen)
    known = {p["path"]: p["sha256"] for p in delivered if p["path"] in seen}
    invalid = set(score["missing_fields"] + score["unsupported_citations"] + score["unexpected_fields"])
    cited = [{"field": field, "path": item["path"], "delivered_sha256": known.get(item["path"]),
              "supported": item["path"] in seen and field not in invalid}
             for field, item in (report.items() if isinstance(report, dict) else ())
             if isinstance(item, dict) and isinstance(item.get("path"), str)]
    return {"stop": stop, "seconds": round(time.perf_counter() - started, 3), "turns": turns,
            "report": report, "grade": score, "operations": reader.operations,
            "read_set": {"format": "biomount.model-read-set.v1", "snapshot_id": snapshot.id, "offset_unit": "unicode_codepoint",
                         "fetched": fetched, "delivered": delivered, "cited": cited, "errors": errors}}
