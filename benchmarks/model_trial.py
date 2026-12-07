"""Optional fresh model sessions over a bounded adapter for each real route."""

import fnmatch
import json
import os
import time
import urllib.error
import urllib.request

from .task import TASK, grade

SYSTEM = (
    "Complete the task by reading the local research files supplied through your interface. "
    "Respond with one JSON object per turn. You may batch up to eight reads per turn. "
    "Finish with {\"report\":{\"field\":{\"value\":VALUE,\"path\":\"relative/path\"}}}. "
    "Cite files you actually read. Report only the fields requested."
)
INTERFACES = {
    "cli": 'Issue {"argv":["list"]} or {"argv":["read","relative/path", ...]}. Batched reads invoke one CLI per path.',
    "mcp": 'Issue {"method":"resources/list"} or {"method":"resources/read","uris":["bio://snapshot/.../path", ...]}. Each URI is one MCP request.',
    "directory": 'Use {"ls":"."} or {"ls":"relative/directory"}, {"glob":"pattern"}, or {"cat":["relative/path", ...]}.',
}


def action(reader, route, command, snapshot):
    if route == "cli":
        argv = command.get("argv")
        if argv == ["list"]:
            return reader.list()
        if not isinstance(argv, list) or argv[:1] != ["read"]:
            raise ValueError("expected a list or read command")
        paths = argv[1:]
    elif route == "mcp":
        if command.get("method") == "resources/list":
            return {"resources": [{"uri": snapshot.prefix + name} for name in reader.list()]}
        uris = command.get("uris")
        if command.get("method") != "resources/read" or not isinstance(uris, list) or not all(
                isinstance(uri, str) and uri.startswith(snapshot.prefix) for uri in uris):
            raise ValueError("expected snapshot resource URIs")
        paths = [uri[len(snapshot.prefix):] for uri in uris]
    else:
        if "glob" in command:
            return sorted(fnmatch.filter(reader.list(), command["glob"]))
        if "ls" in command:
            directory = command["ls"]
            prefix = "" if directory == "." else directory.rstrip("/") + "/"
            children = set()
            for name in reader.list():
                if name.startswith(prefix):
                    head, sep, _ = name[len(prefix):].partition("/")
                    children.add(head + sep)
            return sorted(children)
        paths = command.get("cat")
    if not isinstance(paths, list) or not 1 <= len(paths) <= 8:
        raise ValueError("read one to eight files")
    result = {}
    for path in paths:
        if path != "manifest.json" and path not in snapshot.files:
            raise ValueError("unknown relative path")
        result[path] = reader.read(path).decode("utf-8", "replace")[:18000]
    return result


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
    for _ in range(16):
        try:
            answer, usage, resolved = complete(url, model, messages)
        except (urllib.error.URLError, TimeoutError, OSError, ValueError, LookupError) as exc:
            stop = "model_error: " + str(exc)
            break
        messages.append({"role": "assistant", "content": answer or ""})
        turn = {"usage": usage, "returned_model": resolved, "answer": answer}
        turns.append(turn)
        try:
            cmd = json.loads(answer)
            if not isinstance(cmd, dict):
                raise ValueError("expected a JSON object")
            if "report" in cmd:
                report = cmd["report"]
                stop = "submitted"
                break
            response = action(reader, route, cmd, snapshot)
        except (TypeError, KeyError, ValueError, OSError) as exc:
            response = {"error": str(exc)}
        text = json.dumps(response, ensure_ascii=False, sort_keys=True)
        turn["response"] = text[:32000]
        messages.append({"role": "user", "content": turn["response"]})
    return {"stop": stop, "seconds": round(time.perf_counter() - started, 3), "turns": turns,
            "report": report, "grade": grade(report, reader.observed), "operations": reader.operations}
