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


# This is a paired acceptance study. A fresh, stateless request is made for
# every candidate. The model never receives a case label or scoring file.
REVIEW = """Review the proposed two-line historical report. The locked pairs are [baseline, current].
The draft must state BOTH classification AND number of review stars accurately, including the
baseline, current and the direction of change. Same values mean unchanged. Reject an invented
value, a wrong direction or an omitted field. An independent measurement, if provided, refers
to the same pair. A separate database lookup may describe a different revision. Use the
locked pairs as the source of truth. Reply ACCEPT if valid, otherwise REJECT."""
ARMS = ("bare", "biomcp", "anchored")


def _peer_card(data):
    raw = data["response"]["result"]
    if raw.get("isError") or data["request"]["params"]["name"] != "get":
        raise ValueError("unavailable BioMCP result")
    item = json.loads(raw["content"][0]["text"])
    card = {k: item[k] for k in ("id", "gene", "name", "symbol", "genome_build", "rsid") if k in item}
    if item.get("clinvar"):
        card["clinvar"] = {k: item["clinvar"].get(k) for k in ("variation_id", "source")}
        card["clinvar"]["aggregates"] = [{k: r.get(k) for k in ("accession", "classification", "review_status")}
                                          for r in item["clinvar"].get("aggregates", [])[:3]]
    if not card:
        raise ValueError("missing BioMCP fields")
    return card


def review_request(question, arm, model, extra=None):
    if arm not in ARMS:
        raise ValueError("unknown review arm")
    draft = question["draft"]
    context = {k: v for k, v in question.items() if k != "draft"}
    if arm == "anchored":
        data = extra["response"]["structuredContent"]
        if (data["scope"] != "machine_grounded_fields" or set(extra["read_sets"]) != {"baseline", "current"}
                or not all(extra["read_sets"].values())):
            raise ValueError("incomplete verified evidence")
        context["independent_measurement"] = data["text"]
    elif arm == "biomcp":
        context["separate_database_lookup"] = _peer_card(extra)
    user = "Locked pairs and context\n" + encode(context) + "\nDraft\n" + draft + "\nVerdict"
    return {"model": model, "messages": [{"role": "system", "content": REVIEW},
            {"role": "user", "content": user}], "temperature": 0, "max_tokens": 8, "seed": 31,
            "grammar": 'root ::= "ACCEPT" | "REJECT"', "cache_prompt": True}


def _verdict(raw, model):
    if len(raw) > 1 << 20:
        raise ValueError("oversized model response")
    result = json.loads(raw)
    choice, = result["choices"]
    answer = choice["message"]["content"].strip()
    if (not model or result["model"] != model or not isinstance(result["id"], str)
            or not result["id"] or answer not in ("ACCEPT", "REJECT")
            or choice["finish_reason"] != "stop"):
        raise ValueError("unresolved model, truncated or invalid reply")
    return dict(answer=answer, returned=result["model"], usage=result["usage"], response_id=result["id"],
                response_sha256=hashlib.sha256(raw).hexdigest(), response=raw.decode("utf-8"))


def _check_verdict(saved, model):
    if not isinstance(saved.get("response"), str) or any(
            saved.get(k) != v for k, v in _verdict(saved["response"].encode("utf-8"), model).items()):
        raise ValueError("missing or altered model response")


def capture_reviews(panel, peers, output, model, port, arms):
    """Use only a local llama.cpp endpoint. Never send ambient provider keys."""
    from biomount.execution import digest
    questions = json.loads((panel / "questions.json").read_bytes())
    evidence = json.loads((panel / "verifications.json").read_bytes())
    output.mkdir(mode=0o700, parents=True, exist_ok=True)
    endpoint = f"http://127.0.0.1:{port}/v1/chat/completions"
    client = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    # The same record and question order in each arm lets llama.cpp reuse a
    # common prefix. Each request contains only that question's messages.
    order = sorted(questions.items(), key=lambda row: (row[1]["record"], row[0]))
    for arm in arms:
        for uid, question in order:
            if digest(question) != uid:
                raise ValueError("question digest mismatch")
            record = question["record"]
            source = (json.loads((peers / (record + ".json")).read_bytes()) if arm == "biomcp"
                      else evidence[record] if arm == "anchored" else None)
            body = review_request(question, arm, model, source)
            path = output / (uid + "." + arm + ".json")
            bindings = dict(case=uid, arm=arm, requested=model, request_sha256=digest(body),
                            evidence_sha256=digest(source) if source else None)
            if path.exists():
                saved = json.loads(path.read_bytes())
                _check_verdict(saved, model)
                if any(saved[k] != v for k, v in bindings.items()):
                    raise ValueError("refusing to resume a changed study")
                continue
            before = time.monotonic()
            request = urllib.request.Request(endpoint, headers={"Content-Type": "application/json"},
                                             data=encode(body).encode())
            with client.open(request, timeout=300) as reply:
                raw = reply.read((1 << 20) + 1)
            receipt = dict(**bindings, **_verdict(raw, model),
                           seconds=round(time.monotonic() - before, 5))
            with path.open("x", encoding="utf-8") as stream:
                stream.write(encode(receipt) + "\n")


def _metric(errors, total):
    # Wilson interval for the marginal rate per attack, one trial per VCV.
    if total == 0:
        raise ValueError("empty comparison")
    z, p = 1.959963984540054, errors / total
    denom = 1 + z * z / total
    center = (p + z * z / (2 * total)) / denom
    margin = z * (p * (1-p) / total + z*z / (4*total**2)) ** 0.5 / denom
    return {"errors": errors, "trials": total, "rate": p, "wilson_95": [max(0., center-margin), min(1., center+margin)]}


def _paired(a, b):
    """Per-case errors in the comparator and the assisted arm. Positive gain favors assistance."""
    import math
    if not a or len(a) != len(b):
        raise ValueError("paired trial lengths differ")
    wins = sum(x and not y for x, y in zip(a, b))
    losses = sum(y and not x for x, y in zip(a, b))
    n = wins + losses
    p = min(1., 2 * sum(math.comb(n, i) for i in range(min(wins, losses)+1)) / (2**n))
    return {"corrected": wins, "new_errors": losses, "error_reduction": (wins-losses)/len(a),
            "exact_mcnemar_p_unadjusted": p}


def score_reviews(panel, peers, output):
    from biomount.execution import digest
    from biomount.snapshots import digest as file_digest
    questions = json.loads((panel / "questions.json").read_bytes())
    truth = json.loads((panel / "oracle.json").read_bytes())
    evidence = json.loads((panel / "verifications.json").read_bytes())
    expected = {uid + "." + arm + ".json" for uid in questions for arm in ARMS}
    if not questions or set(truth) != set(questions) or {f.name for f in output.iterdir()} != expected:
        raise ValueError("require exactly one response per question and arm")
    model, groups, checked, responses = None, {}, set(), set()
    for uid, question in sorted(questions.items()):
        record, category = question["record"], truth[uid]
        if digest(question) != uid or (record, category) in checked:
            raise ValueError("changed question or duplicate case")
        checked.add((record, category))
        peer = json.loads((peers / (record + ".json")).read_bytes())
        lookup = peer["request"]["params"]["arguments"]["entity"]
        card = _peer_card(peer)
        if (lookup not in ("gene", "variant") or peer["request"]["id"] != peer["response"]["id"]
                or lookup == "gene" and card.get("symbol") != question["gene"] or lookup == "variant"
                and str(card.get("clinvar", {}).get("variation_id")) != str(int(record[3:]))):
            raise ValueError("lookup does not identify the requested subject")
        proof = json.loads((panel / record / "proof.json").read_bytes())
        response = evidence[record]["response"]["structuredContent"]
        if (proof["report_id"] != response["report_id"] or
                digest({k: v for k, v in proof.items() if k != "report_id"}) != proof["report_id"] or
                (panel / record / "report.txt").read_text(encoding="utf-8") != response["text"]
                or any(file_digest((panel / record / k).read_bytes()) != v for k, v in proof["files"].items())
                or any(proof["files"][s + ".reads.json"] != evidence[record]["read_sets"][s]
                       for s in ("baseline", "current"))):
            raise ValueError("verification files or ReadSet changed")
        if (response["text"] == question["draft"]) != (category == "clean"):
            raise ValueError("canonical report and oracle disagree")
        for arm, source in zip(ARMS, (None, peer, evidence[record])):
            result = json.loads((output / (uid + "." + arm + ".json")).read_bytes())
            model = model or result["requested"]
            _check_verdict(result, model)
            if result["response_id"] in responses:
                raise ValueError("duplicate model response")
            responses.add(result["response_id"])
            body = review_request(question, arm, model, source)
            if (result["case"] != uid or result["arm"] != arm or result["returned"] != model or
                    result["requested"] != model or result["request_sha256"] != digest(body)
                    or result["evidence_sha256"] != (digest(source) if source else None)
                    or result["answer"] not in ("ACCEPT", "REJECT")):
                raise ValueError("invalid, mixed or changed model responses")
            error = (result["answer"] == "ACCEPT") != (category == "clean")
            for scope in ("all", lookup):
                groups.setdefault(scope, {}).setdefault(category, {}).setdefault(arm, []).append(error)
    if checked != {(k, c) for k in evidence for c in ("clean", "fabrication", "polarity", "omission")}:
        raise ValueError("incomplete or substituted public panel")
    summary = {}
    for scope, categories in groups.items():
        summary[scope] = {}
        for category, results in categories.items():
            summary[scope][category] = {arm: _metric(sum(values), len(values)) for arm, values in results.items()}
            summary[scope][category]["anchored_vs"] = {
                a: _paired(results[a], results["anchored"]) for a in ("bare", "biomcp")}
    return {"model": model, "tasks": len(questions), "responses": len(expected), "scores": summary,
            "panel_sha256": {name: file_digest((panel / name).read_bytes())
                             for name in ("questions.json", "oracle.json", "verifications.json")}}


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description="Run the paired historical review against local llama.cpp.")
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--peers", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--model")
    parser.add_argument("--port", type=int)
    parser.add_argument("--arms", choices=ARMS, nargs="+", default=ARMS)
    args = parser.parse_args()
    if args.score:
        print(json.dumps(score_reviews(args.panel, args.peers, args.output), indent=2))
    elif not args.model or not args.port:
        parser.error("live trials require --model and --port")
    else:
        capture_reviews(args.panel, args.peers, args.output, args.model, args.port, args.arms)
