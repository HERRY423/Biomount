"""Explicit acquisition from Inciteful's stateless Streamable HTTP MCP endpoint."""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

from .. import __version__
from ..fetch import MCP_HTTP_VERSIONS, Request, open_stream, start_call
from .literature import ENDPOINT, FORMAT, METADATA, VIEWS, build, compact, network_name, paper_key, row_id, work


def _messages(response):
    if "text/event-stream" not in response.headers.get("Content-Type", "").lower():
        yield json.load(response)
        return
    data = []
    for line in response:
        line = line.decode("utf-8").rstrip("\r\n")
        if line.startswith("data:"):
            data.append(line[5:].removeprefix(" "))
        elif not line and data:
            payload = "\n".join(data)
            if payload.strip():
                yield json.loads(payload)
            data.clear()
    if any(line.strip() for line in data):
        yield json.loads("\n".join(data))


class Client:
    def __init__(self):
        self.version = None
        self.serial = 0

    def request(self, method, params, *, notification=False):
        message = {"jsonrpc": "2.0", "method": method, "params": params}
        if not notification:
            self.serial += 1
            message["id"] = self.serial
        headers = {"Accept": "application/json, text/event-stream", "Content-Type": "application/json"}
        if self.version:
            headers["MCP-Protocol-Version"] = self.version
        req = Request(ENDPOINT, "Inciteful", body=compact(message).encode(), headers=headers, input_class="S3")
        with open_stream(req) as response:
            if notification:
                return
            for reply in _messages(response):
                if reply.get("jsonrpc") != "2.0" or reply.get("id") != self.serial:
                    continue
                if "error" in reply:
                    raise ValueError(f"Inciteful {method}: {reply['error'].get('message', 'RPC error')}")
                if isinstance(reply.get("result"), dict):
                    return reply["result"]
        raise ValueError(f"Inciteful {method}: missing JSON-RPC result")

    def initialize(self):
        reply = self.request("initialize", {"protocolVersion": MCP_HTTP_VERSIONS[0], "capabilities": {},
                             "clientInfo": {"name": "biomount", "version": __version__}})
        self.version = reply.get("protocolVersion")
        if self.version not in MCP_HTTP_VERSIONS:
            raise ValueError("Inciteful negotiated an unsupported MCP protocol version")
        self.request("notifications/initialized", {}, notification=True)

    def tool(self, name, **args):
        reply = self.request("tools/call", {"name": name, "arguments": args})
        if reply.get("isError"):
            detail = next((r.get("text") for r in reply.get("content", []) if r.get("type") == "text"), "")
            raise ValueError(f"Inciteful {name} failed: {str(detail)[:300]}")
        result = reply.get("structuredContent")
        if not isinstance(result, dict) or not isinstance(result.get("rows"), list):
            raise ValueError(f"Inciteful {name}: missing structured rows")
        return result


def _graph_id(value):
    key = paper_key(value)
    if key.startswith("pmc"):
        raise ValueError("Inciteful graph seeds and endpoints accept OpenAlex IDs, DOIs or PMIDs")
    return key.upper() if key.startswith("w") else key


def _publications(client, ids):
    papers = client.tool("get_papers", ids=ids)
    # Long author lists and abstracts can exhaust a provider response before its row limit.
    if papers["truncated"] and len(ids) > 1:
        middle = len(ids) // 2
        return _publications(client, ids[:middle]) + _publications(client, ids[middle:])
    papers["rows"] = [{key: row.get(key) for key in METADATA} for row in papers["rows"]]
    batch = {"ids": ids, "papers": papers}
    for fmt in ("bibtex", "ris"):
        exported = client.tool("export_citations", ids=ids, format=fmt)
        if exported["truncated"] and len(ids) > 1:
            middle = len(ids) // 2
            return _publications(client, ids[:middle]) + _publications(client, ids[middle:])
        batch[fmt] = exported
    return [batch]


def capture_args(parser):
    parser.add_argument("--name", required=True, type=network_name)
    parser.add_argument("--seed", action="append", type=_graph_id, required=True, help="repeat for each public paper")
    parser.add_argument("--analysis", action="append", choices=VIEWS[1:],
                        help="additional graph ranking (default network_similar and important); fast similarity is always captured")
    parser.add_argument("--title-any", action="append", help="title term for depth-2 graph rankings; repeat for alternatives")
    parser.add_argument("--limit", type=int, default=12, help="rows per ranking (1–100)")
    parser.add_argument("--connect", nargs=2, type=_graph_id, action="append", metavar=("FROM", "TO"),
                        help="capture this public pair's citation paths; repeat for additional pairs")
    parser.add_argument("--output", type=Path, required=True, help="write a new bundle after validation")


def capture(opts):
    seeds = list(dict.fromkeys(opts.seed))
    if not 1 <= len(seeds) <= 500 or not 1 <= opts.limit <= 100:
        raise ValueError("capture needs 1–500 seed IDs and a row limit of 1–100")
    if opts.output.exists():
        raise ValueError("capture output already exists; choose a new filename")
    views = list(dict.fromkeys(opts.analysis or ("network_similar", "important")))
    if opts.title_any and not set(views) - {"references", "citations"}:
        raise ValueError("title filters apply to depth-2 graph rankings only")
    start_call(None, tool="capture-inciteful")
    client = Client()
    client.initialize()
    similar = client.tool("find_similar_papers", seeds=seeds, limit=opts.limit)
    resolved = list(dict.fromkeys(work(s["openalex_id"]) for s in similar["provenance"]["seeds"]))
    if not resolved or similar.get("diagnostics", {}).get("unresolved_seeds"):
        raise ValueError("Inciteful could not resolve every seed; check the paper identifiers")
    rankings = {"similar": similar}
    for view in views:
        args = {"seeds": resolved, "analysis": "similar" if view == "network_similar" else view, "limit": opts.limit}
        if opts.title_any and view not in ("references", "citations"):
            args["title_any"] = opts.title_any
        rankings[view] = client.tool("explore_citation_network", **args)
    connections = [client.tool("connect_papers", **{"from": a, "to": b}) for a, b in opts.connect or []]
    ids = dict.fromkeys(resolved)
    for result in [*rankings.values(), *connections]:
        ids.update((work(s["openalex_id"]), None) for s in result["provenance"]["seeds"])
        ids.update((row_id(row), None) for row in result["rows"])
    ordered = list(ids)
    batches = []
    for i in range(0, len(ordered), 8):
        batches.extend(_publications(client, ordered[i:i + 8]))
    network = {"name": opts.name, "seeds": resolved, "rankings": rankings, "connections": connections, "publications": batches}
    opts.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=opts.output.parent) as tmp:
        source = Path(tmp) / "source.json"
        source.write_text(compact({"format": FORMAT, "networks": [network]}) + "\n", encoding="utf-8")
        build(source, Path(tmp) / "index.sqlite")
        os.link(source, opts.output)
    return {"output": str(opts.output), "network": opts.name, "seeds": resolved, "captured_papers": len(ids),
            "views": list(rankings), "connections": len(connections)}
