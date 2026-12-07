"""Minimal, dependency-free MCP server over stdio (newline-delimited JSON-RPC 2.0).

Implements what mcpfs consumes: initialize, tools/list, tools/call, resources/list,
resources/read, resources/templates/list, the MCP Skills extension (skills/list)
and ping. Requests are served concurrently so one slow upstream never blocks other
files or tools on the mount.
"""

from __future__ import annotations

import json
import sys
import threading
import traceback
from concurrent.futures import ThreadPoolExecutor

from . import __version__
from .config import CONFIG
from .fetch import NotFound, Pending, UpstreamError, redact_credentials, start_call
from .resources import (
    TEMPLATES,
    ResourceNotFound,
    list_resources,
    list_skills,
    read_resource,
)
from .tools import TOOLS, Text, ToolInputError

SUPPORTED = ["2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05"]
SKILLS_EXT = "io.modelcontextprotocol/skills"
INSTRUCTIONS = (
    "Biological database mount: genes (MyGene/Ensembl), proteins (UniProt), variants (VEP, ClinVar, gnomAD), "
    "structures (PDB, AlphaFold), pathways (Reactome), compounds (PubChem), literature (PubMed). "
    "If a tool answers BIOMOUNT_PENDING, call it again with identical arguments after a few seconds."
)


class RpcError(Exception):
    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code


def log(*a):
    print("[biomount]", *(redact_credentials(str(x)) for x in a), file=sys.stderr, flush=True)


# ------------------------------------------------------------------ handlers


def _tool_error(message: str) -> dict:
    return {"isError": True, "content": [{"type": "text", "text": redact_credentials(message)}]}


def call_tool(name: str, arguments: dict, deadline: float | None) -> dict:
    tool = TOOLS.get(name)
    if tool is None:
        raise RpcError(-32602, f"unknown tool: {name}")
    ctx = start_call(deadline)
    try:
        args = dict(arguments or {})
        wrap_text = args.pop("with_provenance", False)
        if not isinstance(wrap_text, bool):
            raise ToolInputError("--with_provenance must be a boolean")
        out = tool.fn(args)
    except Pending as exc:
        return _tool_error(str(exc))
    except ToolInputError as exc:
        return _tool_error(f"invalid input: {exc}")
    except NotFound as exc:
        return _tool_error(f"not found: {exc}")
    except UpstreamError as exc:
        return _tool_error(f"upstream error: {exc}")
    except Exception as exc:  # noqa: BLE001
        log("tool", name, "crashed:", traceback.format_exc())
        return _tool_error(f"internal error: {exc!r}")
    if isinstance(out, Text):
        if not wrap_text:
            return {
                "content": [{"type": "text", "text": out.text}],
                "_meta": {"biomount/provenance": ctx.provenance()},
            }
        out = {"text": out.text, "mime_type": out.mime_type}
    out = {**out, "provenance": ctx.provenance()}
    return {
        "content": [{"type": "text", "text": json.dumps(out, ensure_ascii=False)}],
        "structuredContent": out,
    }


def handle(method: str, params: dict, client_version: list, *, snapshot=None, project=None) -> dict:
    if method == "initialize":
        requested = params.get("protocolVersion")
        version = requested if requested in SUPPORTED else SUPPORTED[0]
        client_version[0] = version
        instructions = INSTRUCTIONS
        if snapshot:
            instructions = f"Offline snapshot {snapshot.id}. Read {snapshot.prefix}evidence.json for records and manifest.json for source hashes."
        elif project:
            instructions = f"Read {project.prefix}evidence.json for this project's evidence records. " + INSTRUCTIONS
        return {
            "protocolVersion": version,
            "capabilities": {
                **({"tools": {"listChanged": False}} if not snapshot else {}),
                "resources": {"listChanged": False, "subscribe": False},
                # mcpfs indexes settings["directoryRead"] directly and panics if the key is absent.
                "extensions": {SKILLS_EXT: {"directoryRead": False}},
            },
            "serverInfo": {"name": "biomount", "title": "Biological databases", "version": __version__},
            "instructions": instructions,
        }
    if method == "ping":
        return {}
    if method == "tools/list":
        return {"tools": [] if snapshot else [t.schema() for t in TOOLS.values()]}
    if method == "tools/call":
        if snapshot:
            raise RpcError(-32601, "offline snapshot provides resources only")
        return call_tool(params.get("name", ""), params.get("arguments") or {}, CONFIG.deadline_s)
    if method == "resources/list":
        return {"resources": snapshot.list_resources() if snapshot else list_resources(project)}
    if method == "resources/templates/list":
        return {"resourceTemplates": [] if snapshot or project else TEMPLATES}
    if method == "resources/read":
        uri = params.get("uri", "")
        try:
            if snapshot:
                return snapshot.mcp_contents(uri)
            mime, text = read_resource(uri, start_call(CONFIG.deadline_s), project)
        except ResourceNotFound as exc:
            raise RpcError(-32002, f"resource not found: {exc}") from None
        except Pending as exc:
            raise RpcError(-32603, str(exc)) from None
        except (NotFound, UpstreamError) as exc:
            raise RpcError(-32603, f"upstream error: {exc}") from None
        except (OSError, ValueError) as exc:
            raise RpcError(-32603, str(exc)) from None
        return {"contents": [{"uri": uri, "mimeType": mime, "text": text}]}
    if method == "skills/list":
        return {"skills": snapshot.manifest["skills"] if snapshot else list_skills()}
    raise RpcError(-32601, f"method not found: {method}")


# ------------------------------------------------------------------ transport


def serve_stdio(*, snapshot=None, project=None) -> None:
    for stream in (sys.stdin, sys.stdout):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    out_lock = threading.Lock()
    pool = ThreadPoolExecutor(max_workers=max(4, CONFIG.workers), thread_name_prefix="biomount-rpc")
    client_version = [None]
    stdout = sys.stdout

    def send(msg: dict) -> None:
        data = json.dumps(msg, ensure_ascii=False, separators=(",", ":"))
        with out_lock:
            stdout.write(data + "\n")
            stdout.flush()

    def work(req: dict) -> None:
        reply = {"jsonrpc": "2.0", "id": req["id"]}
        try:
            reply["result"] = handle(req.get("method", ""), req.get("params") or {}, client_version,
                                     snapshot=snapshot, project=project)
        except RpcError as exc:
            reply["error"] = {"code": exc.code, "message": redact_credentials(str(exc))}
        except Exception as exc:  # noqa: BLE001
            log("request failed:", traceback.format_exc())
            reply["error"] = {"code": -32603, "message": redact_credentials(f"internal error: {exc!r}")}
        send(reply)

    mode = f"{len(TOOLS)} tools, {len(CONFIG.genes)} panel genes"
    if snapshot:
        mode = f"snapshot {snapshot.id}"
    elif project:
        mode = f"{len(TOOLS)} tools, project {project.name}"
    log(f"biomount {__version__} ready on stdio ({mode})")
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
        except json.JSONDecodeError:
            send({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}})
            continue
        if isinstance(req, list):  # batches are not used by mcpfs; answer each element
            for r in req:
                if isinstance(r, dict) and "id" in r and "method" in r:
                    pool.submit(work, r)
            continue
        if "method" not in req or "id" not in req:
            continue  # notification or a response to us; nothing to do
        if req["method"] in ("initialize", "ping", "tools/list", "resources/list", "skills/list",
                             "resources/templates/list"):
            work(req)  # cheap and order-sensitive: answer inline
        else:
            pool.submit(work, req)
    pool.shutdown(wait=True)
