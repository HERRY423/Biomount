"""MCP stdio server and shared read-only dispatch (newline-delimited JSON-RPC 2.0).

Implements what mcpfs consumes: initialize, tools/list, tools/call, resources/list,
resources/read, resources/templates/list, the MCP Skills extension (skills/list)
and ping. Requests are served concurrently so one slow upstream never blocks other
files or tools on the mount.
"""

from __future__ import annotations

import json
import sys
import threading
from contextlib import contextmanager
from contextvars import copy_context
from time import monotonic

from . import policy, tool_views
import traceback
from concurrent.futures import CancelledError, ThreadPoolExecutor

from . import __version__
from .config import CONFIG
from .fetch import LocalMiss, NotFound, Pending, UpstreamError, redact_credentials, request_cancelled, start_call
from .resources import (
    DYNAMIC_TEMPLATES,
    TEMPLATES,
    ResourceNotFound,
    change_token, list_resources, resource_kind, resource_page, subscribable, ttl_ms,
    list_skills, scoped_uri,
    read_dynamic_resource, read_resource, resource_metadata,
)
from .tools import TOOLS, Text, ToolInputError

SUPPORTED = ["2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05"]
SKILLS_EXT = "io.modelcontextprotocol/skills"
VERIFICATION_SKILL = "skill://evidence-verification/SKILL.md"
SLOW_TOOLS = frozenset({"variant_annotate", "gnomad_variant", "gnomad_constraint", "clinvar_search", "pubmed_search"})
GENERAL_TOOLS = frozenset(name for name, tool in TOOLS.items() if not tool.local_only)
INSTRUCTIONS = (
    "Trace research claims to source records. Start with gene_lookup or clinvar_search. "
    "Use view=compact for a preview and with_provenance for sources. "
    "Follow nextCursor when present. For a synchronous BIOMOUNT_PENDING result, retry after retry_after_s seconds."
)


class RpcError(Exception):
    def __init__(self, code: int, message: str, data=None):
        super().__init__(message)
        self.code = code
        self.data = data


def log(*a):
    if CONFIG.restricted:
        return
    print("[biomount]", *(redact_credentials(str(x)) for x in a), file=sys.stderr, flush=True)


# ------------------------------------------------------------------ handlers


def _tool_error(message: str) -> dict:
    return {"isError": True, "content": [{"type": "text", "text": redact_credentials(message)}]}


def call_tool(name: str, arguments: dict, deadline: float | None, project=None) -> dict:
    with policy.mount(project=project):
        return _call_tool(name, arguments, deadline, project)


def _call_tool(name, arguments, deadline, project):
    from .evidence_session import record_tool
    result = _execute_tool(name, arguments, deadline, project)
    try:
        return record_tool(name, arguments, result)
    except (OSError, ValueError, TypeError, RecursionError):
        return _tool_error("could not record session evidence")


def _execute_tool(name, arguments, deadline, project):
    tool = TOOLS.get(name)
    if tool is None:
        raise RpcError(-32602, f"unknown tool: {name}")
    ctx = start_call(deadline, tool=name)
    try:
        args = dict(arguments or {})
        if args.keys() & {"mode", "privacy", "input_class", "allow_public_ids", "sample_derived", "project"}:
            raise ToolInputError("egress policy is fixed at mount time")
        if project is not None and "build" in tool.properties:
            args.setdefault("build", project.assembly)
        if project is not None and name.startswith("literature_") and args.get("network") not in project.literature:
            raise LocalMiss("The project did not select this literature network.")
        rna = "study" in tool.properties
        if project is not None and rna:
            if args.get("study") not in project.transcriptomes:
                raise LocalMiss("The project did not select this RNA study.")
            if args.get("build") != project.assembly:
                raise ToolInputError("RNA assembly must match the project")
        if project is not None and name.startswith("spatial_"):
            if args.get("section") not in project.spatial:
                raise LocalMiss("The project did not select this spatial section.")
            if args.get("build") != project.assembly:
                raise ToolInputError("spatial assembly must match the project")
        wrap_text = args.pop("with_provenance", False)
        if not isinstance(wrap_text, bool):
            raise ToolInputError("--with_provenance must be a boolean")
        view = args.pop("view", "full")
        if view not in ("full", "compact") or (view == "compact" and
                (name in tool_views.TEXT_ONLY or args.get("format") == "tsv")):
            raise ToolInputError("--view compact requires JSON output")
        out = tool.fn(args)
    except CancelledError:
        raise
    except Pending as exc:
        return {**_tool_error(str(exc)), "_meta": {"biomount/status": "pending",
                "retry_after_s": exc.retry_after_s, "sources": exc.sources}}
    except policy.PolicyDenied as exc:
        return {**_tool_error(str(exc)), "_meta": {"biomount/status": "policy_denied",
                "mode": exc.mode, "input_class": exc.input_class}}
    except LocalMiss as exc:
        meta = {"biomount/status": "local_miss"}
        if exc.coverage is not None:
            meta["biomount/coverage"] = exc.coverage
        return {**_tool_error(str(exc)), "_meta": meta}
    except ToolInputError as exc:
        return _tool_error(f"invalid input: {exc}")
    except NotFound as exc:
        return _tool_error(f"not found: {exc}")
    except UpstreamError as exc:
        return _tool_error(f"upstream error: {exc}")
    except Exception as exc:  # noqa: BLE001
        log("tool", name, "crashed:", traceback.format_exc())
        return _tool_error(f"internal error: {exc!r}")
    provenance = ctx.provenance()
    sample_result = ((rna and (project is None or bool(project.sample_derived)))
                     or (name.startswith("spatial_") and project is not None and bool(project.sample_derived)))
    if sample_result:
        provenance["contains_sample_data"] = True
    if isinstance(out, Text):
        if not wrap_text:
            return {
                "content": [{"type": "text", "text": out.text}],
                "structuredContent": {"text": out.text, "mime_type": out.mime_type},
                "_meta": {"biomount/provenance": provenance},
            }
        out = {"text": out.text, "mime_type": out.mime_type}
    if view == "compact":
        out = tool_views.compact(name, out, provenance, project)
        if wrap_text:
            out["provenance"] = provenance
    else:
        out = {**out, "provenance": provenance}
    if sample_result:
        out["contains_sample_data"] = True
    return {
        "content": [{"type": "text", "text": json.dumps(out, ensure_ascii=False)}],
        "structuredContent": out,
    }


_BASELINE_PENDING = object()


class Subscriptions:
    """A session owns its URI interests and sends changes on its own stdio transport."""

    def __init__(self, project, send):
        self.project = project
        self.send = send
        self.watched = {}
        self.lock = threading.Lock()
        self.closed = threading.Event()
        self.thread = None

    def change(self, uri, subscribe):
        if not isinstance(uri, str):
            raise RpcError(-32602, "expected a resource URI")
        if not subscribable(uri, self.project):
            raise RpcError(-32002, "resource not found")
        kind = resource_kind(uri, self.project)
        if not subscribe:
            with self.lock:
                self.watched.pop(uri, None)
            return {}
        if kind == "immutable":
            return {}
        pending = (kind, _BASELINE_PENDING)
        with self.lock:
            if uri in self.watched:
                return {}
            self.watched[uri] = pending
        try:
            baseline = change_token(kind, self.project)
        except Exception:
            with self.lock:
                if self.watched.get(uri) is pending:
                    self.watched.pop(uri)
            raise
        with self.lock:
            if self.watched.get(uri) is not pending:
                return {}
            self.watched[uri] = (kind, baseline)
            if self.thread is None:
                self.thread = threading.Thread(target=copy_context().run, args=(self._poll,),
                                               name="biomount-subscriptions", daemon=True)
                self.thread.start()
        return {}

    def _poll(self):
        while not self.closed.wait(0.25):
            with self.lock:
                watched = {uri: item for uri, item in self.watched.items() if item[1] is not _BASELINE_PENDING}
            samples = {}
            for kind in {entry[0] for entry in watched.values()}:
                try:
                    samples[kind] = change_token(kind, self.project)
                except (OSError, ValueError, KeyError):
                    continue
            for uri, entry in watched.items():
                kind, old = entry
                if kind not in samples or old == samples[kind]:
                    continue
                with self.lock:
                    # A replacement registration may have exactly the same baseline.
                    if self.watched.get(uri) is not entry:
                        continue
                    self.watched[uri] = (kind, samples[kind])
                try:
                    self.send({"jsonrpc": "2.0", "method": "notifications/resources/updated", "params": {"uri": uri}})
                except BrokenPipeError:
                    return

    def close(self):
        self.closed.set()
        if self.thread:
            self.thread.join()


def _check_dynamic(snapshot, project, live=False):
    if (policy.current().mode != "offline" or CONFIG.l0_snapshot
            or (policy.current().project_bound and project is None)):
        raise ValueError("--dynamic requires offline mode and an explicit scope for bound projects")
    if snapshot is not None:
        from .snapshots import Snapshot
        from .workspace import Workspace
        if live or project is not None or not isinstance(snapshot, (Snapshot, Workspace)):
            raise ValueError("--dynamic requires one frozen snapshot or workspace")


def handle(method: str, params: dict, client_version: list, *, snapshot=None, project=None, subscriptions=None,
           dynamic=False) -> dict:
    if dynamic:
        _check_dynamic(snapshot, project)
    with policy.mount(project=project):
        return _handle(method, params, client_version, snapshot, project, subscriptions, dynamic)


def _handle(method, params, client_version, snapshot, project, subscriptions, dynamic):
    if getattr(snapshot, "code_mode", False):
        return snapshot.handle_bus(method, params, client_version, subscriptions=subscriptions)
    if hasattr(snapshot, "handle_bus"):
        return snapshot.handle_bus(method, params, client_version)
    compiler = getattr(snapshot, "report_compiler", None)
    if method == "initialize":
        requested = params.get("protocolVersion")
        version = requested if requested in SUPPORTED else SUPPORTED[0]
        client_version[0] = version
        instructions = INSTRUCTIONS
        if snapshot:
            instructions = f"Frozen evidence {snapshot.id}. Read {snapshot.prefix}{snapshot.entrypoint} for the evidence index."
            if compiler:
                instructions += (" Inspect list_claims, run evaluate_claims, then report_template and verify_report. "
                                 "A failed predicate is a valid result. A draft_claim proposal needs human review.")
                if hasattr(snapshot, "watch_summary"):
                    instructions += " Use watch_check for startup coverage and review leads."
        elif CONFIG.restricted:
            instructions = (f"{policy.current().mode} mount. BIOMOUNT_LOCAL_MISS means missing local coverage. "
                            "BIOMOUNT_POLICY_DENIED means this mount forbids the request.")
        elif project:
            instructions = f"Read {project.prefix}evidence.json for this project's evidence records. " + INSTRUCTIONS
        return {
            "protocolVersion": version,
            "capabilities": {
                **({"tools": {"listChanged": False}} if not snapshot or compiler else {}),
                "resources": {"listChanged": False, "subscribe": not (snapshot or dynamic)},
                # mcpfs indexes settings["directoryRead"] directly and panics if the key is absent.
                "extensions": {SKILLS_EXT: {"directoryRead": False}},
            },
            "serverInfo": {"name": "biomount", "title": "Biomount evidence review", "version": __version__},
            "instructions": instructions,
        }
    if method == "ping":
        return {}
    if method == "tools/list":
        if compiler:
            from .verification_tools import schemas
            if params.get("cursor") is not None:
                raise RpcError(-32602, "invalid tool cursor")
            return {"tools": schemas(snapshot)}
        if snapshot:
            return {"tools": []}
        # Keep discovery pages bounded. Put the selected project's expression tools first.
        expression_first = bool(project and (project.spatial or project.transcriptomes))
        cursor = params.get("cursor")
        following = "general-v1" if expression_first else "spatial-v1"
        if cursor is not None and cursor != following:
            raise RpcError(-32602, "invalid tool cursor")
        expression_page = expression_first if cursor is None else not expression_first
        return {"tools": [t.schema() for t in TOOLS.values()
                          if ("study" in t.properties or "section" in t.properties) == expression_page],
                **({"nextCursor": following} if cursor is None else {})}
    if method == "tools/call":
        if not snapshot and (not isinstance(params.get("name"), str) or not isinstance(params.get("arguments", {}), dict)):
            raise RpcError(-32602, "expected a tool name and argument object")
        if compiler:
            from .verification_tools import call, schemas
            name = params.get("name")
            if not any(name == schema["name"] for schema in schemas(snapshot)):
                raise RpcError(-32601, "unknown workspace tool")
            return call(snapshot, name, params.get("arguments", {}))
        if snapshot:
            raise RpcError(-32601, "offline snapshot provides resources only")
        return _call_tool(params.get("name", ""), params.get("arguments") or {}, CONFIG.deadline_s, project)
    if method == "resources/list":
        try:
            if dynamic and (snapshot or project):
                if params.get("cursor") is not None:
                    raise ValueError("unexpected dynamic cursor")
                name = snapshot.entrypoint if snapshot else "project.json"
                return {"resources": [{"uri": (snapshot or project).prefix + name, "name": name}]}
            if snapshot and getattr(snapshot, "has_review", False):
                return snapshot.resource_page(params.get("cursor"))
            if snapshot or project:
                return {"resources": snapshot.list_resources() if snapshot else list_resources(project)}
            return resource_page(params.get("cursor"), dynamic=dynamic)
        except ValueError as exc:
            raise RpcError(-32602, str(exc)) from None
    if method == "resources/templates/list":
        if dynamic and (snapshot or project):
            return {"resourceTemplates": [{**r, "description": "Only genes in this project or current snapshot."}
                                          for r in TEMPLATES]}
        return {"resourceTemplates": DYNAMIC_TEMPLATES if dynamic else [] if snapshot or project else TEMPLATES}
    if method in ("resources/subscribe", "resources/unsubscribe"):
        if snapshot or dynamic or subscriptions is None:
            raise RpcError(-32601, "resource subscriptions unavailable on this transport")
        return subscriptions.change(params.get("uri"), method == "resources/subscribe")
    if method == "resources/read":
        uri = params.get("uri", "")
        if not isinstance(uri, str):
            raise RpcError(-32602, "expected a resource URI")
        try:
            if compiler and uri == VERIFICATION_SKILL:
                # Runtime instructions have their own digest. Adding files to
                # either previously frozen manifest would invalidate its ID.
                mime, text = read_resource(uri, None)
                return {"contents": [{"uri": uri, "mimeType": mime, "text": text}],
                        "ttlMs": ttl_ms("immutable"), "_meta": {"biomount": resource_metadata(uri)}}
            target = scoped_uri(uri, project, snapshot) if dynamic and (snapshot or project) else uri
            if snapshot:
                attrs = resource_metadata(uri, snapshot=snapshot)
                result = snapshot.mcp_contents(target)
                if uri != target:
                    result["contents"][0]["uri"] = uri
                return {**result, "ttlMs": ttl_ms("immutable"), "_meta": {"biomount": attrs}}
            ctx = start_call(CONFIG.deadline_s)
            details = {}
            if dynamic and not project:
                mime, text, details = read_dynamic_resource(uri, ctx)
            else:
                mime, text = read_resource(target, ctx, project)
            attrs = resource_metadata(uri, project=project, catalog_digest=ctx.data_versions.get("gene_catalog_sha256"),
                                      assembly=ctx.data_versions.get("reference_assembly"))
            attrs.update(details)
        except ResourceNotFound as exc:
            raise RpcError(-32002, f"resource not found: {exc}") from None
        except policy.PolicyDenied as exc:
            raise RpcError(-32003, str(exc), {"status": "policy_denied", "mode": exc.mode,
                                             "input_class": exc.input_class}) from None
        except LocalMiss as exc:
            raise RpcError(-32002, str(exc), {"status": "local_miss"}) from None
        except Pending as exc:
            raise RpcError(-32603, str(exc), {"status": "pending", "retry_after_s": exc.retry_after_s,
                                             "sources": exc.sources}) from None
        except (NotFound, UpstreamError) as exc:
            raise RpcError(-32603, f"upstream error: {exc}") from None
        except (OSError, ValueError) as exc:
            raise RpcError(-32603, str(exc)) from None
        return {"contents": [{"uri": uri, "mimeType": mime, "text": text}],
                "_meta": {"biomount": attrs}, "ttlMs": ttl_ms(resource_kind(target, project))}
    if method == "skills/list":
        if compiler:
            return {"skills": [s for s in list_skills() if s["uri"] == VERIFICATION_SKILL]}
        return {"skills": snapshot.manifest["skills"] if snapshot else list_skills()}
    raise RpcError(-32601, f"method not found: {method}")


# ------------------------------------------------------------------ transport


def task_listing(page):
    """Decorate fresh data tool schemas only for a negotiated task session."""
    for tool in page["tools"]:
        if tool["name"] in GENERAL_TOOLS:
            tool["execution"] = {"taskSupport": "optional"}
            # Avoid repeating the display name when it is just the tool id.
            if tool.get("title", "").lower().replace(" ", "_") == tool["name"]:
                del tool["title"]
    return page


def valid_progress_token(token):
    return ((type(token) is int and abs(token) < 2**53)
            or (isinstance(token, str) and 0 < len(token) <= 256 and token.isprintable()))


class _Progress:
    """One timer per stdio session. Elapsed ticks never extend the server deadline."""

    def __init__(self, send, interval=1.0, *, output_lock=None):
        self.output_lock = output_lock or threading.Lock()
        self.send, self.interval = send, interval
        self.active = {}
        self.changed = threading.Condition()
        self.closed = False
        self.thread = None

    @contextmanager
    def track(self, req):
        params = req.get("params")
        meta = params.get("_meta") if isinstance(params, dict) else None
        token = meta.get("progressToken") if isinstance(meta, dict) else None
        if req.get("method") not in ("resources/read", "tools/call") or not valid_progress_token(token):
            yield
            return
        key = object()
        with self.changed:
            first = not self.active
            self.active[key] = token, monotonic() + self.interval, 0, request_cancelled.get()
            if self.thread is None:
                self.thread = threading.Thread(target=self._run, name="biomount-progress", daemon=True)
                self.thread.start()
            elif first:
                self.changed.notify()
        try:
            yield
        finally:
            # The writer rechecks membership while holding the output lock.
            with self.changed:
                del self.active[key]

    def _run(self):
        while True:
            with self.changed:
                if self.closed:
                    return
                if not self.active:
                    self.changed.wait()
                    continue
                delay = min(t for _, t, _, _ in self.active.values()) - monotonic()
                if delay > 0:
                    self.changed.wait(delay)
                    continue
                now, ready = monotonic(), []
                for key, (token, due, n, flag) in self.active.items():
                    if now >= due:
                        self.active[key] = token, now + self.interval, n + 1, flag
                        ready.append((key, token, n + 1, flag))
            # A slow reader must not block registration or cancellation. Final
            # responses share this output lock so progress cannot overtake them.
            for key, token, n, flag in ready:
                with self.output_lock:
                    with self.changed:
                        if self.closed or key not in self.active or (flag and flag.is_set()):
                            continue
                    try:
                        self.send({"jsonrpc": "2.0", "method": "notifications/progress",
                                   "params": {"progressToken": token, "progress": n, "message": "Processing"}})
                    except (OSError, ValueError):
                        return

    def close(self):
        with self.changed:
            self.closed = True
            self.changed.notify()
        if self.thread:
            self.thread.join()


def serve_stdio(*, snapshot=None, project=None, live=False, dynamic=False, full_catalog=False) -> None:
    from . import advisory_store
    from .local import catalog, pin_sources
    from contextlib import nullcontext
    if dynamic:
        _check_dynamic(snapshot, project, live)
    if snapshot and live:
        raise ValueError("--live cannot follow updates on a snapshot or workspace")
    sources = nullcontext()
    data_lookup = not snapshot or getattr(snapshot, "lookup", False)
    if data_lookup:
        sources = catalog.pin(follow_updates=True) if live else pin_sources(("GRCh37", "GRCh38"))
    feeds = nullcontext() if not data_lookup or project or live or dynamic else advisory_store.pin()
    with policy.mount(project=project), sources, feeds:
        _serve(snapshot, project, dynamic, full_catalog=full_catalog)


def _serve(snapshot, project, dynamic, *, full_catalog=False):
    from .mcp_review import ReviewForms
    from .mcp_tasks import CAPABILITIES, Tasks
    from .local import vep
    startup = None
    code = getattr(snapshot, "code_mode", False)
    strict_input = code or getattr(snapshot, "strict_input", False)
    if strict_input:
        from .predicate_core import _decode as parse_request
    else:
        parse_request = json.loads
    data_lookup = not snapshot or code and snapshot.lookup
    if data_lookup and not dynamic and (project is None or project.variants):
        assemblies = (project.assembly,) if project else ("GRCh37", "GRCh38")
        startup = threading.Thread(target=copy_context().run, args=(vep.prewarm, assemblies),
                                   name="biomount-vep-prewarm", daemon=True)
        startup.start()
    if CONFIG.restricted and data_lookup and not dynamic:
        from .local_knowledge import prepare
        prepare()
    for stream in (sys.stdin, sys.stdout):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    out_lock = threading.RLock()
    slots = max(4, CONFIG.workers)
    slow_slots = slots // 2
    slow_pool = ThreadPoolExecutor(max_workers=slow_slots, thread_name_prefix="biomount-rpc-upstream")
    pool = ThreadPoolExecutor(max_workers=slots - slow_slots, thread_name_prefix="biomount-rpc")
    client_version = [None]
    stdout = sys.stdout

    def send(msg: dict) -> None:
        data = json.dumps(msg, ensure_ascii=False, separators=(",", ":"))
        with out_lock:
            stdout.write(data + "\n")
            stdout.flush()

    # Study, section and literature-network adapters are opt-in. The same
    # allowlist gates discovery and invocation, including manually named calls.
    focused = not (full_catalog or snapshot or project)
    enabled = GENERAL_TOOLS if focused else TOOLS.keys()
    from . import evidence_session
    active = evidence_session._ACTIVE.get() if not snapshot else None
    session_tools = []
    if active is not None and not active.public:
        from . import session_proposals
        session_tools = session_proposals.schemas()
    session_names = {t["name"] for t in session_tools}
    reviews = ReviewForms(send)
    if code:
        snapshot.reviews = reviews
    tasks = Tasks(send, output_lock=out_lock)
    subscriptions = Subscriptions(project, send)
    progress = _Progress(send, output_lock=out_lock)
    pending, pending_lock = {}, threading.Lock()

    def work(req: dict, flag=None) -> None:
        token = request_cancelled.set(flag)
        try:
            if flag is None or not flag.is_set():
                respond(req, flag)
        finally:
            request_cancelled.reset(token)
            if flag is not None:
                with pending_lock:
                    pending.pop(req["id"], None)

    def task_session():
        return client_version[0] == "2025-11-25" and (not snapshot or code)

    def respond(req, flag):
        reply = {"jsonrpc": "2.0", "id": req["id"]}
        try:
            method, params = req.get("method"), req.get("params", {})
            if not isinstance(method, str) or not isinstance(params, dict):
                raise RpcError(-32602, "expected a method and parameter object")
            name = params.get("name")
            if method == "tools/call" and focused and (not isinstance(name, str) or name not in enabled and name not in session_names):
                raise RpcError(-32602, "tool unavailable in the default catalog")
            if method == "tools/list" and focused and params.get("cursor") is not None:
                raise RpcError(-32602, "invalid tool cursor")
            if method == "initialize" and client_version[0] is not None:
                raise RpcError(-32600, "already initialized")
            supports_tasks = task_session()
            if supports_tasks and method == "tools/call" and "task" in params:
                args = params.get("arguments", {})
                if not isinstance(name, str) or name not in (("epistemic_exec",) if code else GENERAL_TOOLS):
                    raise RpcError(-32601, "task execution unavailable for this tool")
                if not isinstance(args, dict):
                    raise RpcError(-32602, "expected an argument object")
                # The task manager supplies a separate cancellation flag at expiry.
                # Do not apply the tiny synchronous mount deadline to task work.
                with out_lock:
                    reply["result"] = tasks.create(params, lambda: (
                        snapshot.call(name, args, asynchronous=True) if code else call_tool(name, args, None, project)))
                    send(reply)
                return
            if method == "tools/call" and isinstance(name, str) and name in session_names:
                if "task" in params:
                    raise RpcError(-32602, "session reviews are synchronous")
                reply["result"] = session_proposals.call(active, name, params.get("arguments", {}), reviews)
            elif method.startswith("tasks/"):
                if not supports_tasks:
                    raise RpcError(-32601, "tasks unavailable on this connection")
                reply["result"] = tasks.handle(method, params)
            else:
                with progress.track(req):
                    result = handle(method, params, client_version, snapshot=snapshot, project=project,
                                    subscriptions=subscriptions, dynamic=dynamic)
                    if method == "initialize":
                        if task_session():
                            result["capabilities"]["tasks"] = CAPABILITIES
                            result["instructions"] += " Use task={} for slow tools marked taskSupport=optional."
                        if session_tools:
                            result["instructions"] += (" Use the evidence handle in tool metadata with session_fields. "
                                "propose_claim requires client confirmation to register a private local claim.")
                        if session_tools or getattr(snapshot, "report_compiler", None) or code and snapshot.interactive:
                            reviews.negotiate(client_version[0], params.get("capabilities"))
                    elif method == "tools/list" and code and supports_tasks:
                        result["tools"][1]["execution"] = {"taskSupport": "optional"}
                    elif method == "tools/list" and not snapshot:
                        if focused:
                            result = {"tools": [t for t in result["tools"] if t["name"] in enabled]}
                        if supports_tasks:
                            task_listing(result)
                        if session_tools and params.get("cursor") is None:
                            result["tools"].extend(session_tools)
                    elif method == "tools/call" and name == "draft_claim" and reviews.version:
                        result = reviews.review(result, snapshot.report_compiler)
                    reply["result"] = result
        except CancelledError:
            if flag is not None and flag.is_set():
                return
            reply["error"] = {"code": -32603, "message": "operation interrupted"}
        except RpcError as exc:
            reply["error"] = {"code": exc.code, "message": redact_credentials(str(exc))}
            if exc.data is not None:
                reply["error"]["data"] = exc.data
        except Exception as exc:  # noqa: BLE001
            log("request failed:", traceback.format_exc())
            reply["error"] = {"code": -32603, "message": redact_credentials(f"internal error: {exc!r}")}
        with out_lock:
            if flag is None or not flag.is_set():
                send(reply)

    def dispatch(req):
        if not isinstance(req, dict):
            return
        if "method" not in req:
            reviews.receive(req)
            return
        method = req["method"]
        params = req.get("params") if isinstance(req.get("params"), dict) else {}
        if "id" not in req:
            target = params.get("requestId")
            if method == "notifications/cancelled" and type(target) in (str, int):
                with pending_lock:
                    flag = pending.get(target)
                    if flag is not None:
                        flag.set()
            return
        if type(req["id"]) not in (str, int):
            send({"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "invalid request id"}})
            return
        with pending_lock:
            duplicate = req["id"] in pending
        if duplicate:
            send({"jsonrpc": "2.0", "id": None, "error": {"code": -32600, "message": "duplicate active id"}})
            return
        if ((method == "tools/call" and "task" in params and task_session())
                or method in ("initialize", "ping", "tools/list", "resources/list", "skills/list",
                              "resources/templates/list", "resources/subscribe", "resources/unsubscribe",
                              "tasks/list", "tasks/get", "tasks/cancel")):
            work(req)
            return
        slow_tool = method == "tasks/result" or (method == "tools/call" and isinstance(params.get("name"), str)
                                                and (params["name"] in SLOW_TOOLS or params["name"] in ("draft_claim", "propose_claim")))
        slow_resource = method == "resources/read" and not snapshot and str(params.get("uri")).startswith(
            ("bio://gene/", "bio://project/", "bio://about/releases.json"))
        # Keep cancelled queue entries counted until a worker consumes them.
        # Otherwise an input stream of submit/cancel pairs can grow unbounded.
        with pending_lock:
            full = len(pending) >= max(64, slots * 8)
            if not full:
                flag = pending[req["id"]] = threading.Event()
        if full:
            send({"jsonrpc": "2.0", "id": req["id"], "error": {"code": -32001, "message": "server busy"}})
            return
        (slow_pool if slow_tool or slow_resource else pool).submit(copy_context().run, work, req, flag)

    mode = f"{len(enabled)} tools, {len(CONFIG.genes)} panel genes"
    if snapshot:
        mode = snapshot.prefix.rstrip("/")
    elif project:
        mode = f"{len(TOOLS)} tools, project {project.name}"
    log(f"biomount {__version__} ready on stdio ({mode})")
    try:
        for line in sys.stdin:
            line = line.strip()
            if not line:
                continue
            try:
                if strict_input and len(line) > 1 << 20:
                    raise ValueError("oversized request")
                req = parse_request(line)
            except (ValueError, RecursionError):
                send({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}})
                continue
            if isinstance(req, list):  # batches are not used by mcpfs; answer each element
                for r in req:
                    dispatch(r)
            else:
                dispatch(req)
    finally:
        reviews.close()
        tasks.close()
        subscriptions.close()
        slow_pool.shutdown(wait=True)
        pool.shutdown(wait=True)
        progress.close()
        if startup:
            startup.join()
        if data_lookup:
            vep.stop_workers()
