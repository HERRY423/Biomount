"""Two MCP primitives. A program is bounded declarative data, never executable source."""

from contextlib import nullcontext
import json
from types import SimpleNamespace

from . import __version__, batch_delta, execution, methodology, policy

NAMES = ("schema_search", "epistemic_exec")
_READS = ("list_claims", "evaluate_claims", "report_template", "verify_report", "watch_check")
_USAGE = {
    "screen": "name from the host list. Read a fixed radar or native pack summary verified at startup.",
    "lookup": "name, arguments. Discover names with lookup and exact arguments with lookup/NAME.",
    "fields": "handle, optional search substring and offset. Find matching scalar paths across a private capture.",
    "propose": "id, tests [{handle, path, op, value}], optional join. Requires a human form on stdio.",
    "tables": "List public table handles, columns and complete row counts.",
    "claims": "Optional ids, up to 32, or a compact status summary.",
    "batch": 'table, rule, optional bh, checks and limit. Example rule ["all",["<","padj",0.05],[">","log2fc",1]].',
    "assess": "checks array. Each check is replication(table,donor,condition,model) or direction(left,right).",
    "report": "template Markdown/AST, optional bindings and include_markdown (default true). @val:x @status:x @table:x. Only slots are checked.",
    "query": "expression array. Query a pinned evidence cache without expanding a graph.",
    "triage": "Optional limit and budget. Return counts and a small advisory preview.",
    "workspace": "name and arguments. Use workspace/NAME for the exact schema.",
    "daemon": "uri for a resource on the host-pinned local daemon. Control commands are unavailable.",
    "receive": "card, message. Verify and join the signed A2A parts. Inspect authorized and group status.",
    "decision": "proposition. Check current aggregate admissibility before using a prior receipt.",
    "conflicts": "List adjudications. Optional limit (1..20) and cursor from next_cursor.",
    "witnesses": "proposition, optional status, limit and cursor. Locate dissent, then request evidence by member.",
    "audit": "member. Recheck full table bytes and the declared BH family against the host public lock.",
    "evidence": "member. Return the signed fact summary with its current decision.",
    "envelope": "id for a legacy lock-bound claim handoff.",
    "accept": "envelope. Apply a pinned legacy receiver policy.",
}


def _object(properties):
    return dict(type="object", properties=properties, required=list(properties), additionalProperties=False)


def _statement(name):
    """Expand only the selected operation. Keep tools/list independent of the adapter catalog."""
    text, obj, array = {"type": "string"}, {"type": "object"}, {"type": "array"}
    boolean, offset = {"type": "boolean"}, {"type": "integer", "minimum": 0}
    page = {"cursor": obj, "limit": {"type": "integer", "minimum": 1, "maximum": 20}}
    args = {
        "lookup": ({"name": text}, {"arguments": obj}),
        "fields": ({"handle": text}, {"search": text, "offset": offset}),
        "propose": ({"id": text, "tests": {**array, "minItems": 1, "maxItems": 8}}, {"join": text}),
        "tables": ({}, {}), "claims": ({}, {"ids": {**array, "items": text, "minItems": 1, "maxItems": 32}}),
        "batch": ({"table": text, "rule": array},
                  {"bh": boolean, "checks": array, "limit": {**offset, "maximum": 10}}),
        "assess": ({"checks": array}, {}),
        "report": ({"template": {"type": ["string", "object"]}}, {"bindings": obj, "include_markdown": boolean}),
        "query": ({"expression": array}, {}),
        "triage": ({}, {"policy": obj, "limit": {**offset, "maximum": 10}, "budget": {"type": "number"}, "cursor": obj}),
        "screen": ({"name": text}, {}),
        "workspace": ({"name": text}, {"arguments": obj}),
        "daemon": ({"uri": text}, {}), "receive": ({"card": obj, "message": obj}, {}),
        "decision": ({"proposition": text}, {}), "conflicts": ({}, page),
        "witnesses": ({"proposition": text}, {**page, "status": text}),
        "audit": ({"member": text}, {}),
        "evidence": ({"member": text}, {}), "envelope": ({"id": text}, {}), "accept": ({"envelope": obj}, {}),
    }
    required, optional = args[name]
    schema = _object({"op": {"const": name}, **required})
    schema["properties"].update(optional)
    return schema


def _schemas(writes, external, operations):
    names = {"type": "array", "items": {"type": "string"}}
    discovery = {"type": "object", "additionalProperties": False,
                 "properties": {"operations": names, "op": {"type": "string"}, "arguments": {"type": "string"},
                                "names": names, "schema": {"type": "object"}},
                 "oneOf": [{"required": ["operations"]}, {"required": ["op", "arguments"]}]}

    def tool(name, field, spec, description, mutates=False, open_world=False):
        results = {"type": "array", "minItems": 1, "maxItems": 1 if name == NAMES[0] else 15,
                   "items": discovery if name == NAMES[0] else {"type": "object"}}
        return dict(name=name, description=description, inputSchema=_object({field: spec}),
                    outputSchema=_object({"results": results}),
                    annotations=dict(readOnlyHint=not mutates, destructiveHint=False,
                                     idempotentHint=not mutates and not open_world, openWorldHint=open_world))
    return [
        tool(NAMES[0], "domain", dict(type="string", maxLength=100),
             "Discover operations with domain=all, an operation name, or lookup/NAME or workspace/NAME."),
        tool(NAMES[1], "script", dict(type="array", minItems=1, maxItems=15, items=dict(type="object",
             properties={"op": dict(type="string", enum=sorted(operations))}, required=["op"])),
             'Run ordered JSON statements such as [{"op":"tables"}]. No arbitrary source, files or SQL. '
             "Use one call for capture, interactive reviews or receipt. Check authorized before acting.",
             writes, external),
    ]


def _result(response):
    if response.get("isError"):
        # Preserve actionable data adapter error codes, never raw upstream error text.
        content = response.get("content", [{}])[0].get("text", "")
        code = next((c for c in ("BIOMOUNT_LOCAL_MISS", "BIOMOUNT_POLICY_DENIED", "BIOMOUNT_PENDING")
                     if c in content), None)
        raise ValueError(code or "underlying operation refused")
    result = response.get("structuredContent")
    if not isinstance(result, dict):
        raise ValueError("expected structured evidence")
    meta = response.get("_meta", {}).get("biomount/evidence")
    return {"value": result, "evidence": meta} if meta else result


class CodeChannel:
    """Fixed host capabilities. A script can neither add sources nor change trust roots."""

    prefix = "Biomount Code Mode"
    code_mode = True

    def __init__(self, *, review=None, previous=None, lookup=False, capture=None, workspace=None,
                 cache=None, receiver=None, legacy=None, daemon=None, project=None, a2a=None, screens=None):
        from . import server, session_review
        self.operations = set()
        self.screens = {}
        if screens:
            if lookup or capture or daemon or project or a2a:
                raise ValueError("screens require offline stdio without external sources")
            self.operations.add("screen")
            self.screens = {k: json.dumps(v, allow_nan=False) for k, v in screens.items()}
        self.lookup, self.project = lookup, project
        self.capture, self.workspace, self.cache = capture, workspace, cache
        self.receiver, self.legacy, self.daemon = receiver, legacy, daemon
        self.a2a = a2a
        if a2a is not None and (not receiver or a2a.replica is not receiver):
            raise ValueError("A2A and MCP must share one host-controlled replica")
        self.reviews = SimpleNamespace(version=None)
        self.previous, self.review = None, None
        if lookup:
            self.operations.add("lookup")
        if capture is not None:
            if not lookup or capture.public:
                raise ValueError("capture requires a private local lookup channel")
            self.operations.update(("fields", "propose"))
        if review is not None:
            self.review = session_review.load(review.path, review.pin)
            if not self.review.config["public"]:
                raise ValueError("only public editions may be mounted")
            self._columns = batch_delta.Columns(self.review)
            if any(e["kind"] in ("table", "anndata-var") and e.get("evidence_type") != "in_silico_prior"
                   for e in self.review.events):
                self.operations.update(("tables", "batch", "assess"))
            if self.review.rows:
                self.operations.update(("claims", "report", "triage", "envelope"))
        if previous is not None:
            if self.review is None:
                raise ValueError("declare the current lock for report updates")
            self.previous = session_review.load(previous.path, previous.pin)
            self.previous.public()
        if cache:
            if review and cache.lock != self.review.pin:
                raise ValueError("cache and review must describe the same edition")
            self.operations.update(("query", "triage"))
        if workspace:
            self.operations.add("workspace")
        if daemon:
            self.operations.add("daemon")
        if receiver:
            if "tables" in self.operations:
                self.operations.add("audit")
            self.operations.update(("receive", "decision", "conflicts", "witnesses", "evidence"))
        if legacy:
            self.operations.add("accept")
        if not self.operations:
            raise ValueError("mount at least one allowed source")
        self.allowed = {name: server.TOOLS[name] for name in sorted(server.GENERAL_TOOLS)} if lookup else {}
        self.interactive = bool(capture or workspace)
        self.http_safe = (not (capture or project or lookup or daemon or legacy or cache or screens)
                          and (not receiver or a2a is not None) and bool(review or workspace or a2a))
        self._http = False
        self._writes = bool(capture or receiver or workspace)
        self._external = bool(daemon or lookup and policy.current().mode != "offline")

    def restrict_http(self):
        if not self.http_safe:
            raise ValueError("HTTP requires fixed public read-only sources")
        self._http = True
        self.operations.difference_update(("receive", "envelope"))
        self.interactive = self._writes = False

    def _workspace_tools(self):
        from .verification_tools import schemas
        return {t["name"]: t for t in schemas(self.workspace) if not self._http or t["name"] in _READS}

    def search(self, domain):
        if not isinstance(domain, str) or len(domain) > 100:
            raise ValueError("invalid schema domain")
        name, _, sub = domain.partition("/")
        if domain == "all":
            return {"operations": sorted(self.operations)}
        if name not in self.operations:
            raise ValueError("operation unavailable on this host")
        result = {"op": name, "arguments": _USAGE[name], "schema": _statement(name)}
        if name == "screen" and not sub:
            result["names"] = sorted(self.screens)
        elif name == "lookup":
            result["schema" if sub else "names"] = self.allowed[sub].schema() if sub else list(self.allowed)
        elif name == "workspace":
            tools = self._workspace_tools()
            result["schema" if sub else "names"] = tools[sub] if sub else sorted(tools)
        elif sub:
            raise ValueError("invalid subdomain")
        return result

    def _find(self, handle, search="", offset=0):
        from . import session_proposals
        if not isinstance(search, str) or len(search) > 128 or type(offset) is not int or offset < 0:
            raise ValueError("use a short field search")
        with self.capture._mutex:
            sources = session_proposals._sources(self.capture)
        obj = sources.parsed[handle]["current"]
        fields, count = [], 0
        for path, value in session_proposals._entries(obj):
            if search.casefold() in ".".join(map(str, path)).casefold():
                count += 1
                if offset < count and len(fields) < 20:
                    fields.append(dict(path=path, value=value))
        if offset > count:
            raise ValueError("offset exceeds matching fields")
        return dict(handle=handle, matches=count, fields=fields, omitted=count-len(fields),
                    next_offset=offset+len(fields) if offset+len(fields) < count else None)

    def _propose(self, args):
        from . import session_proposals
        if not isinstance(args["tests"], list) or not 1 <= len(args["tests"]) <= 8:
            raise ValueError("expected one to eight tests")
        with self.capture._mutex:
            sources = session_proposals._sources(self.capture)
        converted = []
        for test in args["tests"]:
            if set(test) != {"handle", "path", "op", "value"}:
                raise ValueError("each test needs a handle, path, operator and value")
            h, path = test["handle"], test["path"]
            entries = session_proposals._entries(sources.parsed[h]["current"])
            offset = next((i for i, (p, _) in enumerate(entries) if p == path), None)
            if offset is None:
                raise ValueError("unknown field")
            field = execution.digest([sources.events[h]["sha256"], path])
            converted.append(dict(handle=h, field=field, offset=offset, op=test["op"], value=test["value"]))
        return _result(session_proposals.call(self.capture, "propose_claim", {**args, "tests": converted}, self.reviews))

    def _tables(self):
        result = []
        for event in self.review.events:
            if event["kind"] not in ("table", "anndata-var") or event.get("evidence_type") == "in_silico_prior":
                continue
            h = event["handle"]
            old, new = (self.review.sources.parsed[h][s] for s in ("baseline", "current"))
            result.append(dict(table=h, key=event["key"], columns=new[0][:64], columns_total=len(new[0]),
                               baseline=len(old[1]), current=len(new[1]), check_bh=event.get("check_bh", False)))
        return {"tables": result[:32], "total": len(result)}

    def _claims(self, ids=None):
        rows = self.review.rows
        if ids is None:
            ids = list(rows)[:10]
        if not isinstance(ids, list) or not 1 <= len(ids) <= 32:
            raise ValueError("request at most 32 explicit claims")
        return dict(summary=self.review.radar["summary"], total=len(rows),
                    claims=[{k: rows[name][k] for k in ("id", "current", "event")} for name in ids])

    def _render(self, template, bindings=None, include_markdown=True):
        if type(include_markdown) is not bool:
            raise ValueError("use a boolean include_markdown")
        from .living_report import Template
        plan = Template(template, bindings)
        prior = plan.render(self.previous) if self.previous else None
        report = plan.render(self.review, prior)
        manifest = report.manifest
        result = {k: manifest[k] for k in ("markdown_sha256", "template_sha256", "lock_sha256", "assurance",
                                             "narrative_verified", "paragraphs", "rendered", "pending_review")}
        diff = manifest["narrative_invalidation_diff"]
        result.update(narrative_invalidation_diff=diff[:25], invalidated=len(diff), advisory=manifest["advisory"][:10])
        if include_markdown and len(report.markdown.encode()) <= 4096:
            result["markdown"] = report.markdown
        return result

    def _run(self, op, args, asynchronous):
        from . import server
        if op == "screen" and set(args) == {"name"}:
            return json.loads(self.screens[args["name"]])
        if op == "lookup" and {"name"} <= args.keys() <= {"name", "arguments"}:
            name, params = args["name"], args.get("arguments", {})
            if name not in self.allowed or not isinstance(params, dict):
                raise ValueError("unknown lookup")
            return _result(server.call_tool(name, params, None if asynchronous else server.CONFIG.deadline_s, self.project))
        if op == "fields":
            return self._find(**args)
        if op == "propose":
            return self._propose(args)
        if op == "tables" and not args:
            return self._tables()
        if op == "claims":
            return self._claims(**args)
        if op == "batch" and args.keys() <= {"rule", "limit", "bh", "table", "checks"}:
            verified = {}
            if "checks" in args:
                checks = args.pop("checks")
                if not checks:
                    raise ValueError("empty batch gate")
                for side in ("baseline", "current"):
                    verified[side] = methodology.assess(self.review.sources, checks, side)
                    failures = [r for r in verified[side] if not r["passed"]]
                    if failures:
                        return dict(blocked=True, side=side, failures=failures)
            result = batch_delta.run(self.review, columns=self._columns, table_id=args.pop("table"), **args)
            if verified:
                approval = execution.digest([checks, verified])
                result.update(checks_passed=len(checks), checks_sha256=approval,
                              delta_sha256=execution.digest([result["delta_sha256"], approval]))
            return result
        if op == "assess" and set(args) == {"checks"}:
            checks = methodology.assess(self.review.sources, args["checks"])
            if not checks:
                raise ValueError("empty check list")
            return dict(checks=checks, passed=all(c["passed"] for c in checks))
        if op == "report":
            return self._render(**args)
        if op in ("query", "triage"):
            if self.cache:
                data = self.cache._call("evidence_" + op, args)
            else:
                from . import triage, evidence_bus
                data = triage.plan(self.review, **evidence_bus._triage_args(args))
            if op == "triage" and "cursor" not in args:
                return {k: data[k] for k in ("counts", "selected_cost", "cost_unit", "advisory_only", "next_pages")}
            return data
        if op == "workspace" and args.keys() <= {"name", "arguments"}:
            from . import verification_tools
            name = args["name"]
            if name not in self._workspace_tools():
                raise ValueError("unknown workspace operation")
            response = verification_tools.call(self.workspace, name, args.get("arguments", {}))
            if name == "draft_claim" and self.reviews.version:
                response = self.reviews.review(response, self.workspace.report_compiler)
            return _result(response)
        if op == "daemon" and set(args) == {"uri"} and isinstance(args["uri"], str):
            from . import daemon
            return daemon.request(self.daemon, "resources/read", args)
        if op == "envelope" and set(args) == {"id"}:
            return self.review.envelope(args["id"])
        if op == "accept" and set(args) == {"envelope"}:
            return self.legacy._call("accept_evidence", args)
        if op == "receive" and set(args) == {"card", "message"}:
            # A small response is guaranteed even after an atomic batch mutation.
            if len(args["message"]["parts"]) > 8:
                raise ValueError("use up to eight parts per MCP message")
            return self.receiver.receive(**args)
        if op == "decision" and set(args) == {"proposition"}:
            return self.receiver.decision(args["proposition"])
        if op == "conflicts":
            return self.receiver.conflicts(**args)
        if op == "witnesses":
            return self.receiver.witnesses(**args)
        if op == "audit" and set(args) == {"member"}:
            return self.receiver.audit_review(args["member"], self.review)
        if op == "evidence" and set(args) == {"member"}:
            return self.receiver.evidence(args["member"])
        raise ValueError("unexpected arguments")

    def execute(self, script, *, asynchronous=False):
        if (not isinstance(script, list) or not 1 <= len(script) <= 15 or
                len(json.dumps(script, ensure_ascii=False, allow_nan=False).encode()) > 65536):
            raise ValueError("use one to fifteen bounded statements")
        # Validate capability and mutation boundaries for the whole program first.
        for stmt in script:
            if not isinstance(stmt, dict) or stmt.get("op") not in self.operations:
                raise ValueError("operation unavailable on this host")
            op = stmt["op"]
            interactive = op == "propose" or op == "workspace" and stmt.get("name") == "draft_claim"
            if interactive or op == "receive" or op == "lookup" and self.capture:
                if len(script) > 1 or asynchronous:
                    raise ValueError("use one synchronous statement for side effects")
        if sum(s["op"] in ("batch", "assess", "triage", "audit") for s in script) > 4:
            raise ValueError("use at most four large scans per program")
        results, size = [], 0
        for stmt in script:
            op = stmt["op"]
            args = {k: v for k, v in stmt.items() if k != "op"}
            with nullcontext() if op in ("lookup", "daemon") else policy.mount("offline"):
                item = self._run(op, args, asynchronous)
            size += len(json.dumps(item, ensure_ascii=False, allow_nan=False).encode())
            if size > 60000:
                raise ValueError("result too large, narrow the selection")
            results.append(item)
        return results

    def call(self, name, args, *, asynchronous=False):
        try:
            if not isinstance(args, dict):
                raise ValueError
            if name == NAMES[0] and set(args) == {"domain"}:
                items = [self.search(args["domain"])]
            elif name == NAMES[1] and set(args) == {"script"}:
                items = self.execute(args["script"], asynchronous=asynchronous)
            else:
                raise ValueError
            obj = dict(results=items)
            if len(json.dumps(obj, ensure_ascii=False, allow_nan=False).encode()) > 64000:
                raise ValueError("result too large, narrow the selection")
            # Keep the text fallback useful to older clients without duplicating every
            # example, source digest or family diagnostic in the model context.
            fallback = obj
            if name == NAMES[1] and any(s["op"] == "batch" for s in args["script"]):
                fallback = {"results": [
                    {k: item[k] for k in ("rows", "changed", "current", "events", "omitted")}
                    if step["op"] == "batch" and not item.get("blocked") else item
                    for step, item in zip(args["script"], items)]}
            text = json.dumps(fallback, ensure_ascii=False, separators=(",", ":"))
            if len(text.encode()) > 4096 and name == NAMES[1]:
                text = "See structuredContent.results for the complete result."
            return dict(structuredContent=obj, content=[dict(type="text", text=text)], isError=False)
        except (ValueError, TypeError, KeyError, IndexError, AttributeError, ArithmeticError,
                RecursionError, OSError) as exc:
            # Do not echo arbitrary exception details, host paths or untrusted source bytes.
            safe = ("review queue changed or invalid cursor, restart paging", "BIOMOUNT_LOCAL_MISS", "BIOMOUNT_POLICY_DENIED", "BIOMOUNT_PENDING",
                    "operation unavailable on this host", "use one synchronous statement for side effects",
                    "result too large, narrow the selection", "row identity changed between editions",
                    "different declared scopes for engine comparison", "different row identity across engines",
                    "inconsistent BH adjustment in tested family", "column missing from one or both editions",
                    "BH needs explicit independent filtering diagnostics for unadjusted tests")
            detail = str(exc)
            return dict(isError=True, content=[dict(type="text", text=detail if detail in safe else
                        "Invalid program or unavailable evidence. Use schema_search for allowed statements.")])

    def handle_bus(self, method, params, versions, *, subscriptions=None):
        from . import server
        if method == "initialize":
            requested = params.get("protocolVersion")
            versions[0] = requested if requested in server.SUPPORTED else server.SUPPORTED[0]
            capabilities = {"tools": {"listChanged": False}}
            if self.lookup:
                capabilities.update(resources={"listChanged": False, "subscribe": subscriptions is not None},
                                    extensions={server.SKILLS_EXT: {"directoryRead": False}})
            return dict(protocolVersion=versions[0], capabilities=capabilities,
                        serverInfo=dict(name="biomount", version=__version__),
                        instructions="Start with schema_search(domain=all). Pass JSON statements to epistemic_exec. "
                                     "A signed assertion needs policy approval. Free prose stays unverified.")
        if method == "ping":
            return {}
        if method == "tools/list" and params.get("cursor") is None:
            return {"tools": _schemas(self._writes, self._external, self.operations)}
        if method == "tools/call" and params.get("name") in NAMES and "task" not in params:
            return self.call(params["name"], params.get("arguments"))
        if self.lookup and method.startswith(("resources/", "skills/")):
            return server._handle(method, params, versions, None, self.project, subscriptions, False)
        raise server.RpcError(-32601, "unsupported operation")
