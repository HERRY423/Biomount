"""Closed, read-only verification tools for a public comparison chosen at startup."""

from contextlib import nullcontext
import json
from pathlib import Path
import re

from . import claim_fields, claims, execution
from .report import Refusal, ReportCompiler
from .workspace import Workspace

PAGE = 48
MAX_REPLY = 65536


def open_workspace(options):
    """Verify an optional feed first. Retain a summary, never a live feed handle."""
    context = nullcontext()
    if options.watch_observatory:
        from . import feed_sync, observatory
        from .advisory_audit import Index
        root = Path(options.watch_observatory)
        folder = feed_sync.installed(root)
        if (not options.watch_expect or options.watch_trusted_root == ""
                or folder != root and (folder.name != options.watch_expect or not options.watch_trusted_root)):
            raise ValueError("expected independent feed pin and trust material")
        context = observatory.watch_index(
            folder, expect=options.watch_expect, require_full=not options.watch_allow_sample,
            trusted_root=Path(options.watch_trusted_root) if options.watch_trusted_root else None,
            max_age_days=options.watch_max_age_days)
    with context as feed:
        view = Workspace(options.workspace)
        compiler = ReportCompiler(options.report_rules, workspace=view)
        view.report_compiler = compiler
        if feed is not None:
            index = Index({"feed_id": feed.info["release_id"]}, observations=feed)
            audit = index.scan(view.snapshots["current"], rules=compiler.spec)
            view.watch_summary = {
                "rules_sha256": compiler.rules_sha256,
                **{k: audit[k] for k in ("audit_id", "feed_id", "summary", "observatory")},
                "snapshot_id": view.snapshots["current"].id,
                "notice": "Review leads only. Missing coverage cannot establish unchanged evidence.",
            }
    return view


def _schema(name, description, properties, required=()):
    return {"name": name, "description": description,
            "inputSchema": {"type": "object", "properties": properties, "required": list(required),
                            "additionalProperties": False},
            "annotations": {"readOnlyHint": True, "openWorldHint": False}}


def schemas(view):
    tools = view.report_compiler.tool_schemas()
    tools.extend([
        _schema("evaluate_claims", "Evaluate every fixed claim against both snapshots. Page through statuses "
                "using nextCursor. Undetermined means incomplete evidence.",
                {"cursor": {"type": "string", "pattern": "^[1-9][0-9]{0,5}$"}}),
        _schema("draft_claim", "Draft one listed premise for human review. Optional threshold is a decimal "
                "string. This cannot change the active rules or verify evidence.",
                {"id": {"type": "string", "pattern": "^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}$"},
                 "premise": {"type": "integer", "minimum": 1},
                 "threshold": {"type": "string", "maxLength": 48}},
                ("id", "premise")),
    ])
    if hasattr(view, "watch_summary"):
        tools.append(_schema("watch_check", "Read the startup audit of the current snapshot against the pinned "
                             "Observatory feed. Check its scope, observation date and coverage gaps.", {}))
    return tools


def _evaluate(compiler, args):
    start = 0
    if args:
        cursor = args.get("cursor")
        if set(args) != {"cursor"} or not isinstance(cursor, str) or not re.fullmatch(r"[1-9][0-9]{0,5}", cursor):
            raise Refusal("invalid_cursor")
        start = int(cursor)
        if start >= len(compiler.rules) or start % PAGE:
            raise Refusal("invalid_cursor")
    # Pagination applies only to presentation. Re-evaluate the whole graph
    # using its original operators, including every non-decisive branch.
    summary, files = claims.evaluate(compiler.snapshots, compiler.comparison, compiler.spec)
    doc = json.loads(files["claims.json"])
    if doc["redacted"] or doc["contains_sample_data"]:
        raise Refusal("private_comparison")
    rows = doc["claims"]
    gaps = "unresolved" if compiler.graph else "unresolved_premises"
    result = {**summary, "snapshots": doc["snapshots"], "total_claims": len(rows),
              "human_endorsed": False, "claims": [
                  {"id": row["id"], "status": row["status"], "unresolved_premises": len(row[gaps])}
                  for row in rows[start:start + PAGE]]}
    if start + PAGE < len(rows):
        result["nextCursor"] = str(start + PAGE)
    return result


def _draft(compiler, args):
    name, n = args.get("id"), args.get("premise")
    if (set(args) - {"id", "premise", "threshold"} or not isinstance(name, str)
            or name not in compiler.rules or type(n) is not int or not 1 <= n <= len(compiler.rules[name]["all"])):
        raise Refusal("expected_listed_premise")
    term = compiler.rules[name]["all"][n - 1]
    if term["record"].startswith("sha256:"):
        raise Refusal("masked_record")
    proposed = term.copy()
    if "threshold" in args:
        raw = args["threshold"]
        condition = term.get("predicate", term)
        if (type(condition.get("value")) not in (int, float) or not isinstance(raw, str)
                or len(raw) > 48 or not re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[Ee][+-]?[0-9]+)?", raw)):
            raise Refusal("invalid_threshold")
        try:
            value = json.loads(raw, parse_float=claims.parse_float)
            if type(value) is int and abs(value) > 2**53:
                raise ValueError
            if "predicate" in term:
                proposed["predicate"] = {**condition, "value": value}
            else:
                proposed["value"] = value
            claim_fields.validate(proposed)
        except (TypeError, ValueError, OverflowError):
            raise Refusal("invalid_threshold") from None
    # A draft references one occurrence in the original rule set. It cannot
    # be substituted for the rule set or silently rewrite a shared graph leaf.
    return {"status": "draft", "machine_grounded": False, "human_endorsed": False,
            "human_review_required": True, "rules_sha256": compiler.rules_sha256,
            "id": name, "premise": n, "original_sha256": execution.digest(term),
            "proposed_sha256": execution.digest(proposed),
            "condition": {k: v for k, v in proposed.items() if k != "record"}}


def call(view, name, args):
    compiler = view.report_compiler
    if name in ("list_claims", "report_template", "verify_report"):
        return compiler.call(args, name=name)
    try:
        if not isinstance(args, dict):
            raise Refusal("expected_arguments")
        if name == "evaluate_claims":
            result = _evaluate(compiler, args)
        elif name == "draft_claim":
            result = _draft(compiler, args)
        elif name == "watch_check" and not args and hasattr(view, "watch_summary"):
            result = view.watch_summary
        else:
            raise Refusal("expected_no_arguments")
        encoded = json.dumps(result, allow_nan=False)
        if len(encoded) > MAX_REPLY:
            raise Refusal("response_too_large")
        # Do not share nested selector objects with in-process MCP clients.
        return {"content": [{"type": "text", "text": encoded}], "structuredContent": json.loads(encoded)}
    except Refusal as exc:
        issue = exc.issue
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        issue = {"code": "evidence_unavailable"}
    return {"isError": True, "content": [{"type": "text", "text": json.dumps(issue)}]}
