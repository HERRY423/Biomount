"""Closed, read-only verification tools for a public comparison chosen at startup."""

from contextlib import nullcontext
import json
from pathlib import Path
import re
import secrets

from . import claim_fields, claims, execution
from .report import Refusal, ReportCompiler
from .tool_views import INTEGER, STRING, array_of, record_schema, workspace_tool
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


def schemas(view):
    tools = view.report_compiler.tool_schemas()
    for tool in tools:
        if tool["name"] == "report_template":
            tool["description"] += " Use prose for Markdown spans."
            for side in ("inputSchema", "outputSchema"):
                tool[side]["properties"]["layout"]["enum"].extend(["receipts", "prose"])
        elif tool["name"] == "verify_report":
            tool["description"] += " For prose use require_receipts and prose."
            tool["inputSchema"]["properties"]["require_receipts"] = {"type": "boolean", "const": True}
            tool["inputSchema"]["properties"]["prose"] = {"const": True}
            tool["outputSchema"]["properties"].update(
                scope={"enum": ["machine_grounded_fields", "authenticated_spans"]}, hypotheses=INTEGER,
                verified={"const": True}, narrative_verified={"const": False}, grounded_entities=INTEGER, total_entities=INTEGER,
                grounding_coverage={"const": 1}, text_sha256=STRING)
    claim = record_schema(id=STRING, status={"enum": list(claims.STATUSES)}, unresolved_premises=INTEGER)
    tools.extend([
        workspace_tool(
            "evaluate_claims", "Evaluate all claims on both snapshots. Follow nextCursor for more. "
            "Undetermined means incomplete evidence.",
            {"cursor": {"type": "string", "pattern": "^[1-9][0-9]{0,5}$"}},
            record_schema(
                evaluation_id=STRING, rules_sha256=STRING, snapshots=record_schema(baseline=STRING, current=STRING),
                total_claims=INTEGER, summary=record_schema(**dict.fromkeys(claims.STATUSES, INTEGER)),
                human_endorsed={"const": False}, claims=array_of(claim),
                nextCursor=STRING, optional=("nextCursor",))),
        # Another invocation can prompt the reviewer again, even though the rules stay fixed.
        workspace_tool(
            "draft_claim", "Propose one listed premise for human review. A draft leaves the active rules unchanged.",
            {"id": {"type": "string", "pattern": "^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}$"},
             "premise": {"type": "integer", "minimum": 1},
             "threshold": {"type": "string", "maxLength": 48, "description": "Decimal string."}},
            record_schema(
                status={"const": "draft"}, machine_grounded={"const": False}, human_endorsed={"const": False},
                human_review_required={"const": True}, rules_sha256=STRING, id=STRING, premise=INTEGER,
                original_sha256=STRING, proposed_sha256=STRING, condition=record_schema(field=STRING),
                review=record_schema(status={"type": "string", "const": "confirmed_for_review"}),
                optional=("review",)),
            required=("id", "premise"), idempotent=False),
    ])
    if hasattr(view, "watch_summary"):
        counts = ("matches", "review", "unassessed_records", "unchanged", "already_current", "uncovered",
                  "unresolved_dependencies", "advisories", "claims", "steps", "outputs")
        tools.append(workspace_tool(
            "watch_check", "Inspect startup review leads and coverage gaps against the pinned Observatory feed.", {},
            record_schema(
                rules_sha256=STRING, audit_id=STRING, feed_id=STRING, snapshot_id=STRING, notice=STRING,
                summary=record_schema(**dict.fromkeys(counts, INTEGER)),
                observatory=record_schema(release_id=STRING, scope={"enum": ["sample", "full"]},
                                          observed=STRING, pinned={"type": "boolean"}))))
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
    receipts = isinstance(args, dict) and (
        name == "report_template" and args.get("layout") in ("receipts", "prose") or
        name == "verify_report" and "require_receipts" in args)
    if name in ("list_claims", "report_template", "verify_report") and not receipts:
        return compiler.call(args, name=name)
    try:
        if not isinstance(args, dict):
            raise Refusal("expected_arguments")
        if receipts:
            from . import grounded
            # An in-memory key lives only as long as this fixed workspace.
            # The caller can neither choose it nor submit text for signing.
            key = vars(compiler).setdefault("_receipt_key", secrets.token_bytes(32))
            if name == "report_template":
                if set(args) != {"layout"}:
                    raise Refusal("invalid_layout")
                proof = grounded.cite(compiler, key, prose=args["layout"] == "prose")
                result = {"rules_sha256": proof["rules_sha256"], "total_premises": len(proof["citations"]),
                          "template": proof["text"], "layout": args["layout"]}
            else:
                if (set(args) - {"require_receipts", "template", "anchored", "prose"}
                        or args.get("prose", True) is not True
                        or args["require_receipts"] is not True or args.get("anchored", True) is not True):
                    raise Refusal("strict_mode_required")
                result = grounded.verify_report(compiler, key, args.get("template"), prose="prose" in args)
                if not result["verified"]:
                    raise Refusal("unbound_report", **{k: result[k] for k in (
                        "grounding_coverage", "grounded_entities", "total_entities", "issues", "missing_premises")})
                result["text"] = args["template"]
        elif name == "evaluate_claims":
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
