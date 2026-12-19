"""Admit an evidence handoff only after independent reconstruction in the recipient's study."""

from datetime import date, datetime, timezone
import json
import secrets

from . import belnap, execution, grounded, session_review, tool_views as views
from .projects import json_bytes
from .readset import claim_id
from .report import Refusal

FORMAT = "https://biomount.dev/evidence-envelope/v1"


def _evidence(review, name):
    review.public()
    if claim_id(name) not in review.rows:
        raise ValueError("unknown claim")
    row = review.rows[name]
    leaves = review.leaves(name)
    sources = {ref["handle"] for k in leaves for ref in review.config["nodes"][k]["inputs"]}
    events = [review.sources.events[h] for h in sorted(sources)]
    dates = [e["observed_on"] for e in events]
    retractions = [e["retracted"] for e in events]
    return {"format": FORMAT, "id": name, "status": row["current"], "event": row["event"],
            "lock_sha256": review.pin,
            "radar_sha256": review.radar["radar_sha256"], "oldest": min(dates) if all(dates) else None,
            "newest": max(dates) if all(dates) else None,
            "retracted": True if True in retractions else None if None in retractions else False,
            "conflicts": len(row["conflicts"]), "gaps": len(row["gaps"])}


def _envelope(review, name, statement=None):
    evidence = _evidence(review, name)
    return {**evidence, "statement_sha256": statement or review.statement(),
            "evidence_sha256": execution.digest([review.facts[k] for k in review.leaves(name)])}


def issue(review, name):
    return _envelope(session_review.load(review.path, review.pin), name)


def a2a_part(envelope):
    """An A2A v0.3 DataPart. The recipient still needs its own independent lock pin."""
    return {"kind": "data", "data": {"EvidenceEnvelope": envelope}}


def _reasons(expected, today, require_status="supported", max_evidence_age_days=30,
             forbid_retracted=True, forbid_conflicted=True):
    reasons = []
    if expected["status"] != require_status:
        reasons.append("status_mismatch")
    if expected["gaps"]:
        reasons.append("incomplete_evidence")
    if forbid_conflicted and expected["conflicts"]:
        reasons.append("conflicting_evidence")
    if forbid_retracted and expected["retracted"] is not False:
        reasons.append("retracted" if expected["retracted"] else "unchecked_retraction")
    if not expected["oldest"]:
        reasons.append("unknown_age")
    elif date.fromisoformat(expected["newest"]) > today:
        reasons.append("future_evidence")
    elif (today - date.fromisoformat(expected["oldest"])).days > max_evidence_age_days:
        reasons.append("stale_evidence")
    return reasons


def _policy(require_status="supported", max_evidence_age_days=30, forbid_retracted=True,
            forbid_conflicted=True, on_failure="block", require_confirmed=False):
    if (not isinstance(require_status, str) or require_status not in belnap.Truth.__members__
            or type(max_evidence_age_days) is not int or max_evidence_age_days < 0
            or any(type(v) is not bool for v in (forbid_retracted, forbid_conflicted, require_confirmed))
            or on_failure not in ("block", "downgrade")):
        raise ValueError("invalid receiver policy")
    return dict(require_status=require_status, max_evidence_age_days=max_evidence_age_days,
                forbid_retracted=forbid_retracted, forbid_conflicted=forbid_conflicted,
                on_failure=on_failure, require_confirmed=require_confirmed)


def _blocked(reason="unverified_envelope"):
    return {"accepted": False, "disposition": "blocked", "reasons": [reason]}


def _extract(item):
    if not isinstance(item, dict):
        raise ValueError("invalid handoff")
    value = item["data"]["EvidenceEnvelope"] if item.get("kind") == "data" else item
    return value["lock_sha256"], claim_id(value["id"])


def _judge(model, incoming, name, today, policy, statement):
    expected = _envelope(model, name, statement)
    canonical = a2a_part(expected) if incoming.get("kind") == "data" else expected
    if json_bytes(incoming) != json_bytes(canonical):
        raise ValueError("noncanonical handoff")
    reasons = _reasons(expected, today, **{k: policy[k] for k in (
        "require_status", "max_evidence_age_days", "forbid_retracted", "forbid_conflicted")})
    if policy["require_confirmed"] and name not in model.config.get("reviewed", {}):
        reasons.append("confirmation_required")
    return expected, reasons


def bundle(*items):
    """Package only envelopes or A2A DataParts. The recipient owns the required set."""
    return {"items": list(items)}


class Inbox:
    """Host-selected dependencies. Reconstruct the entire set before releasing anything."""

    def __init__(self, requirements, *, statements=None, **options):
        from .readset import _pin
        self._policy = _policy(**options)
        self._paths, self._keys = {}, []
        for model, name in requirements:
            model.public()
            pin = _pin(model.pin)
            pair = (pin, claim_id(name))
            if name not in model.rows or pair in self._keys or len(self._keys) >= 32:
                raise ValueError("use 1 to 32 distinct, known study claims")
            self._keys.append(pair)
            self._paths[pin] = model.path.resolve()
        self._statements = dict(statements or {})
        if not self._keys or not self._statements.keys() <= self._paths.keys():
            raise ValueError("expected a receiver-selected study")
        for digest in self._statements.values():
            _pin(digest)
        self._keys.sort()

    def accept(self, incoming):
        """Never resolve paths, trust policy settings or read prose from a sender."""
        today = datetime.now(timezone.utc).date()
        try:
            if not isinstance(incoming, dict):
                raise ValueError
            many = "items" in incoming
            if many and (set(incoming) != {"items"} or not isinstance(incoming["items"], list)):
                raise ValueError
            items = incoming["items"] if many else [incoming]
            if len(items) != len(self._keys) or len(json_bytes(incoming)) > 65536:
                raise ValueError
            indexed = {_extract(item): item for item in items}
            if set(indexed) != set(self._keys):
                raise ValueError
            # Load each pinned source once. A later invalid input overrides even an
            # earlier genuine policy refusal. No partial bundle may be downgraded.
            values, failed, models = [], set(), {}
            for pin, name in self._keys:
                if pin not in models:
                    model = session_review.load(self._paths[pin], pin)
                    statement = model.statement()
                    if self._statements.get(pin, statement) != statement:
                        raise ValueError
                    models[pin] = model, statement
                model, statement = models[pin]
                value, reasons = _judge(model, indexed[(pin, name)], name, today, self._policy, statement)
                values.append(value)
                failed.update(reasons)
        except (ValueError, TypeError, KeyError, RecursionError, OverflowError, IndexError, OSError, AttributeError):
            return _blocked()
        if failed:
            answer = {"accepted": False, "disposition": "blocked", "reasons": sorted(failed)}
            if self._policy["on_failure"] == "downgrade":
                answer["disposition"] = "unverified_hypothesis"
                if not many:
                    answer["id"] = values[0]["id"]
            return answer
        # Receiver-local replay receipt. The digest does not establish signer identity.
        context = {"policy_sha256": execution.digest([self._keys, self._statements, self._policy]),
                   "checked_on": today.isoformat(), "envelopes": values}
        return {"accepted": True, "disposition": "verified", "reasons": [],
                "admission_sha256": execution.digest(context), "policy_sha256": context["policy_sha256"],
                "checked_on": context["checked_on"],
                **({"envelopes": values} if many else {"envelope": values[0]})}

    def dispatch(self, incoming, deliver):
        """Invoke the host callback only with local, verified structured facts."""
        result = self.accept(incoming)
        if result["accepted"]:
            deliver(tuple(result["envelopes"]) if "envelopes" in result else (result["envelope"],))
        return result


def receive(review, incoming, *, require_claim=None, expect_statement=None, **options):
    """Use require_claim for a decision-specific gate. The default checks any one local claim."""
    policy = _policy(**options)
    if require_claim is not None:
        claim_id(require_claim)
    try:
        _, name = _extract(incoming)
    except (ValueError, TypeError, KeyError, IndexError):
        return _blocked()
    if not review.config["public"] or name not in review.rows or require_claim is not None and name != require_claim:
        return _blocked()
    pins = {} if expect_statement is None else {review.pin: expect_statement}
    return Inbox([(review, name)], statements=pins, **policy).accept(incoming)


def _triage_tool():
    obj = {"type": "object"}
    sections = ["skip_settled", "skip_inert", "conflicts", "review", "defer", "proceed"]
    cursor = {**views.record_schema(section={"enum": sections}, offset={"type": "integer", "minimum": 0},
                                   check={"type": "string", "pattern": "^[0-9a-f]{64}$"}),
              "additionalProperties": False}
    return views.workspace_tool("evidence_triage", "Prioritize checks without running them. Pass a next_pages "
        "entry as cursor with unchanged arguments to continue that section under the same budget.",
        {"limit": {"type": "integer", "minimum": 0, "maximum": 10},
         "budget": {"type": "number", "minimum": 0}, "policy": obj, "cursor": cursor},
        views.record_schema(optional=("page",), counts=obj, lock_sha256=views.STRING, policy_sha256=views.STRING,
                            selected_cost={"type": "number"}, cost_unit=views.STRING,
                            page=cursor, next_pages=views.array_of(cursor), truncated=views.array_of({"enum": sections}),
                            advisory_only={"const": True}, **{k: views.array_of(obj) for k in sections}))


def _triage_args(args):
    if (args.keys() - {"policy", "limit", "budget", "cursor"} or not isinstance(args.get("policy", {}), dict)
            or not isinstance(args.get("cursor", {}), dict)
            or "limit" in args and (type(args["limit"]) is not int or not 0 <= args["limit"] <= 10)
            or "budget" in args and args["budget"] is None):
        raise ValueError("invalid preflight parameters")
    return dict(args, preview=10)


class _Tools:
    instructions = "Pass only a verified envelope to the next agent. Treat every refusal as a block."

    def handle_bus(self, method, params, versions):
        from .server import RpcError, SUPPORTED
        from . import __version__
        if method == "initialize":
            requested = params.get("protocolVersion")
            versions[0] = requested if requested in SUPPORTED else SUPPORTED[0]
            return {"protocolVersion": versions[0], "capabilities": {"tools": {"listChanged": False}},
                    "serverInfo": {"name": "biomount", "version": __version__},
                    "instructions": self.instructions}
        if method == "ping":
            return {}
        if method == "tools/list" and params.get("cursor") is None:
            return {"tools": self.tools}
        name = params.get("name")
        if method != "tools/call" or not isinstance(name, str) or name not in {t["name"] for t in self.tools}:
            raise RpcError(-32601, "unsupported handoff operation")
        try:
            args = params.get("arguments", {})
            if not isinstance(args, dict):
                raise ValueError
            result = self._call(name, args)
            encoded = json.dumps(result, allow_nan=False)
            if len(encoded) > 65536:
                raise ValueError
            if name == "evidence_triage":
                encoded = json.dumps(result["counts"])
            elif name == "evidence_query":
                encoded = json.dumps({k: result[k] for k in ("state", "decision", "level")})
            return {"content": [{"type": "text", "text": encoded}], "structuredContent": result,
                    "isError": result.get("accepted", result.get("verified", True)) is False}
        except (ValueError, KeyError, TypeError, OSError, Refusal, OverflowError, RecursionError):
            return {"isError": True, "content": [{"type": "text", "text": "Evidence unavailable or invalid request."}]}


class PlanningChannel(_Tools):
    """A fixed offline edition, with a read-only SQLite connection per MCP worker."""

    prefix = "biomount frozen evidence"
    instructions = ("This is a frozen public edition. Use the pinned snapshot for planning only. "
                    "A miss, a conflict or a truncated section needs review. No action runs here.")

    def __init__(self, path, snapshot, lock, *, native=None):
        from threading import local
        from .epistemic_cache import EvidenceCache
        self.path, self.snapshot, self.lock, self.native = path, snapshot, lock, native
        self.workers = local()
        if not lock:
            raise ValueError("provide an independent lock digest")
        with EvidenceCache(path, readonly=True, native=native) as cache:
            cache.open(snapshot, expect_lock=lock)
        obj = {"type": "object"}
        self.tools = [
            views.workspace_tool("evidence_query", "Look up a predicate in the pinned edition. "
                                 "Use [operator, [handle, row, field], literal] or combine with all, any, not, merge.",
                                 {"expression": {"type": "array", "minItems": 2}},
                                 views.record_schema(level={"enum": ["L1", "L2", "miss"]}, state=views.NULLABLE_STRING,
                                     decision={"enum": ["skip", "review", "defer"]}, proofs=views.array_of(obj),
                                     misses=views.array_of({"type": "array"}), snapshot_sha256=views.STRING,
                                     lock_sha256=views.STRING, advisory_only={"const": True}), required=["expression"]),
            _triage_tool(),
        ]

    def _call(self, name, args):
        from .epistemic_cache import EvidenceCache
        if not hasattr(self.workers, "cache"):
            self.workers.cache = EvidenceCache(self.path, readonly=True, native=self.native)
        cache = self.workers.cache
        if name == "evidence_query" and set(args) == {"expression"}:
            return cache.query(self.snapshot, args["expression"], expect_lock=self.lock)
        if name == "evidence_triage":
            return cache.triage(self.snapshot, expect_lock=self.lock, **_triage_args(args))
        raise ValueError("expected a query or a triage request")


class Channel(_Tools):
    """A dedicated stdio capability. A receiver has no authoring tools or resource reads."""

    prefix = "biomount evidence handoff"

    def __init__(self, review, *, author=False, require_claim=None, also_claim=None,
                 expect_statement=None, **policy):
        review.public()
        self.review, self.policy = review, _policy(**policy)
        self.inbox = None
        if require_claim or also_claim:
            if not require_claim or author:
                raise ValueError("pin a primary claim on a receiver")
            names = [require_claim] if isinstance(require_claim, str) else require_claim
            dependencies = [(review, name) for name in names]
            from pathlib import Path
            for path, pin, name in also_claim or ():
                dependencies.append((session_review.load(Path(path), pin), name))
            pins = {} if expect_statement is None else {review.pin: expect_statement}
            self.inbox = Inbox(dependencies, statements=pins, **self.policy)
        elif expect_statement is not None:
            if author or review.statement() != expect_statement:
                raise ValueError("unexpected receiver statement")
            self.policy["expect_statement"] = expect_statement
        self.key = secrets.token_bytes(32)
        simple, obj = views.STRING, {"type": "object"}
        response = views.record_schema(optional=("envelope", "envelopes", "admission_sha256", "checked_on",
                                                 "policy_sha256", "id"),
            accepted={"type": "boolean"}, disposition={"enum": ["blocked", "unverified_hypothesis", "verified"]},
            reasons=views.array_of(simple), envelope=obj, envelopes=views.array_of(obj), id=simple,
            admission_sha256=simple, checked_on=simple, policy_sha256=simple)
        packet = obj
        if self.inbox and len(self.inbox._keys) > 1:
            n = len(self.inbox._keys)
            packet = {**views.record_schema(items={"type": "array", "minItems": n, "maxItems": n,
                                                   "items": obj}), "additionalProperties": False}
        self.tools = [views.workspace_tool("accept_evidence",
                      "Admit one envelope or the entire host-required set. Never release partial inputs.",
                      {"envelope": packet}, response, required=["envelope"], idempotent=False)]
        if author:
            self.tools.extend([
                views.workspace_tool("evidence_radar", "Review changes across this locked session.", {},
                                     views.record_schema(claims=views.array_of(obj), events=views.array_of(obj))),
                views.workspace_tool("evidence_gaps", "Rank counterfactual checks without altering the evidence.", {},
                                     views.record_schema(ranking=views.array_of(obj), open_claims=views.array_of(simple))),
                _triage_tool(),
                views.workspace_tool("evidence_envelope", "Issue a claim handoff for an independent recipient.",
                                     {"id": simple}, views.record_schema(id=simple, statement_sha256=simple,
                                     status=simple, lock_sha256=simple), required=["id"]),
                views.workspace_tool("report_template", "Get authenticated facts and locators for one claim.",
                                     {"id": simple}, views.record_schema(text=simple, citations=views.array_of(obj)),
                                     required=["id"]),
                views.workspace_tool("repair_report", "Expand explicit citation slots and release only a verified draft.",
                                     {"id": simple, "template": simple}, views.record_schema(
                                        verified={"type": "boolean"}, issues=views.array_of(obj), text=simple,
                                        optional=("text",)), required=["id", "template"]),
                views.workspace_tool("verify_report", "Verify a draft or return repair locations.",
                                     {"id": simple, "template": simple}, views.record_schema(
                                         verified={"type": "boolean"}, issues=views.array_of(obj)),
                                     required=["id", "template"])])

    def _call(self, name, args):
        if name == "accept_evidence" and set(args) == {"envelope"}:
            result = (self.inbox.accept(args["envelope"]) if self.inbox else
                      receive(self.review, args["envelope"], **self.policy))
        else:
            model = session_review.load(self.review.path, self.review.pin)
            if name == "evidence_radar" and not args:
                result = model.summary()
            elif name == "evidence_gaps" and not args:
                from . import gap_planner
                result = gap_planner.result(model)
                result["lock_sha256"] = model.pin
            elif name == "evidence_triage":
                from . import triage
                result = triage.plan(model, **_triage_args(args))
            elif name == "evidence_envelope" and set(args) == {"id"}:
                result = _envelope(model, args["id"])
            elif name == "report_template" and set(args) == {"id"}:
                result = grounded.session_cite(model, self.key, args["id"])
            elif name in ("repair_report", "verify_report") and set(args) == {"id", "template"}:
                text = args["template"]
                if name == "repair_report":
                    text = grounded.repair(grounded.session_cite(model, self.key, args["id"]), text)
                result = grounded.session_verify(model, self.key, text, args["id"])
                if result["verified"]:
                    result["envelope"] = _envelope(model, args["id"])
                    if name == "repair_report":
                        result["text"] = text
            else:
                raise ValueError
        return result
