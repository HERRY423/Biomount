"""Framework adapters for a dedicated handoff tool taking one argument named evidence."""

import re

from . import a2a_facts as wire, portable_facts

DENIED = "Signed evidence is missing, ineligible or disputed. Request evidence review."


class EvidenceGate:
    """Validate at the receiving tool boundary. Never authorize unrelated tool arguments."""

    def __init__(self, replica, *, tool="receive_evidence", entity=None):
        from .fact_replica import FactBus
        if not isinstance(replica, FactBus) or not re.fullmatch("[A-Za-z0-9_-]{1,96}", tool):
            raise ValueError("provide a local fact replica and a single handoff tool name")
        self.replica, self.tool = replica, tool
        self.entity = portable_facts.curie(entity) if entity is not None else None

    def require(self, arguments):
        """Return only normalized signed data. Re-check aggregate decisions at consumption time."""
        try:
            args = wire.parse(arguments, 256 << 10)
            if set(args) != {"evidence"}:
                raise ValueError
            evidence = wire.parse(args["evidence"], 256 << 10)
            if set(evidence) != {"card", "message"} or len(evidence["message"]["parts"]) > 8:
                raise ValueError
            receipt = self.replica.receive(**evidence)
            if not receipt["authorized"]:
                raise ValueError
            result = []
            for check in receipt["results"]:
                latest = self.replica.evidence(check["member"])
                if not latest["authorized"] or self.entity and latest["summary"]["entity"] != self.entity:
                    raise ValueError
                result.append({k: latest[k] for k in ("member", "group", "summary", "bh_assurance",
                                                       "source_bytes_verified", "reference_lock")})
            return {"authorized": True, "facts": result}
        except (KeyError, IndexError, ValueError, RecursionError, TypeError, OverflowError) as exc:
            raise PermissionError(DENIED) from exc

    def langgraph_node(self, state):
        """Use as a StateGraph node before the consumer. A refusal halts this branch."""
        return {"accepted_evidence": self.require({"evidence": state.get("evidence")})}

    def claude_hooks(self):
        from claude_agent_sdk import HookMatcher

        async def before(data, tool_use_id, context):
            if data.get("tool_name") != self.tool:
                return {}
            try:
                self.require(data.get("tool_input"))
            except PermissionError:
                return {"hookSpecificOutput": {"hookEventName": "PreToolUse",
                        "permissionDecision": "deny", "permissionDecisionReason": DENIED}}
            # Preserve all client permission prompts on success.
            return {}
        return {"PreToolUse": [HookMatcher(matcher="^" + self.tool + "$", hooks=[before])]}

    def openai_guardrail(self):
        from agents.tool_guardrails import ToolGuardrailFunctionOutput, tool_input_guardrail

        @tool_input_guardrail
        async def verify_handoff(data):
            try:
                if data.context.tool_name != self.tool:
                    raise PermissionError
                self.require(data.context.tool_arguments)
            except PermissionError:
                return ToolGuardrailFunctionOutput.reject_content(DENIED)
            return ToolGuardrailFunctionOutput.allow()
        return verify_handoff

    def before_tool_callback(self, tool, args, tool_context):
        """Google ADK before_tool_callback. A returned dictionary short-circuits the tool."""
        if tool.name == self.tool:
            try:
                self.require(args)
            except PermissionError:
                return {"authorized": False, "error": DENIED}
        return None

    def biomni_tool(self):
        """Register this callable with A1.add_tool or invoke it as a local tool."""
        def receive_evidence(evidence: str) -> dict:
            """Return admitted biological facts from an A2A card and message encoded as JSON."""
            return self.require({"evidence": evidence})
        if self.tool != receive_evidence.__name__:
            raise ValueError("use the default receive_evidence name for Biomni registration")
        return receive_evidence
