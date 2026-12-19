"""Exercise live framework types without loading models, credentials or hosted tools."""

import asyncio
import json
from types import SimpleNamespace
from typing import TypedDict
import builtins
from datetime import date

import pytest

import biomount as bm
from biomount import a2a_facts as wire

ed = pytest.importorskip("cryptography.hazmat.primitives.asymmetric.ed25519")
pytest.importorskip("rfc8785")


@pytest.fixture
def delivery(tmp_path):
    trusted, payloads = {}, []
    for i in range(2):
        key, endpoint = ed.Ed25519PrivateKey.generate(), f"https://a{i}.example/agent"
        trusted[endpoint] = key.public_key()
        signer = bm.fact_signer(endpoint, key)
        t = tmp_path / f"{i}.tsv"
        t.write_text(f"id\texpression\nK\t{1-i*2}\n")
        with bm.session("locked", root=tmp_path / str(i), public=True) as s:
            row = s.bind_table(t, key="id", observed_on="2026-04-01", retracted=False)["K"]
            s.claim("up", row.expression > 0)
        view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
        part = signer.issue(view, "up", entity="HGNC:6407", scope={"contrast": "B-A"}, pack="rnaseq/up")
        payloads.append({"evidence": json.dumps(dict(card=signer.card, message=wire.message(part)))})
    bus = bm.fact_bus(trusted, packs=["rnaseq/up"], as_of=date(2026, 4, 4))
    return bus.gate(entity="HGNC:6407"), *payloads


def test_revocable_admission_no_unbound_arguments(delivery):
    gate, yes, no = delivery
    assert gate.require(yes)["authorized"]
    for args in ({"evidence": "{}"}, {**yes, "action": "anything"}, no, yes):
        with pytest.raises(PermissionError, match="disputed"):
            gate.require(args)
    assert gate.replica.snapshot()["states"] == {"conflicted": 1}


def test_agent_mcp_rechecks_decision_before_use(delivery):
    from biomount.code_channel import CodeChannel
    gate, yes, no = delivery
    host = CodeChannel(receiver=gate.replica)
    def deliver(test):
        return host.execute([dict(op="receive", **json.loads(test["evidence"]))])[0]
    first = deliver(yes)
    member = first["results"][0]["member"]
    assert first["authorized"] and not deliver(no)["authorized"]
    receipt, disputes = host.execute([dict(op="evidence", member=member), dict(op="conflicts")])
    assert not receipt["authorized"] and receipt["group"]["status"] == "conflicted"
    assert disputes["adjudications"] == 1


def test_langgraph_routes_only_authorized_payloads(delivery):
    graph = pytest.importorskip("langgraph.graph")
    gate, yes, no = delivery

    class State(TypedDict, total=False):
        evidence: str
        accepted_evidence: dict
    builder = graph.StateGraph(State)
    builder.add_node("screen", gate.langgraph_node)
    builder.add_edge(graph.START, "screen")
    builder.add_edge("screen", graph.END)
    pipeline = builder.compile()
    assert pipeline.invoke(yes)["accepted_evidence"]["authorized"]
    for item in (no, yes):
        with pytest.raises(PermissionError):
            pipeline.invoke(item)


def test_claude_sdk_never_auto_grants(delivery):
    sdk = pytest.importorskip("claude_agent_sdk")
    gate, yes, no = delivery
    opts = sdk.ClaudeAgentOptions(hooks=gate.claude_hooks())
    callback = opts.hooks["PreToolUse"][0].hooks[0]
    async def run():
        for args, expected in ((yes, {}), (no, "deny"), (yes, "deny")):
            data = {"hook_event_name": "PreToolUse", "tool_name": "receive_evidence", "tool_input": args}
            output = await callback(data, "test", {})
            if expected:
                assert output["hookSpecificOutput"]["permissionDecision"] == expected
            else:
                assert output == {}
    asyncio.run(run())


def test_openai_function_tool_guardrail(delivery):
    agents = pytest.importorskip("agents.tool_guardrails")
    from agents.tool_context import ToolContext
    from agents import Agent
    gate, yes, no = delivery
    guard = gate.openai_guardrail()
    async def run():
        for args, action in ((yes, "allow"), (no, "reject_content"), (yes, "reject_content")):
            ctx = ToolContext(context=None, tool_name="receive_evidence", tool_call_id="test",
                              tool_arguments=json.dumps(args))
            result = await guard.run(agents.ToolInputGuardrailData(context=ctx, agent=Agent(name="receiver")))
            assert result.behavior["type"] == action
    asyncio.run(run())


def test_google_adk_short_circuit(delivery):
    adk = pytest.importorskip("google.adk.agents")
    from google.adk.tools import FunctionTool
    gate, yes, no = delivery
    tool = FunctionTool(func=gate.biomni_tool())
    receiver = adk.LlmAgent(name="receiver", tools=[tool], before_tool_callback=gate.before_tool_callback)
    callback = receiver.canonical_before_tool_callbacks[0]
    assert callback(tool=tool, args=yes, tool_context=None) is None
    assert not callback(tool, no, None)["authorized"]
    assert not callback(tool, yes, None)["authorized"]


def test_biomni_a1_dedicated_tool_without_external_model(delivery, monkeypatch):
    a1 = pytest.importorskip("biomni.agent.a1")
    from biomni.tool.tool_registry import ToolRegistry
    gate, yes, no = delivery
    # A1.add_tool ordinarily asks a configured model for the schema. Freeze that
    # step and skip model setup. The registry, tool injection and calls are real.
    schema = dict(name="receive_evidence", description="Verified handoff",
                  required_parameters=[dict(name="evidence", type="str", description="Signed handoff")])
    class Offline:
        def with_structured_output(self, model):
            return self
        def invoke(self, request):
            return SimpleNamespace(dict=lambda: {"api_schema": repr(schema)})
    agent = a1.A1.__new__(a1.A1)
    agent.llm, agent.tool_registry = Offline(), ToolRegistry({})
    monkeypatch.setattr(agent, "configure", lambda: None)
    monkeypatch.setattr(builtins, "_biomni_custom_functions", {}, raising=False)
    agent.add_tool(gate.biomni_tool())
    assert agent.tool_registry.get_tool_by_name("receive_evidence")
    api = agent._custom_functions["receive_evidence"]
    assert api(**yes)["authorized"]
    with pytest.raises(PermissionError):
        api(**no)
    with pytest.raises(PermissionError):
        api(**yes)
