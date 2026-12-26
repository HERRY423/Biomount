"""Offline integration exercising actual client adapters, without model calls or credentials."""

import asyncio
import json
import os
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import biomount as bm
from biomount import report_review

NAMES = {"review_report", "verify_claim", "explain_change", "find_evidence_gaps", "monitor_study", "accept_evidence"}


def example(root):
    paper, data = root / "paper.md", root / "values.csv"
    paper.write_text(
        "gene:X [condition=A] is upregulated.\n"
        "gene:X [condition=B] is downregulated.\n"
        "gene:X [condition=A] padj < .05 implies recovery.\n"
    )
    data.write_text("gene,condition,padj,log2FoldChange\nX,A,0.03,0.9\nX,B,0.04,1.1\n")
    _, pin = bm.review_report(paper, [data], out=root / "first")
    _, pin = report_review.update(root / "first", expect=pin, confirm_all=True, out=root / "review")
    review = bm.open_review(root / "review", expect=pin, share_excerpts=True)
    args = ["-m", "biomount", "report", "review", "--serve", str(root / "review"), "--expect", pin, "--share-excerpts"]
    configs = {}
    for client in ("mcp", "langchain", "biomni"):
        raw = subprocess.check_output([sys.executable, *args, "--client-config", client], timeout=60)
        configs[client] = json.loads(raw)
    assert configs["mcp"]["mcpServers"]["biomount_review"]["command"] == sys.executable
    claim = review.review_report()["statements"][1]
    query = {
        "claim_id": claim["id"],
        "answer": {"review_sha256": pin, "span_sha256": claim["span_sha256"], "verdict": "falsified"},
    }
    return review, configs, query


def message(value):
    if isinstance(value, str):
        return message(json.loads(value))
    if isinstance(value, dict):
        if "statement" in value:
            claim, delivery = value["statement"], value["delivery"]
            assert claim["proposal"]["replacement"] == "gene:X [condition=B] is upregulated."
            assert delivery["status"] == "attached" and not claim["admissible"]
            trace = delivery["attachment"]
            assert trace["purpose"] == "review_only" and trace["trace_sha256"] == claim["trace_sha256"]
            assert trace["line"] == 3 and trace["fields"] == ["log2FoldChange"]
            assert trace["checks"][0]["raw"] == "1.1" and trace["scope"] == {"condition": "B"}
            return claim["state"]
        if "text" in value:
            return message(value["text"])
        if value.get("structuredContent"):
            return message(value["structuredContent"])
        if value.get("content"):
            return message(value["content"][0])
    if hasattr(value, "content"):
        return message(value.content[0])
    if hasattr(value, "text"):
        return message(value.text)
    raise ValueError(str(value)[:300])


async def openai(args, query):
    from agents.mcp import MCPServerStdio

    async with MCPServerStdio(
        params={"command": sys.executable, "args": args, "env": env}, client_session_timeout_seconds=60
    ) as client:
        assert {t.name for t in await client.list_tools()} == NAMES
        assert message(await client.call_tool("verify_claim", query)) == "falsified"
        view = json.loads((await client.call_tool("review_report", {})).content[0].text)
        s = view["statements"][0]
        accepted = await client.call_tool(
            "accept_evidence",
            {"claim_id": s["id"], "review_sha256": view["review_sha256"], "span_sha256": s["span_sha256"]},
        )
        assert json.loads(accepted.content[0].text)["accepted"]
    print("PASS OpenAI Agents SDK", version("openai-agents"), "MCP stdio, approval gate", flush=True)


async def google(args, query):
    from google.adk.tools.mcp_tool.mcp_session_manager import StdioConnectionParams
    from google.adk.tools.mcp_tool.mcp_toolset import McpToolset
    from mcp import StdioServerParameters

    params = StdioServerParameters(command=sys.executable, args=args, env=env)
    client = McpToolset(connection_params=StdioConnectionParams(server_params=params, timeout=60))
    try:
        tools = {t.name: t for t in await client.get_tools()}
        assert set(tools) == NAMES
        data = await tools["verify_claim"].run_async(args=query, tool_context=None)
        assert message(data) == "falsified"
    finally:
        await client.close()
    print("PASS Google ADK", version("google-adk"), "MCP stdio", flush=True)


async def claude(agent, query):
    from claude_agent_sdk import create_sdk_mcp_server, tool
    from mcp.shared.memory import create_connected_server_and_client_session

    def wrap(spec):
        @tool(spec["name"], spec["description"], spec["inputSchema"])
        async def handle(args: dict[str, Any]) -> dict[str, Any]:
            data = agent.call(spec["name"], args)
            return {"content": [{"type": "text", "text": json.dumps(data)}]}

        return handle

    server = create_sdk_mcp_server(name="biomount", version=bm.__version__, tools=[wrap(t) for t in agent.tools])
    async with create_connected_server_and_client_session(server["instance"]) as client:
        assert {t.name for t in (await client.list_tools()).tools} == NAMES
        reply = await client.call_tool("verify_claim", query)
        assert message(reply) == "falsified"
    print("PASS Claude Agent SDK", version("claude-agent-sdk"), "in-process MCP wrapper", flush=True)


async def langchain(config, query):
    from langchain_mcp_adapters.client import MultiServerMCPClient

    client = MultiServerMCPClient(config)
    tools = {t.name: t for t in await client.get_tools()}
    assert set(tools) == NAMES
    out = await tools["verify_claim"].ainvoke(query)
    if isinstance(out, list):
        out = out[0]
    assert message(out) == "falsified"
    print("PASS LangChain MCP adapters", version("langchain-mcp-adapters"), "MCP stdio", flush=True)


def langgraph(agent, query):
    from langchain_core.messages import AIMessage
    from langchain_core.tools import StructuredTool
    from langgraph.graph import END, START, MessagesState, StateGraph
    from langgraph.prebuilt import ToolNode

    tools = [
        StructuredTool.from_function(
            getattr(agent, t["name"]), name=t["name"], args_schema=t["inputSchema"], description=t["description"]
        )
        for t in agent.tools
    ]
    graph = StateGraph(MessagesState)
    graph.add_node("review", ToolNode(tools))
    graph.add_edge(START, "review")
    graph.add_edge("review", END)
    msg = AIMessage(content="", tool_calls=[{"name": "verify_claim", "args": query, "id": "tc"}])
    output = graph.compile().invoke({"messages": [msg]})
    assert message(output["messages"][-1].content) == "falsified"
    print("PASS LangChain", version("langchain-core"), "LangGraph", version("langgraph"), "ToolNode", flush=True)


def biomni_registry(root, settings):
    from biomni.agent.a1 import A1, ToolRegistry

    # Use the actual registry and MCP loader, without provisioning Biomni's datasets or model graph.
    class RegistryOnly(A1):
        def __init__(self):
            self.tool_registry = ToolRegistry({})
            self.module2api = {}
            self._custom_functions = {}
            self._custom_tools = {}

        def configure(self):
            pass

    config = root / "biomni.yaml"
    config.write_text(json.dumps(settings), encoding="utf-8")
    registry = RegistryOnly()
    registry.add_mcp(config)
    assert set(registry.list_custom_tools()) == NAMES
    return registry


def biomni(root, settings, query):
    registry = biomni_registry(root, settings)
    assert message(registry.get_custom_tool("verify_claim")(**query)) == "falsified"
    print("PASS Biomni", version("biomni"), "A1.add_mcp tool registry and call", flush=True)


env = {k: os.environ[k] for k in ("PYTHONPATH", "PATH", "PYTHONDONTWRITEBYTECODE") if k in os.environ}
if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        agent, configs, query = example(root)
        args = configs["mcp"]["mcpServers"]["biomount_review"]["args"]
        for name in sys.argv[1:] or ["openai", "google", "claude", "langchain", "langgraph", "biomni"]:
            print("Testing", name, flush=True)
            if name == "biomni":
                biomni(root, configs["biomni"], query)
            elif name == "langchain":
                asyncio.run(langchain(configs["langchain"], query))
            elif name == "langgraph":
                langgraph(agent, query)
            elif name == "claude":
                asyncio.run(claude(agent, query))
            elif name == "openai":
                asyncio.run(openai(args, query))
            elif name == "google":
                asyncio.run(google(args, query))
            else:
                raise ValueError(name)
