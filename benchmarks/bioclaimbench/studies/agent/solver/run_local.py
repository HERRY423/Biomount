"""Offline MCP + Agents SDK routing experiment. No answer keys or scorer in this directory."""

import argparse
import asyncio
from contextlib import closing
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import socket
import sys
from time import perf_counter_ns as clock

os.environ.update(BIOMOUNT_MODE="offline", OTEL_SDK_DISABLED="true", OPENAI_AGENTS_DISABLE_TRACING="1")


def local_only(event, args):
    if event == "socket.connect" and args[0].family in (socket.AF_INET, socket.AF_INET6):
        raise RuntimeError("offline runner")


sys.addaudithook(local_only)
import llama_cpp
import mcp
from mcp.client.stdio import stdio_client
from agents import Agent, Model, ModelResponse, Runner, RunConfig, Usage, function_tool, set_tracing_disabled
from openai.types.responses import ResponseFunctionToolCall, ResponseOutputMessage, ResponseOutputText
import prompts as p

set_tracing_disabled(True)
FILES = ("screens.json", "cohort.vcf", "paper.bib", "deseq2.tsv")
HERE = Path(__file__).resolve().parent
MODEL = "Qwen3-4B-Instruct-2507"
WEIGHTS = "3605803b982cb64aead44f6c1b2ae36e3acdb41d8e46c8a94c6533bc4c67e597"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def design(folder):
    packages = ["openai-agents", "openai", "mcp", "llama-cpp-python"]
    return dict(
        version={k: importlib.metadata.version(k) for k in packages},
        engine=MODEL,
        weights=WEIGHTS,
        runner={k: p.file_hash(HERE / k) for k in ("cases.jsonl", "prompts.py", "run_local.py")},
        data={k: p.file_hash(folder / k) for k in FILES},
        order=p.ORDER,
        settings=p.CFG,
        tasks=len(p.read_cases()),
    )


class Screens:
    def __init__(self, client):
        self.client = client
        self.calls = []

    async def read(self, names):
        check(all(n in p.NAMES for n in names), "unknown report")
        start = clock()
        ops = [dict(op="screen", name=n) for n in names]
        result = await self.client.call_tool("epistemic_exec", {"script": ops})
        stop = clock()
        check(not result.is_error, "screen check failed")
        rows = result.structured_content["results"]
        check(len(rows) == len(names), "missing report")
        projected = {n: p.subset(r) for n, r in zip(names, rows)}
        self.calls.append(
            dict(
                names=list(names),
                structured_bytes=len(p.pack(result.structured_content).encode()),
                structured_sha256=p.pin(result.structured_content),
                visible_sha256=p.pin(projected),
                wall_ns=stop - start,
            )
        )
        return projected


class Local(Model):
    """A single forced read in the select arm. The model chooses its name."""

    def __init__(self, engine, bulk):
        self.engine = engine
        self.bulk = bulk
        self.steps = []

    def complete(self, question, reports):
        route = reports is None
        prompt = p.chat(question, reports)
        start = clock()
        grammar = llama_cpp.LlamaGrammar.from_string(p.grammar(route), verbose=False)
        if self.engine is None:  # Integration smoke only. Never emitted as trial data.
            raw = p.pack(p.NAMES[0]) if route else "null"
            self.steps.append(dict(raw=raw, input_tokens=1, output_tokens=1))
            return raw, 1, 1
        self.engine.reset()
        tokens = self.engine.tokenize(prompt.encode(), add_bos=False, special=True)
        check(len(tokens) + p.CFG["max_tokens"] <= p.CFG["context"], "prompt over budget")
        result = self.engine.create_completion(
            prompt=tokens,
            grammar=grammar,
            max_tokens=p.CFG["max_tokens"],
            seed=p.CFG["seed"],
            temperature=p.CFG["temperature"],
            repeat_penalty=1.0,
            echo=False,
        )
        raw = result["choices"][0]["text"]
        usage = result["usage"]
        n, m = usage["prompt_tokens"], usage["completion_tokens"]
        check(n == len(tokens) and 0 < m <= p.CFG["max_tokens"], "unexpected usage")
        self.steps.append(
            dict(
                route=route,
                raw=raw,
                prompt_sha256=p.pin(prompt.encode()),
                input_tokens=n,
                output_tokens=m,
                wall_ns=clock() - start,
            )
        )
        return raw, n, m

    async def get_response(
        self, system_instructions, input, model_settings, tools, output_schema, handoffs, tracing, **kw
    ):
        check(system_instructions == p.DESCRIPTION and not handoffs, "unexpected agent")
        check([t.name for t in tools] == (["read_screen"] if self.bulk is None else []), "unexpected tools")
        entries = [{"role": "user", "content": input}] if isinstance(input, str) else input
        (user,) = [row["content"] for row in entries if row.get("role") == "user"]
        outputs = [r for r in entries if r.get("type") == "function_call_output"]
        reports = self.bulk
        if outputs:
            check(len(outputs) == 1 and self.bulk is None, "unexpected call count")
            reports = json.loads(outputs[0]["output"])
        raw, n, m = self.complete(user, reports)
        if reports is None:
            name = json.loads(raw)
            check(name in p.NAMES, "unapproved report")
            out = ResponseFunctionToolCall(
                arguments=p.pack({"screen": name}), call_id="read_one", name="read_screen", type="function_call"
            )
        else:
            out = ResponseOutputMessage(
                id="local_reply",
                role="assistant",
                status="completed",
                type="message",
                content=[ResponseOutputText(annotations=[], text=raw, type="output_text")],
            )
        return ModelResponse(
            output=[out],
            usage=Usage(requests=1, input_tokens=n, output_tokens=m, total_tokens=n + m),
            response_id=None,
        )

    async def stream_response(self, *args, **kwargs):
        raise RuntimeError("use Runner.run without streaming")


async def ask(client, engine, arm, case):
    start = clock()
    service = Screens(client)

    @function_tool(failure_error_function=None)
    async def read_screen(screen: str) -> str:
        """Read a configured summary by exact name."""
        return p.pack(await service.read([screen]))

    bulk = await service.read(p.NAMES) if arm == "bulk" else None
    model = Local(engine, bulk)
    agent = Agent(name="Reviewer", instructions=p.DESCRIPTION, model=model, tools=[] if bulk else [read_screen])
    done = await Runner.run(agent, case["question"], max_turns=2, run_config=RunConfig(tracing_disabled=True))
    spent = clock() - start
    check(
        len(service.calls) == 1 and len(done.raw_responses) == (1 if bulk else 2), "missing tool or model step"
    )
    check(
        (done.context_wrapper.usage.total_tokens, done.final_output)
        == (sum(s["input_tokens"] + s["output_tokens"] for s in model.steps), model.steps[-1]["raw"]),
        "SDK summary differs",
    )
    return dict(id=case["id"], steps=model.steps, read=service.calls[0], wall_ns=spent)


async def run(args, frozen):
    command = shutil.which(args.bm)
    check(command, "missing bm executable")
    params = mcp.StdioServerParameters(
        command=str(Path(command).absolute()),
        args=["--mode", "offline", "serve", "--profile", "screens.json"],
        cwd=str(args.data.resolve()),
        env={"BIOMOUNT_MODE": "offline", "PYTHONNOUSERSITE": "1"},
    )
    cases = p.read_cases()
    begin = clock()
    async with stdio_client(params) as (r, w):
        async with mcp.ClientSession(r, w, read_timeout_seconds=120.0) as client:
            initial = await client.initialize()
            listed = await client.call_tool("schema_search", {"domain": "screen"})
            check(
                not listed.is_error and listed.structured_content["results"][0]["names"] == list(p.NAMES),
                "wrong host list",
            )
            startup = clock() - begin
            if args.smoke:
                panel = await Screens(client).read(p.NAMES)
                for option in ({"path": "outside.tsv"}, {"examples": True}, {"name": "unlisted"}):
                    denied = await client.call_tool(
                        "epistemic_exec", {"script": [{"op": "screen", "name": "de", **option}]}
                    )
                    check(denied.is_error, "unexpected host override")
                for arm in ("bulk", "select"):
                    await ask(client, None, arm, {"id": "smoke", "question": "Smoke test only. Return null."})
                print(
                    p.pack(
                        dict(
                            smoke=True,
                            view=panel,
                            overrides_denied=3,
                            model_calls=0,
                            server=initial.server_info.version,
                            plan=frozen,
                        )
                    )
                )
                return
            check(initial.server_info.version == "0.4.1", "use the reviewed local candidate")
            args.out.mkdir()
            for arm, repeat in p.ORDER:
                begin = clock()
                llm = llama_cpp.Llama(
                    model_path=str(args.weights),
                    n_ctx=p.CFG["context"],
                    n_batch=1024,
                    n_threads=p.CFG["threads"],
                    n_threads_batch=p.CFG["threads"],
                    n_gpu_layers=0,
                    verbose=False,
                    seed=p.CFG["seed"],
                )
                with closing(llm), (args.out / f"{arm}-{repeat}.jsonl").open("x", encoding="utf8") as f:
                    header = dict(
                        arm=arm,
                        repeat=repeat,
                        load_ns=clock() - begin,
                        startup_ns=startup,
                        plan_sha256=p.pin(frozen),
                        server=initial.server_info.version,
                    )
                    print(p.pack(header), file=f, flush=True)
                    for case in cases:
                        print(p.pack(await ask(client, llm, arm, case)), file=f, flush=True)
                print(arm, repeat, "complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--bm", default="bm")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--smoke", action="store_true")
    mode.add_argument("--expect")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--weights", type=Path)
    a = parser.parse_args()
    frozen = design(a.data)
    if a.plan:
        print(p.pack(dict(plan=frozen, sha256=p.pin(frozen))))
    else:
        if not a.smoke:
            check(
                p.pin(frozen) == a.expect and a.out and a.weights and p.file_hash(a.weights) == WEIGHTS,
                "check the frozen plan, output and weights",
            )
        asyncio.run(run(a, frozen))
