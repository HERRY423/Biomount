"""One fixed, read-only tool on a local Biomni ReAct graph. No labels or judge imports."""

import argparse
from contextlib import closing, redirect_stdout
from hashlib import sha256
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter_ns
from uuid import uuid4

HERE = Path(__file__).resolve().parent
ORDER = (("direct", 0), ("radar", 0), ("radar", 1), ("direct", 1))
MODEL = "3605803b982cb64aead44f6c1b2ae36e3acdb41d8e46c8a94c6533bc4c67e597"
CATALOG = "6098bffa4a4b052a2ec519022ab1a73c9a093f34d5186a9cf50ca6276ded3daf"
REACT = "bc6f1202e9c65419642d71093bffd7362a976c3b5ceddba770568ba8f0029ae5"
CONFIG = dict(threads=3, n_batch=1024, context=2048, max_tokens=16, temperature=0, seed=0)
GRAMMAR = r'root ::= "[" [12] ",\"" ("review" | "hold" | "block") "\"]"'
SYSTEM = (
    "Audit public database record identity. Match only the given fields. Do not make a clinical judgment."
)
RULE = """One ALT has different before and after groups. Find that ALT in the query's alt list (position 1 or 2).
Check its submitted ids against the table's allele_id. For number A, ids follow the alt list. For R, ids start with one extra reference slot.
If the array length is wrong, use hold. Otherwise, if the assigned ID differs, use block. If equal, use review.
When available, a verified radar finding identifies the changed ALT. identity_unresolved means the ID cannot be assigned. identity_mismatch means the assigned ID conflicts.
Return only [position,"review"], [position,"block"] or [position,"hold"]. Always give the changed ALT position, even on block or hold."""


def check(ok, why):
    if not ok:
        raise ValueError(why)


def pack(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":"))


def digest(data):
    return sha256(data).hexdigest()


def text_hash(obj):
    return digest(pack(obj).encode())


def prompt(data):
    return (
        f"<|im_start|>system\n{SYSTEM}<|im_end|>\n<|im_start|>user\n{RULE}\n"
        f"{pack(data)}<|im_end|>\n<|im_start|>assistant\n"
    )


def vcf(record):
    chrom, pos = record["locus"].split(":")
    fields = [
        chrom,
        pos,
        ".",
        record["ref"],
        ",".join(record["alt"]),
        ".",
        "PASS",
        "ALLELEID=" + ",".join(record["ids"]),
    ]
    header = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38",
        "##source=Biomount-synthetic-merge",
        f'##INFO=<ID=ALLELEID,Number={record["number"]},Type=Integer,Description="Submitted IDs">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    return ("\n".join(header + ["\t".join(fields)]) + "\n").encode()


def screen(record, bm, catalog):
    raw = vcf(record)
    with tempfile.TemporaryDirectory() as dest:
        path = Path(dest) / "query.vcf"
        path.write_bytes(raw)
        env = {k: os.environ[k] for k in ("PATH", "SystemRoot", "TMPDIR") if k in os.environ}
        env.update(
            PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"
        )
        result = subprocess.check_output(
            [
                str(bm),
                "--mode",
                "offline",
                "radar",
                str(path),
                "--shards",
                str(catalog),
                "--expect",
                CATALOG,
                "--json",
            ],
            env=env,
            timeout=90,
        )
    report = json.loads(result)
    check(report["release"]["manifest_sha256"] == CATALOG and not report["omitted"], "wrong catalog")
    check(report["inputs"][0]["decoded_sha256"] == digest(raw), "wrong query file")
    return report


def project(report):
    return [
        dict(alt=r["matched"].split("-")[-1], allele_id=str(r["allele_id"]), kind=r["kind"])
        for r in report["findings"]
    ]


def plan():
    questions = (HERE / "questions.json").read_bytes()
    queries = json.loads(questions)
    check(queries and list(queries) == sorted(queries), "missing or misordered packets")
    for key, row in queries.items():
        check(text_hash(row)[:16] == key, "wrong packet")
    spec = dict(
        order=ORDER,
        model=MODEL,
        catalog=CATALOG,
        config=CONFIG,
        solver=digest(Path(__file__).read_bytes()),
        grammar=GRAMMAR,
        questions=digest(questions),
        react=REACT,
        n=len(queries),
        model_calls=4 * len(queries),
        biomni="0.0.8",
        langchain_core="1.9.5",
        langgraph="1.3.4",
        llama_cpp_python="0.3.19",
    )
    return queries, spec


def step(record, arm, bm, catalog, generate):
    """The host fixes exactly one read. Biomni dispatches the call and routes its result to the adapter."""
    from biomni.agent.react import react
    from langchain_core.messages import AIMessage, ToolMessage
    from langchain_core.tools import StructuredTool

    result = {}
    seen = []

    def read_comparison():
        """Look up the two approved public records for the current audit query."""
        check(not seen, "repeated tool dispatch")
        start = perf_counter_ns()
        body = dict(record)
        if arm == "radar":
            result["report"] = screen(record, bm, catalog)
            body["radar"] = project(result["report"])
        result["tool_ns"] = perf_counter_ns() - start
        seen.append(body)
        return body

    class Local:
        def bind_tools(self, tools):
            check([t.name for t in tools] == ["read_comparison"], "unexpected menu")
            return self

        def invoke(self, messages, config=None):
            check(messages[0].content == SYSTEM and messages[1].content == RULE, "wrong task")
            if len(messages) == 2:
                request = dict(name="read_comparison", id="lookup", args={})
                return AIMessage(content="", tool_calls=[request])
            last = messages[-1]
            check(
                len(messages) == 4
                and isinstance(last, ToolMessage)
                and last.tool_call_id == "lookup"
                and last.name == "read_comparison",
                "wrong graph step",
            )
            data = json.loads(last.content)
            check(seen == [data] and "answer" not in result, "tool returned an error or repeated a turn")
            message = prompt(data).encode()
            result.update(tool=text_hash(data), prompt=digest(message))
            begin = perf_counter_ns()
            result.update(generate(message))
            result["inference_ns"] = perf_counter_ns() - begin
            return AIMessage(content=result["answer"])

    start = perf_counter_ns()
    agent = react.__new__(react)
    agent.system_prompt = SYSTEM
    agent.use_tool_retriever = False
    agent.app = agent._create_custom_react_agent(
        Local(), [StructuredTool.from_function(read_comparison)], None
    )
    with redirect_stdout(io.StringIO()):
        _, answer = agent.go(RULE)
    result["wall_ns"] = perf_counter_ns() - start
    check(len(seen) == 1 and result["answer"] == answer, "missing tool or model reply")
    return result


def complete(model, raw):
    import llama_cpp

    model.reset()
    tokens = model.tokenize(raw, add_bos=False, special=True)
    result = model.create_completion(
        prompt=tokens,
        seed=0,
        temperature=0,
        repeat_penalty=1.0,
        max_tokens=CONFIG["max_tokens"],
        echo=False,
        grammar=llama_cpp.LlamaGrammar.from_string(GRAMMAR, verbose=False),
    )
    usage = result["usage"]
    check(usage["prompt_tokens"] == len(tokens), "input token count")
    return dict(
        answer=result["choices"][0]["text"],
        input_tokens=len(tokens),
        output_tokens=usage["completion_tokens"],
    )


def run(args, queries, spec):
    import importlib
    from importlib.metadata import version

    check(text_hash(spec) == args.expect, "wrong plan")
    for name in ("biomni", "langgraph", "langchain_core", "llama_cpp_python"):
        check(version(name) == spec[name], "different " + name)
    mod = importlib.import_module("biomni.agent.react")
    check(digest(Path(mod.__file__).read_bytes()) == REACT, "wrong graph implementation")
    import llama_cpp

    grammar = llama_cpp.LlamaGrammar.from_string(GRAMMAR, verbose=False)
    check(grammar is not None, "grammar could not be loaded")
    bm = args.bm.absolute()
    catalog = args.catalog.resolve()
    check(digest((catalog / "radar.json").read_bytes()) == CATALOG, "wrong catalog")
    if args.exercise:
        for key, row in queries.items():
            for arm in ("direct", "radar"):
                result = step(row, arm, bm, catalog, lambda _: dict(answer="stub"))
                print(pack(dict(key=key, arm=arm, **result)), flush=True)
        return
    with args.weights.open("rb") as file:
        check(hashlib.file_digest(file, "sha256").hexdigest() == MODEL, "wrong model")
    args.out.mkdir(mode=0o700)
    for arm, repeat in ORDER:
        start = perf_counter_ns()
        model = llama_cpp.Llama(
            model_path=str(args.weights),
            n_ctx=2048,
            n_batch=1024,
            n_threads=3,
            n_threads_batch=3,
            seed=0,
            verbose=False,
        )
        dest = args.out / f"{arm}-{repeat}.jsonl"
        with closing(model) as m, dest.open("x") as stream:
            header = dict(
                plan=args.expect, arm=arm, repeat=repeat, run=uuid4().hex, load_ns=perf_counter_ns() - start
            )
            print(pack(header), file=stream, flush=True)
            for key, row in queries.items():
                result = step(row, arm, bm, catalog, lambda raw: complete(m, raw))
                print(pack(dict(key=key, **result)), file=stream, flush=True)
        print(dest.name, (perf_counter_ns() - start) / 1e9, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--plan", action="store_true")
    cli.add_argument("--exercise", action="store_true", help="dispatch both tools with a stub, no scores")
    cli.add_argument("--bm", type=Path)
    cli.add_argument("--catalog", type=Path)
    cli.add_argument("--weights", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--expect")
    args = cli.parse_args()
    queries, spec = plan()
    if args.plan:
        print(pack(dict(plan=spec, sha256=text_hash(spec))))
    elif not (args.bm and args.catalog and args.expect and (args.exercise or (args.out and args.weights))):
        cli.error("provide --expect, --bm, --catalog and --weights/--out or --exercise")
    else:
        run(args, queries, spec)
