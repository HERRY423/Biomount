"""Scripts can combine host grants, never manufacture capabilities or open arbitrary files."""

import asyncio
from datetime import timedelta
from hashlib import sha256
import json
import os
import subprocess
import sys

import pytest

import biomount as bm
from biomount import batch_delta, code_channel, code_host


def _editions(tmp):
    t = tmp / "t.tsv"
    t.write_text("id\tgroup\tlog2FoldChange\tpadj\nK\tA\t2\t0.01\nN\tA\t0.1\t0.9\nZ\tA\t1\tNA\n")
    with bm.session("locked", root=tmp / "first", public=True) as source:
        row = source.bind_table(t, key="id", identity=["group"])["K"]
        source.claim("up", (row.log2fc > 1) & (row.padj < .05))
        source.claim("high", row.log2fc > 1)
    old = bm.open_session(source.lock, expect_lock=source.receipt["sha256"])
    t.write_text("id\tgroup\tlog2FoldChange\tpadj\nK\tA\t-1\t0.02\nB\tA\t4\t0.01\nZ\tA\t2\tNA\n")
    return old, old.advance(tmp / "current", {"@e1": {"path": t}})


def _rpc(tmp, opts, calls):
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(BIOMOUNT_DATA_DIR=str(tmp / "data"), BIOMOUNT_CACHE_DIR=str(tmp / "cache"))
    requests = [("initialize", {"protocolVersion": "2025-11-25", "capabilities": {}}), ("tools/list", {})] + calls
    raw = "".join(json.dumps(dict(jsonrpc="2.0", id=i, method=m, params=p)) + "\n" for i, (m, p) in enumerate(requests))
    proc = subprocess.run([sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", "serve", *opts],
                          env=env, input=raw, capture_output=True, text=True, timeout=45)
    assert proc.returncode == 0, proc.stderr
    return {o["id"]: o for o in map(json.loads, proc.stdout.splitlines()) if "id" in o}


def _call(*script):
    return ("tools/call", dict(name="epistemic_exec", arguments=dict(script=list(script))))


def test_two_tool_default_and_discovery(tmp_path):
    replies = _rpc(tmp_path, [], [
        ("tools/call", {"name": "schema_search", "arguments": {"domain": "lookup/variant_normalize"}}),
        _call(dict(op="lookup", name="variant_normalize", arguments={"build": "GRCh38", "variant": "11-5227002-T-A"})),
        _call(dict(op="lookup", name="rna_qc", arguments={})),
        ("tools/call", dict(name="gene_lookup", arguments={"gene": "TP53"})),
        ("resources/list", {}), ("skills/list", {})])
    tools = replies[1]["result"]["tools"]
    assert [t["name"] for t in tools] == ["schema_search", "epistemic_exec"]
    assert len(json.dumps(tools, separators=(",", ":"))) < 2200
    for t in tools:
        assert t["annotations"] == dict(readOnlyHint=True, destructiveHint=False, idempotentHint=True, openWorldHint=False)
        assert t["outputSchema"]["required"] == ["results"]
    script = tools[-1]["inputSchema"]["properties"]["script"]
    assert script["items"]["properties"]["op"]["enum"] == ["lookup"]
    assert json.loads(replies[2]["result"]["content"][0]["text"]) == replies[2]["result"]["structuredContent"]
    assert tools[-1]["execution"] == {"taskSupport": "optional"}
    assert replies[2]["result"]["structuredContent"]["results"][0]["schema"]["name"] == "variant_normalize"
    assert replies[3]["result"]["structuredContent"]["results"][0]["results"][0]["status"] == "normalized"
    assert replies[4]["result"]["isError"] and replies[5]["error"]["code"] == -32601
    assert replies[6]["result"]["resources"] and replies[7]["result"]["skills"]


def test_batch_four_states_and_projection_limits(tmp_path):
    before, view = _editions(tmp_path)
    channel = code_channel.CodeChannel(review=view, previous=before)
    script = [dict(op="tables"), dict(op="claims"),
              dict(op="batch", table="@e1", rule=["all", ["<", "padj", .05], [">", "log2fc", 1]], limit=1),
              dict(op="report", template="Figure 1\n\n@status:up, @val:high")]
    tables, rows, batch, report = channel.execute(script)
    assert tables["tables"][0]["current"] == 3
    assert rows["total"] == 2
    assert batch["rows"] == 4 and batch["baseline"]["falsified"] == 2
    assert batch["changed"] == 4 and batch["added"] == batch["removed"] == 1
    assert batch["events"] == dict(lost_evidence=2, now_false=1, now_supported=1)
    assert batch["examples"][0]["id"] == "B" and batch["omitted"] == 3
    assert report["narrative_invalidation_diff"][0]["paragraph"] == 2
    assert not report["narrative_verified"]
    check = batch_delta.run(view, table_id="@e1", rule=["merge", [">", "log2fc", 0], ["<", "log2fc", 0]])
    assert check["current"]["conflicted"] == 3
    for invalid in ["import os", [], [{"op": "tables"}]*16, [{"op": "read", "path": str(view.path)}],
                    [{"op": "batch", "table": str(view.path), "rule": ["<", "padj", 1]}],
                    [{"op": "batch", "table": "@e1", "rule": ["<", "padj", 5]}],
                    [{"op": "batch", "table": "@e1", "rule": ["sql", "select", "*"]}],
                    [{"op": "batch", "table": "@e1", "rule": ["<", "padj", .05], "limit": 500}],
                    [{"op": "report", "template": "@val:no_claim"}],
                    [{"op": "lookup", "name": "variant_normalize"}], [{"op": "daemon", "uri": "file:///etc/passwd"}]]:
        refusal = channel.call("epistemic_exec", {"script": invalid})
        assert refusal["isError"] and str(tmp_path) not in str(refusal)
    view.sources.parsed["@e1"]["current"][1]["K"][1]["group"] = "B"
    with pytest.raises(ValueError, match="identity"):
        batch_delta.run(view, table_id="@e1", rule=[">", "log2fc", 1])


def test_combined_host_profile_pins_cache_and_both_editions(tmp_path):
    prior, view = _editions(tmp_path)
    with bm.evidence_cache(tmp_path / "cache.db") as cache:
        snapshot = cache.index(view.path, expect_lock=view.pin)["snapshot_sha256"]
    config = tmp_path / "profile.json"
    settings = dict(locked="current/biomount.lock", expect_lock=view.pin,
                    previous_lock="first/biomount.lock", previous_pin=prior.pin,
                    evidence_cache="cache.db", expect_snapshot=snapshot, require_claim=["up"])
    config.write_text(json.dumps(settings))
    replies = _rpc(tmp_path, ["--profile", str(config)], [
        ("tools/call", {"name": "schema_search", "arguments": {"domain": "all"}}),
        _call(dict(op="report", template="Status @status:up."),
              dict(op="query", expression=["<", ["@e1", "K", "padj"], .05]), dict(op="triage", limit=1)),
        ("resources/list", {})])
    allowed = replies[2]["result"]["structuredContent"]["results"][0]["operations"]
    assert {"batch", "triage", "query", "accept", "report"} <= set(allowed) and "lookup" not in allowed
    result = replies[3]["result"]["structuredContent"]["results"]
    assert result[0]["invalidated"] == 1 and result[1]["state"] == "supported" and result[2]["advisory_only"]
    assert replies[4]["error"]["code"] == -32601
    for cfg in ({**settings, "http_config": "insecure.json"}, {"launch": "python"}, {"lookup": 1}, {},
                {"lookup": False}, {"lookup": False, "session": "test"}):
        config.write_text(json.dumps(cfg))
        with pytest.raises(ValueError):
            code_host._options(["--profile", str(config)])


def test_named_radar_and_native_summaries_on_real_stdio(tmp_path, upstream):
    from biomount import brief_cli, native_packs
    name = "private-source.tsv"
    path = tmp_path / name
    path.write_bytes(upstream("treatment_mCherry_hND6_.deseq2.results.tsv").read_bytes())
    allow = {}
    for key, cmd in [("scan", ["radar"]), ("table", ["pack", "run", native_packs.DE])]:
        output = tmp_path / (key + ".json")
        assert brief_cli.main([*cmd, str(path), "--out", str(output)]) == 0
        allow[key] = dict(files=[name], sha256=sha256(output.read_bytes()).hexdigest())
    allow["table"]["pack"] = native_packs.DE
    allow["public"] = dict(demo=True, examples=True)
    config = tmp_path / "profile.json"
    config.write_text(json.dumps(dict(screens=allow)))
    replies = _rpc(tmp_path, ["--profile", str(config)], [
        ("tools/call", {"name": "schema_search", "arguments": {"domain": "screen"}}),
        _call(dict(op="screen", name="scan"), dict(op="screen", name="table"), dict(op="screen", name="public")),
        _call(dict(op="screen", name="scan", path=name)),
        _call(dict(op="screen", name="scan", examples=True)),
        _call(dict(op="screen", name="table", settings={"alpha": .9})),
        _call(dict(op="screen", name="other")),
        _call(dict(op="lookup", name="variant_normalize")),
    ])
    tools = replies[1]["result"]["tools"]
    assert [t["name"] for t in tools] == list(code_channel.NAMES)
    assert all(t["annotations"]["readOnlyHint"] and not t["annotations"]["openWorldHint"] for t in tools)
    schema, = replies[2]["result"]["structuredContent"]["results"]
    assert schema["names"] == sorted(allow) and set(schema["schema"]["properties"]) == {"op", "name"}
    scan, table, demo = replies[3]["result"]["structuredContent"]["results"]
    assert scan["counts"] == table["missing"] == dict(raw_and_adjusted_missing=22)
    assert table["receipt_file_sha256"] == allow["table"]["sha256"]
    assert scan["receipt_file_sha256"] == allow["scan"]["sha256"]
    assert "examples" not in scan and len(demo["examples"]) == 5
    assert name not in json.dumps(replies) and "ENSMUSG" not in json.dumps([scan, table])
    assert all(replies[i]["result"]["isError"] for i in range(4, 9))
    path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="approved receipt"):
        native_packs.mount_screens(tmp_path, allow)


def test_screen_names_cannot_expand_host_capabilities(tmp_path):
    from biomount import native_packs
    config = tmp_path / "cfg.json"
    for extra in (dict(http_config="team.json"), dict(lookup=True), dict(session="here"), dict(connect_daemon="d")):
        config.write_text(json.dumps(dict(extra, screens={"a": dict(demo=True)})))
        with pytest.raises(ValueError, match="offline stdio"):
            code_host._options(["--profile", str(config)])
    for case in (dict(demo=True, files=["sample.bib"]), dict(demo=True, pack="other/unknown"),
                 dict(files=["article.bib"]), dict(files=["../article.bib"], sha256="a"*64),
                 dict(files=["a.bib"], sha256="b"*64, settings={"public": "2026-12-18"}),
                 dict(demo=True, examples=1), dict(demo=True, native="library.so")):
        with pytest.raises(ValueError):
            native_packs.mount_screens(tmp_path, {"a": case})
    cases = {"a": dict(demo=True)}
    ch = code_channel.CodeChannel(screens=native_packs.mount_screens(tmp_path, cases))
    with pytest.raises(ValueError, match="HTTP"):
        ch.restrict_http()
    data, = ch.execute([dict(op="screen", name="a")])
    data["counts"].clear()
    assert ch.execute([dict(op="screen", name="a")])[0]["counts"]


def test_private_approval_workflow_and_no_script_promotion(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client
    prompts = []
    async def accept(context, params):
        prompts.append(params)
        return mcp.types.ElicitResult(action="accept", content={"confirm": True})

    async def run():
        root = tmp_path / "private"
        command = mcp.StdioServerParameters(command=sys.executable, args=[
            "-m", "biomount", "--mode", "offline", "serve", "--code", "--session", str(root)])
        async with stdio_client(command) as (rd, wr):
            async with mcp.ClientSession(rd, wr, read_timeout_seconds=timedelta(seconds=45),
                                         elicitation_callback=accept) as client:
                await client.initialize()
                assert not (await client.list_tools()).tools[-1].annotations.readOnlyHint
                async def invoke(*ops):
                    return await client.call_tool("epistemic_exec", {"script": list(ops)})
                lookup = dict(op="lookup", name="variant_normalize",
                              arguments=dict(variant="11-5227002-T-A", build="GRCh38"))
                assert (await invoke(lookup, {"op": "write"})).isError
                first = await invoke(lookup)
                handle = first.structuredContent["results"][0]["evidence"]["handle"]
                assert handle == "@e1"
                fields = await invoke(dict(op="fields", handle=handle, search="status"))
                path = ["results", 0, "status"]
                assert any(f["path"] == path for f in fields.structuredContent["results"][0]["fields"])
                proposal = dict(op="propose", id="stable", tests=[
                    dict(handle=handle, path=path, op="==", value="normalized")])
                assert (await invoke(proposal, lookup)).isError
                answer = await invoke(proposal)
                assert answer.structuredContent["results"][0]["confirmed"]
                assert len(prompts) == 1 and "normalized" in prompts[0].message
                assert (await invoke(dict(op="promote_public"))).isError
        lock = root / "biomount.lock"
        v = bm.open_session(lock, expect_lock=sha256(lock.read_bytes()).hexdigest())
        assert v.config["reviewed"]["stable"]["via"] == "mcp_form"
        spec = dict(name="redacted", claims={"stable": "normalized"}, public_text=["normalized"],
                    fields=[{"handle": "@e1", "path": ["results", 0, "status"], "as": "status"}])
        confirmed = v.preview_public(spec)
        public = v.promote_public(tmp_path / "release", spec, expect_promotion=confirmed["promotion_sha256"])
        assert public.rows["normalized"]["current"] == "supported"
        assert all(b"11-5227002-T-A" not in f.read_bytes() for f in public.path.parent.rglob("*") if f.is_file())
    asyncio.run(run())


def test_code_mode_mcp_task_matches_synchronous_read(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client
    from mcp.types import CallToolResult
    _, v = _editions(tmp_path)
    async def run():
        proc = mcp.StdioServerParameters(command=sys.executable, args=[
            "-m", "biomount", "serve", "--code", "--locked", str(v.path), "--expect-lock", v.pin])
        async with stdio_client(proc) as (rd, wr):
            async with mcp.ClientSession(rd, wr, read_timeout_seconds=timedelta(seconds=30)) as client:
                await client.initialize()
                args = {"script": [dict(op="batch", table="@e1", rule=["<", "padj", .05])]}
                expected = await client.call_tool("epistemic_exec", args)
                tasks = client.experimental
                ticket = await tasks.call_tool_as_task("epistemic_exec", args)
                result = await tasks.get_task_result(ticket.task.taskId, CallToolResult)
                assert not result.isError and result.structuredContent == expected.structuredContent
    asyncio.run(run())


def test_batch_can_bind_a_public_table_without_materialized_claims(tmp_path):
    path = tmp_path / "values.tsv"
    path.write_text("id\tlog2FoldChange\tpadj\nA\t2.1\t.01\nB\t-0.1\t.01\n")
    other = tmp_path / "other.tsv"
    other.write_text("id\tlog2FoldChange\tpadj\nA\t-1.3\t.02\nB\t-0.3\t.02\n")
    with bm.session("bulk", root=tmp_path / "public", public=True) as s:
        s.bind_table(path, key="id")
        s.bind_table(other, key="id")
    view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    channel = code_channel.CodeChannel(review=view)
    assert channel.operations == {"batch", "tables", "assess"}
    task = dict(op="batch", table="@e1", rule=[">", "log2FoldChange", 1])
    assert channel.execute([task])[0]["current"]["supported"] == 1
    assert channel.execute([{**task, "rule": [">", "log2FoldChange", 3]}])[0]["current"]["supported"] == 0
    failed, = channel.execute([{**task, "checks": [dict(check="direction", left="@e1", right="@e2")]}])
    assert failed["blocked"] and "current" not in failed
    assert failed["failures"][0]["conflicted"] == ["A"]


def test_ambiguous_stdio_program_rejected_before_dispatch():
    prefix = '{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"epistemic_exec","arguments":'
    requests = [prefix + args + '}}' for args in ('{"script":[],"script":[]}', '{"script":[NaN]}',
                                                     '{"script":[1e-989]}')]
    command = [sys.executable, "-m", "biomount", "--mode", "offline", "serve"]
    proc = subprocess.run(command, input="\n".join(requests)+"\n", timeout=30,
                          capture_output=True, text=True, check=True)
    assert [json.loads(line)["error"]["code"] for line in proc.stdout.splitlines()] == [-32700] * 3


def test_discover_executable_schemas_and_request_only_the_delta(tmp_path):
    before, view = _editions(tmp_path)
    channel = code_channel.CodeChannel(review=view, previous=before)
    schema = channel.search("batch")["schema"]
    assert schema["required"] == ["op", "table", "rule"]
    assert schema["properties"]["op"] == {"const": "batch"} and schema["additionalProperties"] is False
    report, = channel.execute([dict(op="report", template="Figure 1\n\n@status:up", include_markdown=False)])
    assert report["rendered"] == [2] and report["invalidated"] == 1 and "markdown" not in report
    assert report["lock_sha256"] == view.pin
    for op in code_channel._USAGE:
        assert code_channel._statement(op)["properties"]["op"]["const"] == op
    batch = channel.call("epistemic_exec", dict(script=[dict(op="batch", table="@e1", rule=[">", "log2fc", 1])]))
    assert json.loads(batch["content"][0]["text"])["results"][0]["rows"] == 4


def test_field_search_can_reach_last_value_in_wide_private_result(tmp_path):
    from biomount import evidence_session
    with bm.session("wide", root=tmp_path / "wide") as capture:
        evidence_session.record_tool("example", {}, {"structuredContent": {"rows": [
            {"score": i, "other": True} for i in range(84)]}})
        host = code_channel.CodeChannel(lookup=True, capture=capture)
        request = dict(op="fields", handle="@e1", search="score")
        first, = host.execute([request])
        last, = host.execute([{**request, "offset": 80}])
        assert first["matches"] == last["matches"] == 84 and first["next_offset"] == 20
        assert last["next_offset"] is None and last["fields"][-1] == {"path": ["rows", 83, "score"], "value": 83}


def test_aligned_vectors_match_every_scalar_state_across_block_boundaries(tmp_path):
    from collections import Counter
    import random
    from biomount import execution, belnap
    rng = random.Random(7001)
    files = [tmp_path / "old.tsv", tmp_path / "new.tsv"]
    for j, path in enumerate(files):
        rows = [f"α{i:04}\t{rng.choice(['a','b','both','x','NA'])}\t"
                f"{rng.choice(['1.5','2','3','NA','0.2'])}\n" for i in range(j*15, 2053+j*15)]
        rng.shuffle(rows)
        path.write_text("id\tclass\teffect\n" + "".join(rows), encoding="utf-8")
    with bm.session("study", root=tmp_path / "study", public=True) as s:
        s.bind_table(files[1], key="id", before=files[0])
    view = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    bank = batch_delta.Columns(view)
    a = ["labels", "class", [["a"], ["b"], ["both"]]]
    b = ["in", "class", ["a", "x"]]
    c = ["between", "effect", [1, 2]]
    e = ["not", ["<", "effect", 0.5]]
    for rule in (a, ["all", b, c, e], ["merge", ["any", a, b], ["not", c], e]):
        result = batch_delta.run(view, table_id="@e1", rule=rule, columns=bank)
        pin = sha256(execution.digest([view.pin, "@e1", rule, {}]).encode())
        events = Counter()
        for i in range(2068):
            name = f"α{i:04}"
            def oracle(expr):
                op = expr[0]
                if op in ("all", "any", "not", "merge"):
                    sides = zip(*(oracle(e) for e in expr[1:]))
                    return tuple(belnap.combine(op, states) for states in sides)
                test = dict(op=op, value=expr[2], inputs=[dict(handle="@e1", path=[name, expr[1]])])
                pair = view.sources.evaluate(test)
                return tuple(belnap.Truth.of(pair[k]["state"]) for k in ("baseline", "current"))
            before, after = oracle(rule)
            if before != after:
                events[belnap.transition(before, after)] += 1
            raw = name.encode()
            pin.update(len(raw).to_bytes(2, "big") + raw + bytes([before.value, after.value]))
        assert result["events"] == events and result["delta_sha256"] == pin.hexdigest()
        assert result["added"] == result["removed"] == 15
        assert result == batch_delta.run(view, table_id="@e1", rule=rule, columns=bank)
