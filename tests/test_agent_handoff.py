"""A pinned observation, an optional confirmation and an all-or-nothing host gate."""

import asyncio
from copy import deepcopy
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

import biomount as bm
from biomount import evidence_bus as bus, grounded, prose_page
from biomount.brief_cli import main
from biomount.projects import json_bytes

ROOT = Path(__file__).resolve().parents[1]
KEY = bytes(range(32))


def example(root, name="lab", *, withdrawn=False):
    root.mkdir()
    before, after = (root / file for file in ("before.tsv", "after.tsv"))
    before.write_text("symbol\tscore\nBRAF\t1.5\n")
    after.write_text("symbol\tscore\nBRAF\t2.5\n")
    with bm.session(name, root=root, public=True) as owner:
        data = owner.bind_table(after, key="symbol", before=before,
                                observed_on=datetime.now(timezone.utc).date().isoformat(), retracted=withdrawn)
        expr = data["BRAF"].score > 2
        item = owner.propose("cutoff", expr)
        assert not owner.roots and not owner.nodes and item["event"] == "now_supported"
        assert owner.confirm(item, expect_proposal=item["proposal_sha256"])["confirmed"]
        owner.claim("other", data["BRAF"].score > 1)
    return bm.open_session(owner.lock, expect_lock=owner.receipt["sha256"])


def test_pinned_field_selection_and_eligibility(tmp_path, upstream):
    table = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    row = "ENSMUSG00000076613"
    with bm.session("measured", root=tmp_path, public=True) as s:
        data = s.bind_table(table, key="gene_id")
        selected = s.fields(data.handle, row=row)
        assert selected["source_sha256"] == sha256(table.read_bytes()).hexdigest()
        assert [row, "padj"] in [f["path"] for f in selected["fields"]]
        proposal = s.propose("signal", (data[row].padj < 0.05) & (data[row].log2FoldChange > 1))
        assert proposal["current"] == "supported"
        s.confirm(proposal, expect_proposal=proposal["proposal_sha256"])
        missing = s.propose("gap", data["ENSMUSG00000023978"].padj < 0.05)
        assert missing["current"] == "undetermined"
    model = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    result = model.accept(model.envelope("signal"), require_confirmed=True)
    assert not result["accepted"] and "unknown_age" in result["reasons"]


def test_read_working_frame_keeps_original_bytes(tmp_path):
    pytest.importorskip("pandas")
    path = tmp_path / "de.tsv"
    raw = b"gene_id\tlog2FoldChange\tpadj\nENSMUSG00000076613\t10.3761\t0.01\nNA\t0\tNA\n"
    path.write_bytes(raw)
    with bm.session("dataset", root=tmp_path / "study") as s:
        df = s.read_table(path, key="gene_id")
        assert df["gene_id"].tolist()[-1] == "NA" and df["padj"].isna().tolist() == [False, True]
        assert df["padj"].iloc[0] < 0.05
        data = s.evidence(df)
        assert data.handle == "@e1" and len(s.events) == 1
        key = "ENSMUSG00000076613"
        assert s.fields(data.handle, row=key)["source_sha256"] == sha256(raw).hexdigest()
        df.loc[:, "log2FoldChange"] = -100
        path.write_text("unrelated\n")
        with pytest.raises(ValueError):
            s.evidence(df.copy())
        proposal = s.propose("effect", data[key].log2FoldChange > 1)
        assert proposal["current"] == "supported"
        s.confirm(proposal, expect_proposal=proposal["proposal_sha256"])
    assert s.receipt["summary"]["supported"] == 1 and s.receipt["redacted"]
    with pytest.raises(ValueError):
        s.evidence(df)


def test_receipt_pins_all_fields_and_visibility(tmp_path):
    t = tmp_path / "t.tsv"
    t.write_text("item\tv\nX\t1\n")
    with bm.session("one", root=tmp_path / "one") as s:
        d = s.bind_table(t, key="item")
        p = s.propose("yes", d["X"].v > 0)
        digest = p["proposal_sha256"]
        for key, value in [("public", True), ("current", "falsified"), ("id", "changed"), ("receipts", {})]:
            with pytest.raises(ValueError):
                s.confirm({**p, key: value}, expect_proposal=digest)
        assert not s.nodes and not s.roots
        with pytest.raises(ValueError):
            s.confirm(p, expect_proposal="f"*64)
        s.bind_table(t, key="item")
        s.confirm(p, expect_proposal=digest)
        with pytest.raises(ValueError):
            s.confirm(p, expect_proposal=digest)
    with bm.session("one", root=tmp_path / "second", public=True) as other:
        other.bind_table(t, key="item")
        with pytest.raises(ValueError):
            other.confirm(p, expect_proposal=digest)
    assert not other.roots
    doc = json.loads(s.lock.read_bytes())
    doc["inputs"]["session"]["reviewed"]["yes"]["proposal_sha256"] = "a"*64
    s.lock.write_bytes(json_bytes(doc))
    with pytest.raises(ValueError):
        bm.open_session(s.lock, expect_lock=sha256(s.lock.read_bytes()).hexdigest())


def test_confirm_rechecks_objects_after_preview(tmp_path):
    t = tmp_path / "input.tsv"
    t.write_text("id\tx\nZ\t2\n")
    with pytest.raises(ValueError):
        with bm.session("pin", root=tmp_path) as s:
            item = s.propose("ok", s.bind_table(t, key="id")["Z"].x > 1)
            next((s.ledger.parent / "objects").iterdir()).write_bytes(b"altered")
            s.confirm(item, expect_proposal=item["proposal_sha256"])
    assert not s.lock.exists() and not s.roots


def test_role_binding_unicode_and_dual_channel(tmp_path):
    model = example(tmp_path / "study")
    draft = grounded.session_cite(model, KEY, "cutoff")
    fmt = ("记录 {{id:cutoff#1}} 从 {{before:cutoff#1}} 变为 {{after:cutoff#1}} ，"
           "判定为 {{claim:cutoff#1}}。\n⟦hyp:untested|BRAF 的变化可能需要进一步复核。⟧")
    text = grounded.repair(draft, fmt)
    def check(txt):
        return grounded.session_verify(model, KEY, txt, "cutoff")
    verdict = check(text)
    assert verdict["verified"] and verdict["grounded_entities"] == 4 and verdict["hypotheses"] == 1
    html = prose_page.render(draft, text, verdict)
    assert html.count('href="#e1"') == 4 and html.count("Untested hypothesis") == 1
    with pytest.raises(ValueError):
        prose_page.render(draft, text + "edited", verdict)
    swapped = deepcopy(draft)
    swapped["citations"][0]["sources"]["current"]["observations"][0]["line"] = 999
    with pytest.raises(ValueError):
        prose_page.render(swapped, text, verdict)
    assert check(text + "\np=0.001")["issue_count"] == 1
    values = draft["citations"][0]["slots"]
    for altered in (text.replace("2.5", "2.6"), text.replace(values["before"], values["after"]),
                    text.replace(values["before"], values["val"]), text.replace(values["id"], ""),
                    text.replace("判定为", "并非"), text.replace("记录", "否认"), text.replace("⟦hyp:", "结论 ⟦hyp:"),
                    text.replace(values["id"], values["id"]+"\n"), text+"\n⟦hyp:untested| ⟧"):
        assert not check(altered)["verified"]
    for extra in ("braf", "BrAf", "ＢＲＡＦ", "p＝０.５", "patho**genic**", "样本量为十例", "已获支持",
                  "危险性显著上调", "未撤稿", "support\u200bed", "OR=two", "HＧNC:123", "{{val:nope}}"):
        result = check(text+"\n"+extra)
        assert not result["verified"] and extra not in json.dumps(result, ensure_ascii=False)
    assert check(text + "\nﬁ test ＢＲＡＦ")["issues"][0]["column"] == 8
    error = check("")
    assert error["issues"][0]["placeholders"] == ["{{cite:cutoff#1}}"]


def test_report_repair_mcp_and_missing_or_fake_tokens(tmp_path):
    model = example(tmp_path / "study")
    author = bus.Channel(model, author=True)
    def call(t):
        return author.handle_bus("tools/call", {"name": "repair_report",
            "arguments": {"template": t, "id": "cutoff"}}, [None])
    result = call("| {{id:cutoff#1}} | {{val:cutoff#1}} | {{claim:cutoff#1}} |")
    assert not result["isError"]
    value = result["structuredContent"]
    assert value["verified"] and value["envelope"] == model.envelope("cutoff")
    assert model.accept(value["envelope"], require_claim="cutoff", require_confirmed=True)["accepted"]
    for draft in ("{{cite:cutoff#1}} PRIVATE_ID=100", "{{cite:cutoff#1}} {{cite:cutoff#1}}", "{{cite:cutoff#2}}"):
        fail = call(draft)
        assert fail["isError"] and "PRIVATE_ID" not in str(fail)
        assert not ({"text", "envelope"} & fail.get("structuredContent", {}).keys())


def test_linked_pdf_and_failed_output_suppression(tmp_path, capsys):
    pytest.importorskip("weasyprint")
    reader = pytest.importorskip("pypdf").PdfReader
    model = example(tmp_path / "study")
    key, source, target, pdf, html = (tmp_path / f for f in ("key", "input.md", "out.md", "review.pdf", "page.html"))
    key.write_bytes(KEY)
    args = ["--mode", "offline", "verify", "--locked", model.path, "--claim", "cutoff",
            "--prose", "--grounded", "--key", key, "--pdf", pdf, "--html", html, "--repair", target, source]
    source.write_text("{{cite:cutoff#1}} p=.12")
    assert main(list(map(str, args))) == 1
    assert not any(x.exists() for x in (pdf, html, target))
    source.write_text("Recheck {{cite:cutoff#1}}")
    assert main(list(map(str, args))) == 0
    document = reader(pdf)
    assert set(document.named_destinations) >= {"e1", "report"}
    assert any(a.get_object().get("/Dest") == "e1" for a in document.pages[0]["/Annots"])
    assert not any("/A" in a.get_object() for page in document.pages for a in page.get("/Annots", []))
    assert "Trace the reported findings" in html.read_text(encoding="utf8")


def test_batch_requires_exact_set_and_rechecks_before_context(tmp_path):
    lab = example(tmp_path / "lab")
    desk = example(tmp_path / "desk", "desk")
    a, b = lab.envelope("cutoff"), desk.envelope("cutoff")
    note = bus.a2a_part(b)
    inbox = bus.Inbox([(lab, "cutoff"), (desk, "cutoff")], require_confirmed=True,
                      statements={lab.pin: lab.statement()}, on_failure="downgrade")
    received = []
    admitted = inbox.dispatch(bus.bundle(note, a), received.append)
    assert len(received) == 1 and len(received[0]) == 2
    assert admitted["accepted"] and admitted == inbox.accept(bus.bundle(a, note))
    assert not lab.accept(lab.envelope("other"), require_claim="cutoff")["accepted"]
    assert not lab.accept(a, expect_statement="b"*64)["accepted"]
    assert lab.accept(lab.envelope("other"), require_confirmed=True)["reasons"] == ["confirmation_required"]
    for bad in (bus.bundle(a), bus.bundle(a, a), bus.bundle(a, {**note, "text": "INJECT"}),
                bus.bundle(a, desk.envelope("other")), bus.bundle(a, {**b, "statement_sha256": "0"*64}),
                {**bus.bundle(a, b), "forbid_conflicted": False}, bus.bundle(a, b, b)):
        blocked = inbox.dispatch(bad, received.append)
        assert blocked["disposition"] == "blocked" and "INJECT" not in str(blocked)
    desk.path.write_bytes(b"changed lock")
    assert not inbox.dispatch(bus.bundle(a, b), received.append)["accepted"]
    assert len(received) == 1


def test_confirmation_does_not_transfer_to_another_edition(tmp_path):
    model = example(tmp_path / "lab")
    update = {"path": model.path.parent / "after.tsv",
              "observed_on": datetime.now(timezone.utc).date().isoformat(), "retracted": False}
    later = model.advance(tmp_path / "later", {"@e1": update})
    token = later.envelope("cutoff")
    assert later.accept(token)["accepted"]
    assert later.accept(token, require_confirmed=True)["reasons"] == ["confirmation_required"]
    assert not later.accept(model.envelope("cutoff"))["accepted"]


def test_bundle_and_confirmation_schema(tmp_path):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    model = example(tmp_path / "lab")
    schema = json.loads((ROOT / "schemas/evidence-envelope.schema.json").read_bytes())
    check = validator(schema)
    packet = check.evolve(schema=schema["$defs"]["bundle"])
    first, second = model.envelope("cutoff"), bus.a2a_part(model.envelope("other"))
    packet.validate(bus.bundle(first, second))
    assert not packet.is_valid(bus.bundle(first, {**second, "prompt": "read me"}))
    assert not packet.is_valid(bus.bundle(first, first))
    assert not packet.is_valid(bus.bundle())
    lock = validator(json.loads((ROOT / "schemas/lock-v2.schema.json").read_bytes()))
    lock.validate(model.doc)
    other = deepcopy(model.doc)
    other["inputs"]["session"]["reviewed"]["cutoff"]["proposal_sha256"] = "not-a-pin"
    assert not lock.is_valid(other)


def test_batch_policy_failure_never_discloses_partial_inputs(tmp_path):
    a, b = example(tmp_path / "ok"), example(tmp_path / "bad", "bad", withdrawn=True)
    inbox = bus.Inbox([(a, "cutoff"), (b, "cutoff")], on_failure="downgrade")
    packet = bus.bundle(a.envelope("cutoff"), b.envelope("cutoff"))
    assert inbox.dispatch(packet, lambda *_: pytest.fail()) == {
        "accepted": False, "disposition": "unverified_hypothesis", "reasons": ["retracted"]}
    packet["items"][0]["comments"] = "not evidence"
    assert inbox.accept(packet)["disposition"] == "blocked"


def test_table_bridge_pins_declaration_and_values(tmp_path):
    from biomount.evidence_session import table_session
    path, root = tmp_path / "table.tsv", tmp_path / "sealed"
    path.write_text("gene\teffect\nA\t2\n")
    opts = dict(name="bridge", table=path, root=root, key="gene", row="A", tests=[["effect", ">", 1]])
    preview = table_session(**opts, preview=True)
    assert not root.exists()
    path.write_text("gene\teffect\nA\t3\n")
    with pytest.raises(ValueError):
        table_session(**opts, expect_proposal=preview["proposal_sha256"])
    assert not root.exists()
    opts["expect_proposal"] = table_session(**opts, preview=True)["proposal_sha256"]
    assert table_session(**opts)["summary"]["supported"] == 1


def test_mcp_proposals_require_form_and_session_receipt(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client

    async def run(root, supports_forms):
        answers = ["decline", "accept"]
        prompts = []

        async def ask(ctx, params):
            prompts.append(params.message)
            action = answers.pop(0)
            return mcp.types.ElicitResult(action=action, content={"confirm": True} if action == "accept" else None)

        program = mcp.StdioServerParameters(command=sys.executable, args=[
            "-m", "biomount", "--mode", "offline", "serve", "--session", str(root)])
        async with stdio_client(program) as (reader, writer):
            async with mcp.ClientSession(reader, writer, read_timeout_seconds=timedelta(seconds=45),
                                         elicitation_callback=ask if supports_forms else None) as client:
                await client.initialize()
                catalog = {t.name: t for t in (await client.list_tools()).tools}
                assert catalog["session_fields"].annotations.readOnlyHint
                assert not catalog["propose_claim"].annotations.readOnlyHint
                result = await client.call_tool("variant_normalize", dict(variant="11-5227002-T-A", build="GRCh38"))
                handle = result.meta["biomount/evidence"]["handle"]
                fields = (await client.call_tool("session_fields", {"handle": handle})).structuredContent
                status, = [f for f in fields["fields"] if f["path"] == ["results", 0, "status"]]
                test = dict(handle=handle, field=status["field"], op="==", value="normalized")
                params = {"id": "stable", "tests": [test]}
                forged = deepcopy(params)
                forged["tests"][0]["field"] = "a"*64
                assert (await client.call_tool("propose_claim", forged)).isError
                first = (await client.call_tool("propose_claim", params)).structuredContent
                assert not first["confirmed"]
                if supports_forms:
                    assert first["review"] == "review_declined"
                    answer = (await client.call_tool("propose_claim", params)).structuredContent
                    assert answer["confirmed"] and answer["proposal_sha256"] == first["proposal_sha256"]
                    assert len(prompts) == 2 and answer["proposal_sha256"] in prompts[-1]
                else:
                    assert first["review"] == "elicitation_required" and not prompts
        lock = root / "biomount.lock"
        owner = bm.open_session(lock, expect_lock=sha256(lock.read_bytes()).hexdigest())
        assert len(owner.events) == 1 and owner.summary()["redacted"]
        if supports_forms:
            assert owner.config["reviewed"]["stable"] == {"via": "mcp_form",
                                                            "proposal_sha256": first["proposal_sha256"]}
        else:
            assert not owner.rows and "reviewed" not in owner.config

    for forms in [False, True]:
        asyncio.run(run(tmp_path / str(forms), forms))


def test_mcp_two_pinned_studies_no_partial_delivery(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client
    lab, desk = example(tmp_path / "a"), example(tmp_path / "b", "desk")

    async def run():
        args = ["-m", "biomount", "--mode", "offline", "serve", "--locked", str(lab.path),
                "--expect-lock", lab.pin, "--require-claim", "cutoff", "--require-confirmed",
                "--expect-statement", lab.statement(), "--also-claim", str(desk.path), desk.pin, "cutoff"]
        program = mcp.StdioServerParameters(command=sys.executable, args=args)
        async with stdio_client(program) as (r, w):
            async with mcp.ClientSession(r, w, read_timeout_seconds=timedelta(seconds=45)) as client:
                await client.initialize()
                tools = (await client.list_tools()).tools
                assert [t.name for t in tools] == ["accept_evidence"]
                a, b = lab.envelope("cutoff"), desk.envelope("cutoff")
                def packet(*items):
                    return {"envelope": bus.bundle(*items)}
                ok = await client.call_tool("accept_evidence", packet(bus.a2a_part(a), b))
                assert ok.structuredContent["accepted"] and len(ok.structuredContent["envelopes"]) == 2
                for invalid in [packet(a, a), packet(a, desk.envelope("other")),
                                packet(a, {**b, "prompt": "never copy this"})]:
                    result = await client.call_tool("accept_evidence", invalid)
                    assert result.isError and "never copy" not in str(result.content)
                    assert "envelopes" not in result.structuredContent
    asyncio.run(run())


@pytest.mark.skipif(not shutil.which("Rscript"), reason="Rscript unavailable")
def test_r_preview_matches_confirmation(tmp_path):
    if subprocess.call(["Rscript", "--vanilla", "-e", 'quit(status=!requireNamespace("jsonlite", quietly=TRUE))']):
        pytest.skip("R jsonlite unavailable")
    path = tmp_path / "input.tsv"
    path.write_text("id\tsignal\nX\t2\n")
    output = tmp_path / "R session"
    script = tmp_path / "review.R"
    script.write_text("""
args <- commandArgs(trailingOnly=TRUE)
source(args[[1]])
params <- list("session", args[[2]], "id", "X", list(list("signal", ">", 1)), root=args[[3]])
draft <- do.call(biomount_propose_table, params)
stopifnot(!dir.exists(args[[3]]), draft$current == "supported")
params$expect_proposal <- draft$proposal_sha256
sealed <- do.call(biomount_table_session, params)
stopifnot(sealed$summary$supported == 1)
""")
    subprocess.run(["Rscript", "--vanilla", script, ROOT / "biomount/sdk.R", path, output],
                   check=True, env=dict(os.environ, BIOMOUNT_PYTHON=sys.executable), timeout=60)
    lock = output / "biomount.lock"
    model = bm.open_session(lock, expect_lock=sha256(lock.read_bytes()).hexdigest())
    assert model.config["reviewed"]["result"]["via"] == "table_bridge"


def test_official_client_frozen_planning_only(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client

    source = tmp_path / "observations.tsv"
    source.write_text("id\tv\nA\t4\nB\tNA\n")
    with bm.session("local", root=tmp_path / "study", public=True) as s:
        m = s.bind_table(source, key="id")
        s.claim("known", m["A"].v > 2)
        s.claim("missing", m["B"].v > 2)
    db = tmp_path / "cache.sqlite"
    with bm.evidence_cache(db) as cache:
        pin = cache.index(s.lock, expect_lock=s.receipt["sha256"])["snapshot_sha256"]
    (tmp_path / "study").rename(tmp_path / "offline")

    async def run():
        cmd = ["-m", "biomount", "serve", "--evidence-cache", str(db), "--expect-snapshot", pin,
               "--expect-lock", s.receipt["sha256"]]
        program = mcp.StdioServerParameters(command=sys.executable, args=cmd)
        async with stdio_client(program) as (reader, writer):
            async with mcp.ClientSession(reader, writer, read_timeout_seconds=timedelta(seconds=30)) as client:
                await client.initialize()
                assert [t.name for t in (await client.list_tools()).tools] == ["evidence_query", "evidence_triage"]
                hit = await client.call_tool("evidence_query", {"expression": [">", ["@e1", "A", "v"], 1]})
                assert hit.structuredContent["state"] == "supported"
                assert hit.structuredContent["level"] == "L2" and json.loads(hit.content[0].text)["decision"] == "skip"
                plan = await client.call_tool("evidence_triage", {})
                assert plan.structuredContent["counts"]["proceed"] == 1
                assert plan.structuredContent["snapshot_sha256"] == pin
                assert (await client.call_tool("evidence_query", {"expression": ["bad"], "snapshot": pin})).isError
    asyncio.run(run())
