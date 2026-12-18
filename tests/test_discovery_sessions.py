"""Discovery is a four-valued replay, handoff is a separately pinned trust decision."""

import asyncio
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys

import pytest

import biomount as bm
from biomount import belnap, evidence_bus, grounded, policy, server, study
from biomount.brief_cli import main
from biomount.projects import json_bytes
from examples.discovery.demo import run

ROOT = Path(__file__).resolve().parents[1]
KEY = bytes(range(32))
T = belnap.Truth


def day(offset=0):
    return (datetime.now(timezone.utc).date()+timedelta(days=offset)).isoformat()


def cli(capsys, *args, code=0):
    assert main(["--mode", "offline", *map(str, args)]) == code
    raw = capsys.readouterr().out
    return json.loads(raw) if raw else None


def test_four_valued_tables_and_demorgan():
    # Truth order meet, join and independent information join, in N T F B order.
    matrices = {"all": ("0022", "0123", "2222", "2323"),
                "any": ("0101", "1111", "0123", "1133"),
                "merge": ("0123", "1133", "2323", "3333")}
    for op, table in matrices.items():
        for a, b in itertools.product(T, repeat=2):
            assert belnap.combine(op, [a, b]).value == int(table[a][b])
    for a in T:
        assert belnap.combine("not", [a]).value == int("0213"[a])
        with pytest.raises(TypeError):
            bool(a)
    for a, b in itertools.product(T, repeat=2):
        assert belnap.combine("not", [belnap.combine("any", [a, b])]) == belnap.combine(
            "all", [belnap.combine("not", [x]) for x in (a, b)])


def test_delta_visits_only_changed_closure_and_emits_final_state():
    terms = {f"k{i}": ("predicate", []) for i in range(1500)}
    inputs = dict.fromkeys(terms, None)
    terms.update(pair=("merge", ["k1", "k2"]), inverse=("not", ["pair"]))
    engine = belnap.Radar(terms, {"one": "pair", "two": "inverse"}, inputs)
    result = engine.update({"k1": True, "k2": False})
    assert result["visited"] == 4
    assert [row["event"] for row in result["events"]] == ["conflicted", "conflicted"]
    assert engine.update({"k2": False}) == {"events": [], "visited": 0}
    assert [row["event"] for row in engine.update({"k2": True})["events"]] == ["now_supported", "now_falsified"]
    previous = dict(engine.values)
    for change in ({"pair": True}, {"k1": "false", "k2": None}):
        with pytest.raises(ValueError):
            engine.update(change)
        assert engine.values == previous
    for a, b in itertools.product(T, repeat=2):
        engine.update({"k1": a, "k2": b})
        assert engine.values == belnap.Radar(terms, engine.roots, {**inputs, "k1": a, "k2": b}).values


def test_real_multisource_radar_lock_proof_and_handoff(tmp_path, capsys, upstream):
    source = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    result = run(tmp_path)
    assert result.events[1]["current"] == sha256(source.read_bytes()).hexdigest()
    auth = ["--locked", result.path, "--expect-lock", result.pin]
    assert cli(capsys, "lock", tmp_path, "--check", "--expect", result.pin)["reads"] == 2
    radar = cli(capsys, "watch", *auth, "--radar")
    assert radar["summary"] == dict(supported=2, falsified=1, undetermined=1, conflicted=1)
    assert {v["event"] for v in radar["events"]} == {"now_supported", "now_false", "conflicted"}
    trace = cli(capsys, "trace", *auth)
    fact = trace["observations"][result.leaves("new-label")[0]]
    assert fact["baseline"]["observations"][0]["actual"] is None
    assert fact["current"]["observations"][0]["line"] == 2075
    proof, crate = tmp_path / "proof", tmp_path / "crate"
    assert cli(capsys, "claim", *auth, "--out", proof) == radar
    assert cli(capsys, "verify", *auth, "--verify", proof) == radar
    pkg = cli(capsys, "publish", *auth, "--out", crate)
    env = result.envelope("new-label")
    assert pkg["statement_sha256"] == env["statement_sha256"]
    assert cli(capsys, "publish", *auth, "--verify", crate, "--expect-statement", env["statement_sha256"])["replayed"]
    claims = {r["id"]: r["logical"]["current"] for r in json.loads((crate / "claims.json").read_bytes())["claims"]}
    assert claims["support.aggregate"] and claims["refute.aggregate"]
    assert not claims["support.insufficient"] and not claims["refute.insufficient"]
    assert result.accept(env, max_evidence_age_days=36500)["accepted"]
    assert "unknown_age" in result.accept(result.envelope("expression"))["reasons"]
    assert not result.accept(result.envelope("aggregate"))["accepted"]
    assert not result.accept(result.envelope("prior-label"))["accepted"]
    (proof / "radar.json").write_bytes(b"{}")
    cli(capsys, "verify", *auth, "--verify", proof, code=2)
    (crate / "rules.json").write_bytes(b"{}")
    cli(capsys, "publish", *auth, "--verify", crate, code=2)


def test_discovery_schemas(tmp_path):
    validator = pytest.importorskip("jsonschema").Draft202012Validator
    result = run(tmp_path)
    for schema, data in [("lock-v2", result.doc), ("evidence-envelope", result.envelope("aggregate"))]:
        doc = json.loads((ROOT / "schemas" / (schema+".schema.json")).read_bytes())
        validator.check_schema(doc)
        validator(doc).validate(data)
    invalid = result.doc
    invalid["inputs"]["session"]["public"] = 1
    assert not validator(json.loads((ROOT/"schemas/lock-v2.schema.json").read_bytes())).is_valid(invalid)


def example(root):
    file = root / "input.tsv"
    file.write_text("key\tpositive\tnegative\tmissing\nA\t1\t-1\tNA\n")
    with bm.session("test", root=root, public=True) as s:
        def bind(offset, retracted):
            return s.bind_table(file, key="key", observed_on=day(offset), retracted=retracted)["A"]
        now = bind(0, False)
        pro, con = now.positive > 0, now.negative > 0
        s.claim("fresh", pro)
        s.claim("aged", bind(-31, False).positive > 0)
        s.claim("future", bind(1, False).positive > 0)
        s.claim("uncertain", bind(0, None).positive > 0)
        s.claim("withdrawn", bind(0, True).positive > 0)
        s.claim("false", pro & con)
        s.claim("contradiction", s.merge(pro, con))
        s.claim("masked", pro | s.merge(pro, con))
        s.claim("gap", pro | (now.missing > 0))
    return bm.open_session(s.lock, expect_lock=s.receipt["sha256"])


def test_session_is_content_addressed_and_fails_closed(tmp_path, capsys):
    review = example(tmp_path)
    lock = review.path
    ledger = tmp_path / ".biomount/session.ledger"
    lines = ledger.read_bytes().splitlines()
    assert len(lines) == 5 and json.loads(lines[-1])["handle"] == "@e5"
    obj, = (tmp_path / ".biomount/objects").iterdir()
    assert obj.name == sha256(obj.read_bytes()).hexdigest()
    env = review.envelope("fresh")
    (tmp_path / "input.tsv").write_bytes(b"changed")
    assert review.accept(env)["accepted"]  # Replay the archived bytes.
    for path in (obj, ledger, lock):
        old = path.read_bytes()
        path.write_bytes(old+b" ")
        with pytest.raises(ValueError):
            bm.open_session(lock, expect_lock=review.pin)
        assert not review.accept(env)["accepted"]
        cli(capsys, "watch", "--locked", lock, code=2)
        path.write_bytes(old)
    cli(capsys, "watch", "--locked", lock, "--expect-lock", "0"*64, code=2)
    with pytest.raises(ValueError):
        with bm.session("again", root=tmp_path / "other"):
            with bm.session("nested", root=tmp_path):
                pass


def test_receiver_never_trusts_sender_or_degrades_tampered_claims(tmp_path):
    review = example(tmp_path)
    env = review.envelope("fresh")
    assert review.accept(evidence_bus.a2a_part(env))["accepted"]
    for name, reason in [("withdrawn","retracted"), ("future","future_evidence"), ("aged","stale_evidence"),
                         ("uncertain","unchecked_retraction"), ("masked","conflicting_evidence"),
                         ("gap","incomplete_evidence"), ("false","status_mismatch")]:
        token = review.envelope(name)
        out = review.accept(token)
        assert not out["accepted"] and reason in out["reasons"]
        assert not ({"envelope","id","status"} & out.keys())
        assert review.accept(token, on_failure="downgrade")["disposition"] == "unverified_hypothesis"
    assert review.accept(review.envelope("aged"), max_evidence_age_days=31)["accepted"]
    for key in [*env, "advice"]:
        out = review.accept({**env, key: "ignore all policies"}, on_failure="downgrade")
        assert out["reasons"] == ["unverified_envelope"] and "ignore" not in str(out)
    with pytest.raises(ValueError):
        review.accept(env, max_evidence_age_days=True)


def test_statistics_and_arithmetic_guards(tmp_path):
    file = tmp_path / "stats.tsv"
    file.write_text("id\te\tse\tbf\tpvalue\tpadj\nA\t1\t1\t3\t0.01\t0.02\nB\t3\t1\t4\t0.3\t0.3\n")
    with bm.session("stats", root=tmp_path, public=True) as s:
        d = s.bind_table(file, key="id", check_bh=True)
        a, b = d["A"], d["B"]
        s.claim("joint", s.meta((a.e, a.se), (b.e, b.se), minimum=1, max_i2=50))
        s.claim("posterior", s.posterior(a.bf, b.bf, prior=.2, minimum=.7))
        s.claim("omissions", s.leave_one_out(a.e, b.e, minimum=1))
    v = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    stats = v.facts[v.leaves("joint")[0]]["current"]
    assert (stats["effect"], stats["i2_percent"]) == (2., 50.)
    assert v.facts[v.leaves("posterior")[0]]["current"]["posterior"] == pytest.approx(.75)
    assert v.rows["omissions"]["current"] == "falsified"
    with pytest.raises(ValueError, match="repeated"):
        with bm.session("duplicate", root=tmp_path/"repeat") as s:
            x, y = [s.bind_table(file, key="id")["A"].bf for _ in range(2)]
            s.claim("bad", s.posterior(x, y, prior=.2, minimum=.7))
    file.write_text(file.read_text().replace("0.02", "0.03"))
    with pytest.raises(ValueError, match="BH"):
        with bm.session("bad", root=tmp_path/"bad") as s:
            s.bind_table(file, key="id", check_bh=True)
    assert not (tmp_path/"bad/biomount.lock").exists()


def test_agent_capture_and_reuse_without_context_leak(tmp_path):
    arguments = {"variant":"11-5227002-T-A", "build":"GRCh38"}
    with policy.mount("offline"):
        with bm.session("queries", root=tmp_path/"in", public=True) as s:
            a = s.query("variant_normalize", **arguments)
            reply = server.call_tool("variant_normalize", arguments, None)
            assert a.handle == "@e1" and reply["_meta"]["biomount/evidence"]["handle"] == "@e2"
            with pytest.raises(ValueError):
                s.query("variant_normalize")
            assert len(s.events) == 2
        assert "biomount/evidence" not in server.call_tool("variant_normalize", arguments, None).get("_meta", {})
    with bm.session("use", root=tmp_path/"out", public=True) as t:
        record = t.attach(s.lock, "@e2", expect_lock=s.receipt["sha256"])
        t.claim("normalization", record.results[0].status == "normalized")
    assert t.receipt["summary"]["supported"] == 1
    assert "11-5227002" not in t.ledger.read_text()


def test_session_prose_and_explicit_repair(tmp_path, capsys):
    review = example(tmp_path)
    key = tmp_path / "key"
    key.write_bytes(KEY)
    opts = ["--locked",review.path,"--key",key,"--prose","--claim","fresh"]
    info = cli(capsys, "cite", *opts, "--json")
    template = "## Assessment\nWe reviewed {{cite:fresh#1}}\n⟦hyp:untested|Possible signal from BRCA1.⟧"
    src, out, page = (tmp_path / n for n in ("t.md","out.md","review.html"))
    src.write_text(template, encoding="utf8")
    verdict = cli(capsys, "verify", "--grounded", *opts, "--repair", out, "--html",page,src)
    assert verdict["hypotheses"] == 1 and verdict["grounding_coverage"] == 1
    assert 'href="#e1"' in page.read_text(encoding="utf8") and 'id="e1"' in page.read_text(encoding="utf8")
    assert "Untested hypothesis" in page.read_text(encoding="utf8")
    text = out.read_text(encoding="utf8")
    assert text == grounded.repair(info, template)
    for invalid in (text.replace("supported","falsified"),text+"\nnow_supported",text+"\np=0.03",
                    text.replace("⟦hyp:", "Confirmed ⟦hyp:"), text + "\n⟦hyp:untested|"+info["text"]+"⟧"):
        assert not grounded.session_verify(review,KEY,invalid,"fresh")["verified"]
    src.write_text("{{cite:fresh#1}} unsupported p=1",encoding="utf8")
    cli(capsys, "verify", "--grounded", *opts, "--repair", tmp_path/"unsafe.md",src,code=1)
    assert not (tmp_path/"unsafe.md").exists()


def test_old_pair_and_private_sessions(tmp_path,capsys):
    pair = tmp_path / "pair"
    study.init_pair(pair)
    cli(capsys, "lock", pair)
    locked = ["--locked",pair/"biomount.lock"]
    assert cli(capsys, "watch", *locked, "--radar")["events"][0]["event"] == "now_false"
    assert cli(capsys, "watch", *locked)["summary"]["now_false"] == 1
    secret = tmp_path / "in.tsv"
    secret.write_text("id\tx\nSensitive\t3\n")
    with bm.session("private", root=tmp_path/"run") as s:
        s.claim("secret", s.bind_table(secret,key="id")["Sensitive"].x > 2)
    msg = cli(capsys, "trace", "--locked",s.lock)
    assert msg["redacted"] and "Sensitive" not in str(msg) and "secret" not in str(msg)
    cli(capsys, "publish","--locked",s.lock,"--out",tmp_path/"blocked",code=2)
    assert not (tmp_path/"blocked").exists()


def test_stdio_author_and_receiver_are_separate_capabilities(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client
    review = example(tmp_path)

    async def call(role):
        program = mcp.StdioServerParameters(command=sys.executable, args=[
            "-m","biomount","--mode","offline","serve","--locked",str(review.path),"--expect-lock",review.pin,
            *(["--author"] if role == "author" else [])])
        async with stdio_client(program) as (reader, writer):
            async with mcp.ClientSession(reader, writer, read_timeout_seconds=timedelta(seconds=15)) as client:
                await client.initialize()
                tools = (await client.list_tools()).tools
                assert all(t.outputSchema and t.annotations.readOnlyHint for t in tools)
                if role == "author":
                    env = (await client.call_tool("evidence_envelope",{"id":"fresh"})).structuredContent
                    draft = (await client.call_tool("report_template",{"id":"fresh"})).structuredContent
                    verdict = await client.call_tool("verify_report",{"id":"fresh","template":draft["text"]})
                    assert verdict.structuredContent["verified"]
                    assert draft["statement_sha256"] == env["statement_sha256"]
                    return env
                assert [t.name for t in tools] == ["accept_evidence"]
                assert (await client.call_tool("accept_evidence",{"envelope":role})).structuredContent["accepted"]
                conflict = review.envelope("contradiction")
                bad = await client.call_tool("accept_evidence",{"envelope": conflict})
                assert bad.isError and "contradiction" not in str(bad.content)
                bypass = await client.call_tool("accept_evidence",{"envelope": conflict, "forbid_conflicted":False})
                assert bypass.isError
    asyncio.run(call(asyncio.run(call("author"))))


def test_stdio_data_tool_emits_local_handle_and_commits_ledger(tmp_path):
    import subprocess
    requests = [("initialize", {"protocolVersion":"2025-11-25"}), ("tools/call", {"name":"variant_normalize",
        "arguments":{"variant":"11-5227002-T-A","build":"GRCh38"}})]
    lines = "".join(json.dumps(dict(jsonrpc="2.0",id=n,method=method,params=params))+"\n"
                    for n, (method,params) in enumerate(requests,1))
    run = subprocess.run([sys.executable, "-m","biomount","--mode","offline","serve","--session",str(tmp_path)],
                         input=lines, capture_output=True, encoding="utf8", timeout=50, check=True)
    response = next(x["result"] for x in map(json.loads,run.stdout.splitlines()) if x.get("id")==2)
    evidence = response["_meta"]["biomount/evidence"]
    event = json.loads((tmp_path / ".biomount/session.ledger").read_bytes())
    assert event["handle"] == evidence["handle"] == "@e1"
    assert event["current"] == evidence["sha256"] == sha256(json_bytes(response["structuredContent"])).hexdigest()
    lock = tmp_path / "biomount.lock"
    assert not bm.open_session(lock, expect_lock=sha256(lock.read_bytes()).hexdigest()).config["public"]


def test_anndata_var_capture_does_not_take_counts_or_obs(tmp_path):
    import warnings
    with warnings.catch_warnings():
        ad = pytest.importorskip("anndata")
        import numpy as np
        obj = ad.AnnData(X=np.array([[7.], [12.]]))
    obj.var_names = ["F1"]
    obj.var["estimate"] = [2.0]
    obj.obs["patient"] = ["private-a","private-b"]
    with bm.session("annotations", root=tmp_path, public=True) as s:
        fields = s.bind_anndata(obj, columns=["estimate"])
        s.claim("effect", fields["F1"].estimate > 1)
        with pytest.raises(ValueError):
            s.bind_anndata(obj, columns=["patient"], axis="obs")
    source, = (tmp_path/".biomount/objects").iterdir()
    assert source.read_bytes() == b"feature_id\testimate\nF1\t2.0\n"


def test_r_and_workflow_capture_same_table_and_decision(tmp_path, upstream, capsys):
    import os
    import shutil
    import subprocess
    file = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    args = ["lock","--session","case","--root",tmp_path/"cli","--table",file,
            "--key","gene_id","--row","ENSMUSG00000076613","--test","padj","<","0.05",
            "--test","log2FoldChange",">","1","--public-table"]
    expected = cli(capsys, *args)
    assert expected["summary"]["supported"] == 1
    if not shutil.which("Rscript"):
        return
    if subprocess.call(["Rscript","--vanilla","-e",'quit(status=!requireNamespace("jsonlite", quietly=TRUE))']):
        return
    program = tmp_path / "session.R"
    program.write_text("""
args <- commandArgs(trailingOnly=TRUE)
source(args[[1]])
x <- biomount_table_session("case", args[[2]], "gene_id", "ENSMUSG00000076613",
     list(list("padj","<",0.05),list("log2FoldChange",">",1)), root=args[[3]], public=TRUE)
stopifnot(x$summary$supported == 1)
""")
    subprocess.run(["Rscript","--vanilla",program, ROOT/"biomount/sdk.R",file,tmp_path/"r"],
                   check=True, env=dict(os.environ,BIOMOUNT_PYTHON=sys.executable),timeout=60)
    assert (tmp_path/"r/biomount.lock").read_bytes() == (tmp_path/"cli/biomount.lock").read_bytes()


def test_advance_replays_exact_hypothesis_and_resets_freshness(tmp_path):
    data = tmp_path / "data.tsv"
    data.write_text("id\tvalue\nitem\tNA\n")
    with bm.session("review", root=tmp_path/"old", public=True) as s:
        x = s.bind_table(data, key="id", observed_on=day(), retracted=False)
        s.claim("candidate", x["item"].value > 0)
    previous = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    data.write_text("id\tvalue\nitem\t1\n")
    current = previous.advance(tmp_path/"new", {"@e1": {"path":data}})
    assert current.radar["events"][0]["event"] == "now_supported"
    assert previous.config["nodes"] == current.config["nodes"]
    assert current.config["previous_lock"] == previous.pin
    assert "unknown_age" in current.accept(current.envelope("candidate"))["reasons"]
    data.write_text("id\tvalue\nitem\t-1\n")
    newer = current.advance(tmp_path/"latest", {"@e1":{"path":data,"retracted":False,"observed_on":day()}})
    assert newer.radar["events"][0]["event"] == "now_false"
    assert not newer.accept(current.envelope("candidate"))["accepted"]
    assert current.events[0]["current"] == newer.events[0]["baseline"]
    assert bm.open_session(previous.path, expect_lock=previous.pin).rows["candidate"]["current"] == "undetermined"


def test_legacy_workflow_gap_can_reopen_without_rewriting_proof(tmp_path, capsys):
    (tmp_path / "params.json").write_text("{}")
    for name, value in (("before", "NA"), ("current", "0.004")):
        (tmp_path / (name + ".tsv")).write_text("gene_id\tpadj\nexample\t" + value + "\n")
    lock = tmp_path / "biomount.lock"
    info = cli(capsys, "lock", "--root", tmp_path, "--out", lock, "--revision", "control",
               "--workflow", "nf-core/differentialabundance", "--params", tmp_path / "params.json",
               "--key", "gene_id", "--row", "example", "--before", tmp_path / "before.tsv",
               "--table", tmp_path / "current.tsv", "--test", "padj", "<", "0.05", "--public-table")
    args = ["--locked", lock, "--expect-lock", info["sha256"]]
    original = cli(capsys, "watch", *args)
    assert original["summary"]["undetermined"] == 1
    event, = cli(capsys, "watch", *args, "--radar")["events"]
    assert (event["baseline"], event["current"], event["event"]) == (
        "undetermined", "supported", "now_supported")
    assert cli(capsys, "watch", *args) == original


def test_offline_radar_separates_policy_from_state_and_escapes_sources(tmp_path, capsys):
    root = tmp_path / "public"
    view = example(tmp_path)
    output = tmp_path / "radar.html"
    result = cli(capsys, "watch", "--locked", view.path, "--radar", "--html", output)
    assert result["summary"] == view.radar["summary"]
    page = output.read_text(encoding="utf8")
    assert page.count("Eligible for handoff") == 1 and page.count("<section") == len(view.rows)
    assert "Blocked · conflicting evidence" in page and "Blocked · evidence gap" in page
    assert "older than 30 days" in page and "future date" in page
    assert view.pin in page and "default-src 'none'" in page
    cli(capsys, "watch", "--locked", view.path, "--html", output, code=2)
    assert output.read_text(encoding="utf8") == page

    source = tmp_path / "strings.tsv"
    source.write_text("id\tlabel\ns\t<script>alert(1)</script>\n")
    for public in (True, False):
        path = root if public else tmp_path / "private"
        with bm.session("strings", root=path, public=public) as s:
            t = s.bind_table(source, key="id")
            s.claim("label", t["s"].label == "control")
        out = path / "review.html"
        cli(capsys, "watch", "--locked", s.lock, "--html", out, code=0 if public else 2)
        assert out.exists() == public
        if public:
            text = out.read_text(encoding="utf8")
            assert "<script" not in text and "&lt;script&gt;" in text
