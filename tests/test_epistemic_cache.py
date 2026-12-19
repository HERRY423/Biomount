"""A cache hit refers to a pinned edition. It cannot verify a changing file."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
import json
import operator
from pathlib import Path
import sqlite3
import subprocess
import sys

import pytest

import biomount as bm
from biomount import epistemic_cache as ec, evaluator, session_review
from biomount.brief_cli import main

ROOT = Path(__file__).resolve().parents[1]


def _study(tmp_path, public=True, retracted=False):
    source = tmp_path / "output.tsv"
    source.write_text("gene\tpadj\tlog2FoldChange\nHGNC:1\t0.0001\t3\nHGNC:2\t0.2\t-1\nHGNC:3\tNA\t0\n")
    with bm.session("team", root=tmp_path / "study", public=public) as s:
        data = s.bind_table(source, key="gene", retracted=retracted)
        for i in range(1, 4):
            item = data["HGNC:" + str(i)]
            s.claim("de-" + str(i), (item.padj < .001) & (item.log2fc > 2))
    return bm.open_session(s.lock, expect_lock=s.receipt["sha256"]), source


def _query(i=1, cutoff=.05):
    return ["<", ["@e1", f"HGNC:{i}", "padj"], cutoff]


def test_subsumption_against_every_boundary_and_both_polarities():
    ops = {"<": operator.lt, "<=": operator.le, ">": operator.gt, ">=": operator.ge}
    # Representatives of all open intervals and boundary points.
    domain = (-2, -1, -.5, 0, .5, 1, 2)
    for a, b, x, y, observed in product(ops, ops, (-1, 0, 1), (-1, 0, 1), range(4)):
        values = [z for z in domain if ops[a](z, x) == (observed == 1)]
        actual = {ops[b](z, y) for z in values}
        expected = 0 if observed in (0, 3) or len(actual) == 2 else 1 if True in actual else 2
        assert ec._implies(a, x, observed, b, y) == expected


def test_persistent_inclusion_chain_and_zero_source_lookups(tmp_path, capsys):
    review, _ = _study(tmp_path)
    path = tmp_path / "cache.sqlite"
    args = ["triage", "--locked", str(review.path), "--cache", str(path), "--expect-lock", review.pin]
    assert main(args) == 0
    index = json.loads(capsys.readouterr().out)
    pin = index["snapshot_sha256"]
    assert index["index"]["fields"] == 6 and index["index"]["evaluated_leaves"] == 6
    review.path.parent.rename(tmp_path / "not-here")
    expr = ["all", _query(), [">", ["@e1", "HGNC:1", "log2fc"], 1]]
    query = tmp_path / "query.json"
    query.write_text(json.dumps(expr))
    command = [sys.executable, "-m", "biomount.brief_cli", "triage", "--snapshot", pin,
               "--cache", str(path), "--query", str(query), "--expect-lock", review.pin]
    result = json.loads(subprocess.check_output(command, cwd=ROOT))
    assert (result["decision"], result["level"], result["state"]) == ("skip", "L2", "supported")
    # A frozen invocation must not initialize the provider stack, even when
    # reconstructing the executable evaluator vectors for the first time.
    probe = """
import sys
from biomount.brief_cli import main
assert main(sys.argv[1:]) == 0
assert not set(sys.modules) & {"biomount.fetch", "biomount.session_review", "biomount.projects",
                               "biomount.advisory_store", "biomount.study"}
"""
    assert json.loads(subprocess.check_output([sys.executable, "-c", probe, *command[3:]], cwd=ROOT)) == result
    assert len(result["proofs"]) == 2
    for proof in result["proofs"]:
        parent = proof["premise"]
        original = review.facts[parent["node"]]["current"]["observations"][0]
        assert proof["entity"] == "HGNC:1" and parent["receipt"] == original["receipt"]
    assert main(args) == 2
    with bm.evidence_cache(path, readonly=True) as cache:
        assert cache.query(pin, _query(cutoff=.001))["level"] == "L1"
        assert cache.query(pin, _query(cutoff=.00001))["level"] == "miss"
        assert cache.query(pin, _query(2, .00001))["state"] == "falsified"
        assert cache.query(pin, _query(2, .05))["level"] == "miss"
        assert cache.query(pin, _query(3, .001))["state"] == "undetermined"
        assert cache.query(pin, _query(3))["level"] == "miss"
        assert cache.query(pin, _query(99))["decision"] == "defer"
        with pytest.raises(ValueError):
            cache.query(pin, _query(cutoff=True))
        with pytest.raises(ValueError):
            cache.query(pin, ["between", _query()[1], [-1, 1]])
        with pytest.raises(ValueError):
            cache.query(pin, _query(), expect_lock="d"*64)
        with pytest.raises(ValueError):
            cache.query("0"*64, expr)
        record = cache.query(pin, expr)
        record["proofs"][0]["premise"]["state"] = "conflicted"
        assert cache.query(pin, expr)["proofs"][0]["premise"]["state"] == "supported"


def test_external_mutations_cannot_supply_results(tmp_path):
    review, _ = _study(tmp_path)
    path = tmp_path / "db"
    with bm.evidence_cache(path) as cache:
        pin = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
        assert cache.query(pin, _query())["level"] == "L2"
        db = sqlite3.connect(path)
        with db:
            db.execute("UPDATE fields SET proof=?", (b"[]",))
        with pytest.raises(ValueError, match="pinned snapshot"):
            cache.query(pin, _query())
        assert cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"] == pin
        with db:
            db.execute("UPDATE blobs SET raw=? WHERE pin IN (SELECT pin FROM fields)", (b"{}",))
        with pytest.raises(ValueError, match="changed"):
            cache.query(pin, _query())
        with db:
            db.execute("UPDATE blobs SET raw=? WHERE pin=?", (b"{}", pin))
        with pytest.raises(ValueError, match="changed"):
            cache.open(pin)
        db.close()


def test_preload_verifies_whole_index_and_expires_across_writers(tmp_path, monkeypatch):
    review, source = _study(tmp_path)
    db = tmp_path / "preload.sqlite"
    with bm.evidence_cache(db) as writer:
        pin = writer.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
        source.write_text("gene\tpadj\tlog2FoldChange\nHGNC:1\t0.2\t3\n")
        other = review.advance(tmp_path / "other", {"@e1": {"path": source}})
        second = writer.index(other.path, expect_lock=other.pin)["snapshot_sha256"]
        with bm.evidence_cache(db, readonly=True) as cache:
            with pytest.raises(ValueError, match="different snapshot"):
                cache.preload(pin, expect_lock=other.pin)
            with monkeypatch.context() as small:
                small.setattr(ec, "MAX_PRELOAD_BYTES", 10)
                with pytest.raises(ValueError, match="on-demand"):
                    cache.preload(pin)
            tests = [_query(i, cutoff) for i in range(1, 5) for cutoff in (.001, .05, .00001)]
            baseline = [cache.query(pin, expr) for expr in tests]
            info = cache.preload(pin, expect_lock=review.pin)
            assert info["fields"] == 6 and info["encoded_bytes"] > 0
            reads = []
            cache.db.set_trace_callback(reads.append)
            assert [cache.query(pin, expr) for expr in tests] == baseline
            assert reads and all(statement == "PRAGMA data_version" for statement in reads)
            cache.db.set_trace_callback(None)
            assert cache.query(second, _query(cutoff=.001))["state"] == "falsified"
            assert cache.query(pin, _query())["state"] == "supported"
            cache.preload(second)
            assert cache.query(second, _query(cutoff=.001))["state"] == "falsified"
            assert cache.query(pin, _query())["state"] == "supported"
            with writer.db:
                writer.db.execute("UPDATE fields SET proof=?", (b"[]",))
            with pytest.raises(ValueError, match="pinned snapshot"):
                cache.query(second, _query())
            with pytest.raises(ValueError, match="field proof differs"):
                cache.preload(pin)
            with writer.db:
                writer.db.execute("DELETE FROM fields")
            with pytest.raises(ValueError, match="field index differs"):
                cache.preload(pin)
            assert cache.query(pin, _query())["level"] == "miss"


def test_real_delta_rebinds_receipts_and_resumes_without_untrusted_changes(tmp_path):
    review, source = _study(tmp_path)
    source.write_text(source.read_text().replace("0.0001", "0.1"))
    later = review.advance(tmp_path / "after", {"@e1": {"path": source, "retracted": False}})
    path = tmp_path / "db"
    with bm.evidence_cache(path) as cache:
        a = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
        b = cache.index(later.path, expect_lock=later.pin, previous=a)
        assert b["baseline_visits"] == 0 and b["update_visits"] == 2
        assert b["evaluated_leaves"] == 2 and b["reused_leaves"] == 4
        assert b["snapshot_sha256"] == cache.index(later.path, expect_lock=later.pin)["snapshot_sha256"]
        pin = b["snapshot_sha256"]
        assert cache.open(pin).facts == later.facts
        assert cache.query(a, _query(cutoff=.001))["state"] == "supported"
        assert cache.query(pin, _query(cutoff=.001))["state"] == "falsified"
        with cache.watch(a) as watcher:
            delta = watcher.advance(pin, expect_lock=later.pin)
            assert delta["events"] == later.radar["events"]
            assert delta["changed_leaves"] == 1 and delta["visited"] == 2
            assert watcher.advance(pin)["visited"] == 0
            with pytest.raises(ValueError):
                watcher.advance("e"*64)
            assert watcher.advance(a)["events"][0]["event"] == "now_supported"
            with cache.db:
                cache.db.execute("UPDATE blobs SET raw=? WHERE pin=?",
                                 (b"[0]", cache._manifest(pin)["leaves"]))
            with pytest.raises(ValueError):
                watcher.advance(pin)
            assert watcher.advance(a)["visited"] == 0
        with pytest.raises(ValueError, match="closed"):
            watcher.advance(pin)
        before = cache.db.total_changes
        source = later.path.parent / ".biomount/objects" / later.events[0]["current"]
        source.write_bytes(b"untrusted")
        with pytest.raises(ValueError):
            cache.index(later.path, expect_lock=later.pin, previous=pin)
        assert cache.db.total_changes == before


def test_explicit_pin_refuses_other_dialects_and_private_data(tmp_path, monkeypatch):
    hidden, _ = _study(tmp_path, public=False)
    p = tmp_path / "private.db"
    with bm.evidence_cache(p) as cache:
        with pytest.raises(ValueError, match="public"):
            cache.index(hidden.path, expect_lock=hidden.pin)
        assert cache.db.execute("SELECT count(*) FROM blobs").fetchone() == (0,)
    public = tmp_path / "public"
    public.mkdir()
    review, _ = _study(public, retracted=True)
    with bm.evidence_cache(tmp_path / "db") as cache:
        snapshot = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
        assert cache.query(snapshot, _query())["decision"] == "defer"
        assert cache.triage(snapshot)["skip_settled"] == []
        monkeypatch.setattr(evaluator, "SEMANTICS", "99.0.0")
        with pytest.raises(ValueError):
            cache.open(snapshot)
        with pytest.raises(ValueError):
            bm.open_session(review.path, expect_lock=review.pin)


def test_concurrent_writers_and_foreign_file(tmp_path):
    review, _ = _study(tmp_path)
    db = tmp_path / "cohort.sqlite"
    def index(_):
        with bm.evidence_cache(db) as cache:
            pin = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
            return pin, cache.query(pin, _query())["state"]
    with ThreadPoolExecutor(max_workers=4) as workers:
        answers = set(workers.map(index, range(8)))
    assert len(answers) == 1 and answers.pop()[1] == "supported"
    other = tmp_path / "foreign.sqlite"
    conn = sqlite3.connect(other)
    conn.execute("CREATE TABLE important(a)")
    conn.close()
    old = sha256(other.read_bytes()).hexdigest()
    with pytest.raises(ValueError):
        bm.evidence_cache(other)
    assert old == sha256(other.read_bytes()).hexdigest()


def test_040_reader_pin_only_replays_reconstructed_legacy_bytes(tmp_path):
    from biomount import bcr

    review, _ = _study(tmp_path)
    original = json.loads(review.path.read_bytes())
    descriptor = original["sources"]["session"].pop("evaluator")
    assert descriptor == evaluator.contract("session")
    original["sources"]["session"]["reader_sha256"] = evaluator.SESSION_040
    raw = session_review.json_bytes(original)
    review.path.write_bytes(raw)
    legacy = bm.open_session(review.path, expect_lock=sha256(raw).hexdigest())
    assert legacy.rows == review.rows
    receipt = tmp_path / "archive"
    assert main(["publish", "--locked", str(review.path), "--out", str(receipt)]) == 0
    assert json.loads((receipt / "claims.json").read_bytes())["software_sha256"] == bcr._V040.software_sha256
    assert legacy.statement() == sha256((receipt / "statement.json").read_bytes()).hexdigest()
    assert main(["publish", "--locked", str(review.path), "--verify", str(receipt)]) == 0
    with pytest.raises(ValueError):
        bcr.session_engine("d" * 64)
    original["sources"]["session"]["reader_sha256"] = "d"*64
    raw = session_review.json_bytes(original)
    review.path.write_bytes(raw)
    with pytest.raises(ValueError):
        bm.open_session(review.path, expect_lock=sha256(raw).hexdigest())


def test_session_bcr_tracks_the_evaluator_not_the_installed_sources(tmp_path, monkeypatch):
    from biomount import bcr, execution

    review, _ = _study(tmp_path)
    target = tmp_path / "crate"
    args = ["publish", "--locked", str(review.path), "--expect-lock", review.pin]
    assert main([*args, "--out", str(target)]) == 0
    proof = json.loads((target / "claims.json").read_bytes())
    assert proof["software_sha256"] == evaluator.receipt_pin()
    statement = review.statement()
    assert statement == sha256((target / "statement.json").read_bytes()).hexdigest()
    monkeypatch.setattr(bcr, "__version__", "9.9.9")
    monkeypatch.setattr(execution, "claim_kernel", lambda: execution.Implementation("a"*64, "b"*64))
    assert bm.open_session(review.path, expect_lock=review.pin).statement() == statement
    assert main([*args, "--verify", str(target), "--expect-statement", statement]) == 0
    monkeypatch.setattr(execution, "CLAIM_SEMANTICS", "changed")
    assert main([*args, "--verify", str(target)]) == 2
    with pytest.raises(ValueError):
        bcr.session_engine(evaluator.SESSION_040)


def test_edition_watch_cannot_change_row_context(tmp_path):
    path = tmp_path / "study.tsv"
    path.write_text("id\tstage\tv\nA\tpre\t1\nA\tpost\t-1\n")
    with bm.evidence_cache(tmp_path / "db") as cache:
        pins = []
        for stage in ("pre", "post"):
            with bm.session("cohort", root=tmp_path / stage, public=True) as s:
                row = s.bind_table(path, key="id", where={"stage": stage})
                s.claim("claim", row["A"].v > 0)
            pins.append(cache.index(s.lock, expect_lock=s.receipt["sha256"])["snapshot_sha256"])
        with cache.watch(pins[0]) as watcher:
            with pytest.raises(ValueError, match="rules changed"):
                watcher.advance(pins[1])
            assert watcher.advance(pins[0])["events"] == []


def test_preflight_paging_is_bound_to_one_edition_policy_and_whole_budget(tmp_path):
    from biomount import evidence_bus
    import jsonschema

    table = tmp_path / "observations.tsv"
    table.write_text("id\tv\n" + "".join(f"r{i}\tNA\n" for i in range(113)))
    with bm.session("pages", root=tmp_path / "pages", public=True) as s:
        source = s.bind_table(table, key="id")
        for i in range(113):
            s.claim(f"x{i}", source[f"r{i}"].v > 0)
    db = tmp_path / "db"
    lock = s.receipt["sha256"]
    with bm.evidence_cache(db) as cache:
        pin = cache.index(s.lock, expect_lock=lock)["snapshot_sha256"]
        full = cache.triage(pin, budget=12)
    server = evidence_bus.PlanningChannel(db, pin, lock)
    schema, = [t for t in server.tools if t["name"] == "evidence_triage"]

    def page(**args):
        return server.handle_bus("tools/call", dict(name="evidence_triage", arguments=args), [None])

    first = page(budget=12)["structuredContent"]
    jsonschema.validate(first, schema["outputSchema"])
    assert len(first["proceed"]) == 10 and set(first["truncated"]) == {"defer", "proceed"}
    cursor, = [v for v in first["next_pages"] if v["section"] == "proceed"]
    follow = dict(budget=12, cursor=cursor)
    jsonschema.validate(follow, schema["inputSchema"])
    tail = page(**follow)["structuredContent"]
    jsonschema.validate(tail, schema["outputSchema"])
    assert first["proceed"] + tail["proceed"] == full["proceed"]
    assert tail["defer"] == [] and not tail["next_pages"] and tail["page"] == cursor
    assert first["selected_cost"] == tail["selected_cost"] == 12
    for edit in (dict(budget=11), dict(limit=1), dict(policy={"cost_unit": "usd"}),
                 dict(cursor=dict(cursor, offset=1)), dict(cursor=dict(cursor, section="defer")),
                 dict(cursor=dict(cursor, offset=True)), dict(cursor=None)):
        assert page(**{**follow, **edit})["isError"]
    review = bm.open_session(s.lock, expect_lock=lock)
    author = evidence_bus.Channel(review, author=True)
    assert author.handle_bus("tools/call", dict(name="evidence_triage", arguments=follow), [None])["isError"]
    server.workers.cache.close()


def test_isolated_offline_mcp_snapshot_without_original_files(tmp_path):
    import jsonschema

    review, _ = _study(tmp_path)
    db = tmp_path / "frozen.sqlite"
    with bm.evidence_cache(db) as cache:
        pin = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
    review.path.parent.rename(tmp_path / "unavailable")
    command = [sys.executable, "-m", "biomount", "serve", "--evidence-cache", str(db),
               "--expect-snapshot", pin, "--expect-lock", review.pin]
    def rpc(i, method, **params):
        return json.dumps(dict(jsonrpc="2.0", method=method, id=i, params=params)) + "\n"
    requests = [rpc(1, "initialize", protocolVersion="2025-11-25"), rpc(2, "tools/list"),
                rpc(3, "tools/call", name="evidence_triage", arguments={"limit": 3}),
                rpc(4, "tools/call", name="evidence_envelope", arguments={"id": "de-1"}),
                rpc(5, "tools/call", name="evidence_query", arguments={"expression": _query(), "cache": "other"}),
                rpc(6, "tools/call", name="evidence_triage", arguments={"snapshot": "0"*64})]
    requests.extend(rpc(i, "tools/call", name="evidence_query", arguments={"expression": _query()})
                    for i in range(7, 23))
    proc = subprocess.run(command, input="".join(requests), text=True, capture_output=True,
                          cwd=ROOT, timeout=30, check=True)
    results = {r["id"]: r for r in map(json.loads, proc.stdout.splitlines())}
    tools = {t["name"]: t for t in results[2]["result"]["tools"]}
    assert set(tools) == {"evidence_query", "evidence_triage"}
    assert "error" in results[4] and all(results[i]["result"]["isError"] for i in (5, 6))
    for i in (3, *range(7, 23)):
        tool = tools["evidence_triage" if i == 3 else "evidence_query"]
        assert tool["annotations"] == dict(readOnlyHint=True, idempotentHint=True, destructiveHint=False,
                                            openWorldHint=False)
        result = results[i]["result"]
        assert not result["isError"]
        data = result["structuredContent"]
        jsonschema.validate(data, tool["outputSchema"])
        assert data["snapshot_sha256"] == pin and data["lock_sha256"] == review.pin
        if i > 3:
            assert data["level"] == "L2" and data["state"] == "supported"
    assert subprocess.run(command[:-1]+["0"*64], input="", text=True, capture_output=True, cwd=ROOT).returncode == 2


def test_corrupt_second_page_rolls_back_entire_transition(tmp_path):
    table = tmp_path / "scores.tsv"
    def write(delta):
        table.write_text("id\tv\n" + "".join(f"r{i:03}\t{delta.get(i, 1)}\n" for i in range(198)))
    write({})
    with bm.session("scores", root=tmp_path / "before", public=True) as s:
        scores = s.bind_table(table, key="id")
        for i in range(198):
            s.claim(f"x{i:03}", scores[f"r{i:03}"].v > 0)
    first = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    write({0: -1, 130: -1})
    second = first.advance(tmp_path / "after", {"@e1": {"path": table}})
    with bm.evidence_cache(tmp_path / "cache") as cache:
        a = cache.index(s.lock, expect_lock=first.pin)["snapshot_sha256"]
        b = cache.index(second.path, expect_lock=second.pin, previous=a)["snapshot_sha256"]
        pages = cache._read(cache._manifest(b)["leaves"])
        assert len(pages) == 4 and pages[0] != pages[2]
        with cache.watch(a) as watch:
            with cache.db:
                cache.db.execute("UPDATE blobs SET raw=? WHERE pin=?", (b"[]", pages[2]))
            with pytest.raises(ValueError, match="changed cache object"):
                watch.advance(b)
            assert watch.snapshot == a and watch.advance(a)["visited"] == 0
            assert cache.index(second.path, expect_lock=second.pin)["snapshot_sha256"] == b
            delta = watch.advance(b)
            assert delta["inspected_leaves"] == 128 and delta["total_leaves"] == 198
            assert delta["events"] == second.radar["events"]
            assert delta["visited"] == delta["changed_leaves"] == 2
            assert watch.advance(b)["inspected_leaves"] == 0


def test_normalized_alias_must_be_the_original_field(tmp_path):
    root = tmp_path / "one"
    root.mkdir()
    review, _ = _study(root)
    qs = [[">", ["@e1", "HGNC:1", field], 2.] for field in ("log2fc", "log2FoldChange")]
    with bm.evidence_cache(tmp_path / "fields") as cache:
        first = cache.index(review.path, expect_lock=review.pin)["snapshot_sha256"]
        hits = [cache.query(first, query)["proofs"][0]["premise"] for query in qs]
        assert hits[0] == hits[1]
        table = tmp_path / "two.tsv"
        table.write_text("id\tlog2fc\tlog2FoldChange\nHGNC:1\t3\t-1\n")
        with bm.session("separate", root=tmp_path / "different", public=True) as s:
            row = s.bind_table(table, key="id")["HGNC:1"]
            s.claim("short", row.log2fc > 2)
            s.claim("full", row.log2FoldChange > 2)
        pin = cache.index(s.lock, expect_lock=s.receipt["sha256"])["snapshot_sha256"]
        assert [cache.query(pin, q)["state"] for q in qs] == ["supported", "falsified"]


def test_frozen_preflight_cannot_be_mutated_by_consumers(tmp_path):
    file = tmp_path / "readings.tsv"
    file.write_text("id\tvalue\nA\t3\nB\t-3\n")
    with bm.session("two", root=tmp_path, public=True) as s:
        x = s.bind_table(file, key="id")
        s.claim("opposed", s.merge(x["A"].value > 0, x["B"].value > 0))
    with bm.evidence_cache(tmp_path / "local") as cache:
        pin = cache.index(s.lock, expect_lock=s.receipt["sha256"])["snapshot_sha256"]
        one = cache.triage(pin)
        one["conflicts"][0]["support"][0]["observations"][0]["actual"] = -2
        cache.open(pin).rows.clear()
        two = cache.triage(pin)
        assert two["conflicts"][0]["support"][0]["observations"][0]["actual"] == 3


def test_watch_retains_identity_across_missing_edition(tmp_path):
    with bm.evidence_cache(tmp_path / "cache") as cache:
        pins = []
        for i, row in enumerate(("A\titem-1\t2\n", "", "A\titem-2\t-1\n")):
            path = tmp_path / f"source{i}.tsv"
            path.write_text("key\tidentity\tv\n" + row)
            with bm.session("matched", root=tmp_path / str(i), public=True) as s:
                m = s.bind_table(path, key="key", identity=["identity"])
                s.claim("result", m["A"].v > 0)
            pins.append(cache.index(s.lock, expect_lock=s.receipt["sha256"])["snapshot_sha256"])
        with cache.watch(pins[0]) as watcher:
            assert watcher.advance(pins[1])["events"][0]["event"] == "lost_evidence"
            with pytest.raises(ValueError, match="row identity"):
                watcher.advance(pins[2])
            assert watcher.advance(pins[0])["events"][0]["event"] == "now_supported"


def test_new_budget_reuses_analysis_but_changed_policy_does_not(tmp_path, monkeypatch):
    from biomount import gap_planner
    start, _ = _study(tmp_path)
    calls = []
    original = gap_planner.result
    def counted(*args, **kw):
        calls.append(1)
        return original(*args, **kw)
    monkeypatch.setattr(gap_planner, "result", counted)
    with bm.evidence_cache(tmp_path / "local") as cache:
        pin = cache.index(start.path, expect_lock=start.pin)["snapshot_sha256"]
        assert len(cache.triage(pin)["skip_settled"]) > 0
        assert cache.triage(pin, budget=0, limit=0)["proceed"] == []
        assert len(calls) == 1
        cache.triage(pin, {"weights": {"de-3": 50}})
        assert len(calls) == 2
        with cache.db:
            cache.db.execute("UPDATE blobs SET raw=? WHERE pin=?", (b"{}", cache._manifest(pin)["body"]))
        with pytest.raises(ValueError, match="changed"):
            cache.triage(pin, {"weights": {"de-3": 50}})
