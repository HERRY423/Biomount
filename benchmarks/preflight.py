"""Reproduce cache and observation-planning measurements without contacting a provider."""

import argparse
from collections import Counter
from contextlib import redirect_stdout
import csv
from decimal import Decimal
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import platform
import shutil
import sqlite3
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import biomount as bm
from biomount import gap_planner, linked_study, native_graph
from examples.discovery import panel
from examples.planning import rna

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/planning/preflight"


def measure(fn):
    start = perf_counter_ns()
    answer = fn()
    return answer, (perf_counter_ns() - start) / 1e6


def timed(fn, samples):
    first, cold = measure(fn)
    durations = []
    for _ in range(samples):
        out, elapsed = measure(fn)
        if out != first:
            raise ValueError("non-reproducible decision")
        durations.append(elapsed)
    return dict(first_ms=round(cold, 6), p50_ms=round(median(durations), 6),
                p95_ms=round(sorted(durations)[math.ceil(samples*.95) - 1], 6), repeats=samples)


def seal(folder):
    with redirect_stdout(io.StringIO()):
        if linked_study.command(["--root", str(folder), "--plan", "plan.json"]):
            raise ValueError("failed to seal study")
    lock = folder / "biomount.lock"
    return lock, sha256(lock.read_bytes()).hexdigest()


def stdio(db, snapshot, lock, native, cfg, repeats):
    """One persistent server. Include framing, worker dispatch and JSON parsing."""
    command = [sys.executable, "-m", "biomount", "serve", "--evidence-cache", str(db),
               "--expect-lock", lock, "--expect-snapshot", snapshot]
    if native:
        command.extend(["--native", str(native)])
    with subprocess.Popen(command, text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        seq = 0
        def rpc(method, **params):
            nonlocal seq
            seq += 1
            proc.stdin.write(json.dumps(dict(jsonrpc="2.0", id=seq, method=method, params=params)) + "\n")
            proc.stdin.flush()
            response = json.loads(proc.stdout.readline())
            if response.get("id") != seq or "error" in response or response["result"].get("isError"):
                raise ValueError("MCP preflight failed")
            return response["result"]

        try:
            rpc("initialize", protocolVersion="2025-11-25", capabilities={},
                clientInfo={"name": "local-benchmark", "version": "1"})
            proc.stdin.write(json.dumps(dict(jsonrpc="2.0", method="notifications/initialized")) + "\n")
            proc.stdin.flush()
            tools = rpc("tools/list")["tools"]
            if {t["name"] for t in tools} != {"evidence_query", "evidence_triage"}:
                raise ValueError("a frozen channel must expose only planning tools")
            result = timed(lambda: rpc("tools/call", name="evidence_triage", arguments={"policy": cfg}), repeats)
        finally:
            proc.stdin.close()
            proc.wait(timeout=15)
        if proc.returncode:
            raise ValueError("MCP server exited unsuccessfully")
        return result


def preflight(root, native, repeats, cli):
    base = shutil.copytree(EXAMPLE, root / "preflight")
    cfg = json.loads((base / "policy.json").read_bytes())
    lock, pin = seal(base)
    db = root / "local.sqlite"
    with bm.evidence_cache(db, native=native) as cache:
        index = cache.index(lock, expect_lock=pin)
        snapshot = index["snapshot_sha256"]
    live = bm.open_session(lock, expect_lock=pin).triage(cfg)
    if live["counts"]["proceed"] != 1 or live["selected_cost"] != 100:
        raise ValueError("budget or prior handling differs")
    policy = root / "policy.json"
    shutil.copyfile(base / "policy.json", policy)
    base.rename(root / "sealed-away")
    with bm.evidence_cache(db, native=native, readonly=True) as cache:
        frozen = timed(lambda: cache.triage(snapshot, cfg), repeats)
        if cache.triage(snapshot, cfg) != dict(live, snapshot_sha256=snapshot):
            raise ValueError("cached triage differs")
        result = dict(counts=live["counts"], physical_actions=live["actions"], selected_cost=live["selected_cost"],
                      unit=live["cost_unit"], in_process_snapshot=frozen, lock_sha256=pin)
    if cli:
        args = [sys.executable, "-m", "biomount", "triage", "--snapshot", snapshot,
                "--cache", str(db), "--policy", str(policy)]
        if native:
            args.extend(["--native", str(native)])
        result["fresh_process_snapshot"] = timed(lambda: subprocess.check_output(args), min(repeats, 11))
        result["resident_stdio"] = stdio(db, snapshot, pin, native, cfg, repeats)
    raw = root / "nfcore"
    rna.prepare(raw)
    lock, pin = seal(raw)
    review = bm.open_session(lock, expect_lock=pin)
    counts = review.triage(limit=22)["counts"]
    if (counts["skip_inert"], counts["review"], counts["proceed"]) != (15, 7, 0):
        raise ValueError("unexpected missing-adjustment decision")
    result["nf_core"] = dict(source_sha256=rna.PIN, claims=len(review.rows), counts=counts)
    return result


def historical(root, native):
    """Check every frozen aggregate label and compare the sparse watch with live replay."""
    first, _ = panel.capture(root / "early", earlier_only=True)
    last, ids = panel.capture(root / "late")
    db = root / "labels.sqlite"
    with bm.evidence_cache(db, native=native) as cache:
        a = cache.index(first.path, expect_lock=first.pin)["snapshot_sha256"]
        b = cache.index(last.path, expect_lock=last.pin, previous=a)["snapshot_sha256"]
    checked = Counter()
    labels = [list(values) for values in (panel.SUPPORTS, panel.REFUTES, panel.CONFLICTS)]
    live = last.triage()
    if any(item["witness_relation"] != "same_readings" for item in live["conflicts"]):
        raise ValueError("a single aggregate label cannot establish independent witnesses")
    with bm.evidence_cache(db, native=native, readonly=True) as cache, cache.watch(a) as watch:
        delta = watch.advance(b, expect_lock=last.pin)
        if delta["events"] != last.radar["events"] or cache.triage(b) != dict(live, snapshot_sha256=b):
            raise ValueError("sparse watch or preflight differs from the paired panel replay")
        preview = cache.triage(b, preview=10)
        pages = 1
        for group in preview["truncated"]:
            collected = list(preview[group])
            part = preview
            while group in part["truncated"]:
                cursor, = [item for item in part["next_pages"] if item["section"] == group]
                part = cache.triage(b, preview=10, cursor=cursor)
                if not part[group] or part["selected_cost"] != live["selected_cost"] or len(json.dumps(part)) > 65536:
                    raise ValueError("invalid continuation of the planning result")
                collected.extend(part[group])
                pages += 1
            if collected != live[group]:
                raise ValueError("paged results differ from the complete plan")
        for name, expected in last.rows.items():
            q = ["labels", ["@e1", name[1:], "ClinicalSignificance"], labels]
            item = cache.query(b, q)
            state = expected["current"]
            decision = {"conflicted": "review", "undetermined": "defer"}.get(state, "skip")
            if (item["level"], item["state"], item["decision"]) != ("L1", state, decision):
                raise ValueError("aggregate label mismatch")
            checked[decision] += 1
        if watch.advance(b)["visited"] or watch.advance(a)["changed_leaves"] != len(delta["events"]):
            raise ValueError("non-reversible label transition")
    return dict(earlier_rows=len(ids[0]), later_rows=len(ids[1]), source_pins=[
        last.events[0][side] for side in ("baseline", "current")], triage=live["counts"],
        exact_query_decisions=dict(checked), visited=delta["visited"], events=len(delta["events"]),
        sparse_equals_live=True, preview_pages=pages)


def numeric_control(root, native):
    """Compare exact and implied decisions with independent printed decimal comparisons."""
    raw = rna.SOURCE.read_bytes()
    if sha256(raw).hexdigest() != rna.PIN:
        raise ValueError("unexpected nf-core input")
    rows = list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))
    with bm.session("thresholds", root=root / "numeric", public=True) as session:
        table = session.bind_table(rna.SOURCE, key="gene_id")
        for i, row in enumerate(rows):
            session.claim(f"q{i}", table[row["gene_id"]].padj < .001)
    db = root / "numbers.sqlite"
    with bm.evidence_cache(db, native=native) as cache:
        pin = cache.index(session.lock, expect_lock=session.receipt["sha256"])["snapshot_sha256"]
    counts = {k: Counter() for k in ("same", "weaker", "stricter")}
    expected = []
    for tag, cut in (("same", "0.001"), ("weaker", "0.05"), ("stricter", "0.0001")):
        for row in rows:
            value = None if row["padj"] == "NA" else Decimal(row["padj"])
            if tag == "same":
                level = "L1"
            else:
                enough = value is not None and (value < Decimal("0.001")) == (tag == "weaker")
                level = "L2" if enough else "miss"
            truth = (None if level == "miss" else "undetermined" if value is None else
                     "supported" if value < Decimal(cut) else "falsified")
            decision = "skip" if truth in ("supported", "falsified") else "defer"
            counts[tag][truth or "miss"] += 1
            expected.append((["<", ["@e1", row["gene_id"], "padj"], float(cut)], level, truth, decision))

    def sweep(preload):
        digest = sha256()
        with bm.evidence_cache(db, native=native, readonly=True) as cache:
            if preload:
                cache.preload(pin, expect_lock=session.receipt["sha256"])
            for query, level, truth, decision in expected:
                hit = cache.query(pin, query)
                if (hit["level"], hit["state"], hit["decision"]) != (level, truth, decision):
                    raise ValueError("unsupported numeric cache shortcut")
                digest.update(hit["derivation_sha256"].encode())
        return digest.hexdigest()

    # Three full passes over the same entities, one per cutoff. Include opening,
    # authentication and teardown. Reverse the treatment order in the second pair.
    times, proofs = {"on_demand_ms": [], "preloaded_ms": []}, set()
    for enabled in (False, True, True, False):
        trace, elapsed = measure(lambda: sweep(enabled))
        proofs.add(trace)
        times["preloaded_ms" if enabled else "on_demand_ms"].append(elapsed)
    if len(proofs) != 1:
        raise ValueError("different derivations across threshold passes")
    return dict(rows=len(rows), source_sha256=rna.PIN, queries=len(rows)*3,
                matched_decimal_control=True, outcomes=counts, derivations_sha256=proofs.pop(),
                three_passes_including_setup=times)


def lookup(root, size, repeats, native, percent=1, spread=False):
    source = root / "observed.tsv"
    changed = max(1, size * percent // 100)
    edits = {i * size // changed if spread else i for i in range(changed)}

    def write(modified):
        with source.open("w", newline="") as f:
            f.write("gene\tpadj\tlog2FoldChange\n")
            for i in range(size):
                f.write(f"DEMO:{i:06}\t0.0001\t{-1 if i in modified else 3}\n")
    write(set())
    with bm.session("cohort", root=root / "edition-1", public=True) as study:
        table = study.bind_table(source, key="gene")
        for i in range(size):
            row = table[f"DEMO:{i:06}"]
            study.claim(f"check-{i:06}", (row.padj < .001) & (row.log2fc > 2))
    review = bm.open_session(study.lock, expect_lock=study.receipt["sha256"])
    write(edits)
    after = review.advance(root / "edition-2", {"@e1": {"path": source}})
    db = root / "cohort.sqlite"
    with bm.evidence_cache(db, native=native) as cache:
        a, prime = measure(lambda: cache.index(review.path, expect_lock=review.pin))
        first = a["snapshot_sha256"]
        b, incremental = measure(lambda: cache.index(after.path, expect_lock=after.pin, previous=first))
        second = b["snapshot_sha256"]
    with bm.evidence_cache(root / "fresh.sqlite", native=native) as empty:
        fresh, cold = measure(lambda: empty.index(after.path, expect_lock=after.pin))
    if fresh["snapshot_sha256"] != second or b["reused_leaves"] != 2*(size-changed):
        raise ValueError("incremental replay differs from a full replay")

    # Close the connection, move both archives and original source, and open
    # the SQLite cache read-only. No measured hit can fall back to raw reads.
    for target in (review.path.parent, after.path.parent, source):
        target.rename(target.with_name("hidden-" + target.name))
    def predicate(q, effect, row=0):
        gene = f"DEMO:{row:06}"
        return ["all", ["<", ["@e1", gene, "padj"], q], [">", ["@e1", gene, "log2fc"], effect]]

    result = dict(nodes=a["nodes"], claims=size, modified_rows=changed,
                  edit_pattern="spread" if spread else "contiguous",
                  prime_index_ms=prime, incremental_index_ms=incremental, reindex_without_reuse_ms=cold,
                  identical_snapshot=True, evaluated_leaves=b["evaluated_leaves"],
                  reused_leaves=b["reused_leaves"], baseline_visits=b["baseline_visits"],
                  update_visits=b["update_visits"], sqlite_bytes=db.stat().st_size)

    def distinct_entities(cache, level, q, effect):
        rows = iter(range(size))
        proofs = []

        def distinct():
            index = next(rows)
            answer = cache.query(first, predicate(q, effect, index))
            if (answer["level"] != level or answer["decision"] != "skip" or answer["state"] != "supported"
                    or [p["entity"] for p in answer["proofs"]] != [f"DEMO:{index:06}"] * 2):
                raise ValueError("invalid proof for a new entity")
            proofs.append(answer["derivation_sha256"])
            return True
        return timed(distinct, min(size - 1, max(100, repeats), 1000)), proofs

    controls = {}
    for level, q, effect in [("L1", .001, 2), ("L2", .05, 1)]:
        query = predicate(q, effect)
        with bm.evidence_cache(db, native=native, readonly=True) as cache:
            result[level] = timed(lambda: cache.query(first, query), max(100, repeats))
            proof = cache.query(first, query)
            if proof["level"] != level or proof["state"] != "supported" or len(proof["proofs"]) != 2:
                raise ValueError("invalid cache proof")
        # Touch a different entity each time. Every lookup must authenticate
        # two new field proofs, even if SQLite has their pages in memory.
        with bm.evidence_cache(db, native=native, readonly=True) as cache:
            result[level + "_distinct_entities"], controls[level] = distinct_entities(cache, level, q, effect)

    with bm.evidence_cache(db, native=native, readonly=True) as cache:
        info, cost = measure(lambda: cache.preload(first, expect_lock=review.pin))
        result["preload"] = dict(info, setup_ms=cost)
        for level, q, effect in [("L1", .001, 2), ("L2", .05, 1)]:
            result["preload"][level + "_distinct_entities"], proofs = distinct_entities(cache, level, q, effect)
            if proofs != controls[level]:
                raise ValueError("preloaded proof differs from an on-demand lookup")
        result["preload"]["identical_proofs"] = True

    with bm.evidence_cache(db, native=native, readonly=True) as cache, cache.watch(first) as watcher:
        durations = []
        for i in range(repeats+1):
            diff, duration = measure(lambda: watcher.advance(second))
            if (diff["events"] != after.radar["events"] or len(diff["events"]) != changed or
                    diff["visited"] != 2*changed or diff["changed_leaves"] != changed):
                raise ValueError("sparse transition mismatch")
            if i:
                durations.append(duration)
            else:
                result["first_transition_ms"] = duration
            if watcher.advance(second)["visited"]:
                raise ValueError("repeating the edition must be a no-op")
            watcher.advance(first)
        result["L3"] = dict(changed_leaves=diff["changed_leaves"], total_leaves=diff["total_leaves"],
                           inspected_leaves=diff["inspected_leaves"], visited=diff["visited"],
                           p50_ms=median(durations), p95_ms=sorted(durations)[math.ceil(.95*repeats)-1], repeats=repeats)
    return result


def factors(native, repeats):
    states = {f"q{i:03}": None for i in range(128)}
    names = list(states)
    plan = {k: ("predicate", []) for k in names}
    for i in range(0, len(names), 2):
        plan[f"or{i}"] = ("any", names[i:i+2])
    plan["decision"] = ("all", list(plan)[128:])
    roots = {"decision": "decision"}
    kernel = native_graph.Kernel(native) if native else None

    def run():
        return gap_planner.analyze(plan, roots, states, native=kernel)
    timing = timed(run, repeats)
    out = run()
    expected = gap_planner.analyze(plan, roots, states)
    reference = {row["node"]: row for row in expected["ranking"]}
    if (out["sensitivity"]["decision"]["method"] != "exact" or out["guaranteed_plan"]["cost"] != 128
            or out["guaranteed_plan"] != expected["guaranteed_plan"]
            or set(reference) != set(states) or {row["node"] for row in out["ranking"]} != set(states)
            or any(row["scenarios"] != reference[row["node"]]["scenarios"] or not math.isclose(
                row["decision_bits"], reference[row["node"]]["decision_bits"], rel_tol=1e-9, abs_tol=1e-16)
                for row in out["ranking"])):
        raise ValueError("factor result differs from the reference")
    return dict(open_premises=128, nodes=len(plan), **timing, **out["sensitivity"]["decision"])


def large_files(root):
    import pyarrow as pa
    import pyarrow.parquet as pq
    tsv, parquet = root / "million.tsv", root / "million.parquet"
    with tsv.open("w", newline="") as f:
        f.write("id\tv\tignored\n")
        for i in range(1_000_000):
            f.write(f"E{i}\t{i}\t{sha256(str(i).encode()).hexdigest()}\n")
    schema = pa.schema([("id", pa.string()), ("v", pa.int64()), ("ignored", pa.string())])
    with pq.ParquetWriter(parquet, schema, compression="NONE", use_dictionary=False) as writer:
        for first in range(0, 1_000_000, 50_000):
            rows = range(first, first + 50_000)
            writer.write_table(pa.Table.from_arrays([[f"E{i}" for i in rows], list(rows),
                [sha256(str(i).encode()).hexdigest() for i in rows]], schema=schema))
    results = {}
    for engine, path in [("tsv", tsv), ("arrow", parquet), ("duckdb", parquet)]:
        folder = root / engine
        folder.mkdir()
        target = folder / path.name
        shutil.copyfile(path, target)
        table = dict(path=path.name, role="source", key="id")
        if engine != "tsv":
            table["engine"] = engine
        spec = dict(name="projection", public=True, tables={"t": table},
                    claims={"match": ["==", ["t", "E999999", "v"], 999999]})
        (folder / "plan.json").write_text(json.dumps(spec))
        (lock, pin), elapsed = measure(lambda: seal(folder))
        view, replay = measure(lambda: bm.open_session(lock, expect_lock=pin))
        saved = sum(p.stat().st_size for p in (folder / ".biomount/objects").iterdir())
        if view.rows["match"]["current"] != "supported" or saved > 64 or target.stat().st_size <= 64 << 20:
            raise ValueError("large source was not projected as expected")
        results[engine] = dict(rows=1_000_000, source_bytes=target.stat().st_size,
                               selected_data_bytes=saved, seal_ms=elapsed, live_replay_ms=replay)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="trusted local Rust library")
    parser.add_argument("--size", type=int, default=2500)
    parser.add_argument("--repeats", type=int, default=31)
    parser.add_argument("--changed-percent", type=int, default=1, choices=range(1, 6))
    parser.add_argument("--spread", action="store_true", help="spread edited rows across the whole table")
    parser.add_argument("--large-files", action="store_true", help="also generate million-row TSV and Parquet files")
    parser.add_argument("--cli", action="store_true", help="also measure fresh processes and a persistent MCP channel")
    args = parser.parse_args()
    if not 100 <= args.size <= 15000 or not 3 <= args.repeats <= 10000:
        parser.error("use 100–15000 claims and 3–10000 repetitions")
    with TemporaryDirectory() as work:
        root = Path(work)
        result = dict(runtime=dict(python=platform.python_version(), sqlite=sqlite3.sqlite_version,
                                   machine=platform.machine(), system=platform.system(),
                                   native_sha256=sha256(args.native.read_bytes()).hexdigest() if args.native else None),
                      factor_plan=factors(args.native, args.repeats),
                      preflight=preflight(root, args.native, args.repeats, args.cli),
                      aggregate_labels=historical(root, args.native),
                      numeric_thresholds=numeric_control(root, args.native),
                      cache=lookup(root, args.size, args.repeats, args.native, args.changed_percent, args.spread))
        if args.large_files:
            result["projection"] = large_files(root)
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
