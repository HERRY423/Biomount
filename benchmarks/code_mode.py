"""Offline measurements for the two-tool MCP interface, living reports and signed replicas."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from hashlib import sha256
import json
from pathlib import Path
import platform
import random
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

import biomount as bm
from biomount import a2a_facts as wire, belnap, code_channel, execution, methodology, policy, predicate_core
from examples.discovery import living
from examples.discovery.facts import make_editions, SCOPE, PACK
from examples.planning.rna import SOURCE, PIN

RULE = ["all", ["<", "padj", .05], [">", "log2FoldChange", 1]]
SCRIPT = {"script": [dict(op="batch", table="@e1", rule=RULE, limit=3, bh=True)]}


def measure(fn):
    t = perf_counter_ns()
    result = fn()
    return result, (perf_counter_ns()-t)/1e6


def listing(classic):
    requests = [{"jsonrpc": "2.0", "id": 0, "method": "initialize",
                 "params": {"protocolVersion": "2025-11-25", "capabilities": {}}},
                {"jsonrpc": "2.0", "method": "notifications/initialized"},
                {"jsonrpc": "2.0", "id": 1, "method": "tools/list", "params": {}}]
    cmd = [sys.executable, "-m", "biomount", "--mode", "offline", "serve"]
    p = subprocess.run(cmd + (["--classic"] if classic else []), capture_output=True, text=True, check=True,
                       input="".join(json.dumps(r) + "\n" for r in requests), timeout=30)
    return next(msg["result"] for msg in map(json.loads, p.stdout.splitlines()) if msg.get("id") == 1)


def _token_counts(payloads):
    # Optional offline vocabularies from the npm js-tiktoken package. Never fetch at runtime.
    program = """
    const tokenizer = require("js-tiktoken"), items = JSON.parse(require("fs").readFileSync(0,"utf-8"));
    const results = {};
    for (const key of ["cl100k_base","o200k_base"]) {
      const enc = tokenizer.getEncoding(key);
      results[key] = Object.fromEntries(Object.entries(items).map(([k,v])=>[k,enc.encode(v).length]));
    }
    process.stdout.write(JSON.stringify(results));
    """
    encoded = {k: json.dumps(v, ensure_ascii=False, separators=(",", ":")) for k, v in payloads.items()}
    counts = json.loads(subprocess.run(["node", "-e", program], text=True, capture_output=True,
                                       input=json.dumps(encoded), check=True, timeout=60).stdout)
    for row in counts.values():
        row["list_reduction_percent"] = round((1-row["code"]/row["classic"])*100, 2)
    return counts


def _scalar(view, n):
    # Existing scalar evidence API builds per-cell receipts. This path is an oracle for states,
    # not a wire-throughput baseline. The batch API returns one aggregate commitment.
    terms = [dict(op=op, value=t, inputs=[dict(handle="@e1", path=["", field])]) for op, field, t in RULE[1:]]
    events, counts = {}, {k: 0 for k in belnap.Truth.__members__}
    for i in range(n):
        cells = []
        for test in terms:
            test["inputs"][0]["path"][0] = f"G{i:06}"
            cells.append(view.sources.evaluate(test))
        first, last = [belnap.combine("all", [c[side]["state"] for c in cells]) for side in ("baseline", "current")]
        counts[last.name] += 1
        if first != last:
            event = belnap.transition(first, last)
            events[event] = events.get(event, 0) + 1
    return dict(current=counts, events=events)


def _direct(view, expected):
    """One specialized Python loop on the same complete numeric rows, without scalar receipts."""
    editions = view.sources.parsed["@e1"]
    left, right = (editions[side][1] for side in ("baseline", "current"))
    old = {"supported": 0, "falsified": 0}
    new = dict(old)
    events = {}
    pin = sha256(execution.digest([view.pin, "@e1", RULE, expected["families"]]).encode())

    def above(record):
        adjusted = predicate_core._cell(record["padj"], True, "padj")
        effect = predicate_core._cell(record["log2FoldChange"], True, "log2FoldChange")
        return adjusted < .05 and effect > 1

    assert left.keys() == right.keys()
    for name in sorted(left):
        a, b = above(left[name][1]), above(right[name][1])
        old["supported" if a else "falsified"] += 1
        new["supported" if b else "falsified"] += 1
        encoded = name.encode()
        pin.update(len(encoded).to_bytes(2, "big") + encoded + bytes([1 if a else 2, 1 if b else 2]))
        if a != b:
            key = "now_supported" if b else "now_false"
            events[key] = events.get(key, 0) + 1
    assert events == expected["events"] and pin.hexdigest() == expected["delta_sha256"]
    for k in new:
        assert old[k] == expected["baseline"][k] and new[k] == expected["current"][k]


def batch(root, n, repeats, reference):
    files = [root / name for name in ("before.tsv", "after.tsv")]
    expected = {}
    for side, path in enumerate(files):
        with path.open("w", encoding="utf-8") as f:
            f.write("id\tlog2FoldChange\tpvalue\tpadj\n")
            for i in range(n):
                up = i % 2 == 0
                if side == 1 and i % 997 == 0:
                    event = "now_false" if up else "now_supported"
                    expected[event] = expected.get(event, 0) + 1
                    up = not up
                # Distinct effect sizes and raw p-values. The complete BH adjustment
                # is 0.01 at every rank, with changes in both effect directions.
                effect = 2 + i/n if up else -1 - i/n
                pvalue = .01 * (i+1) / n
                f.write(f"G{i:06}\t{effect}\t{pvalue}\t.01\n")
    with bm.session("large", root=root / "capture", public=True) as s:
        frame = s.bind_table(files[1], key="id", before=files[0], check_bh=True)
        s.claim("first", frame["G000000"].padj < .05)
    from types import SimpleNamespace
    ref = SimpleNamespace(path=s.lock, pin=s.receipt["sha256"])
    channel, load_ms = measure(lambda: code_channel.CodeChannel(review=ref))
    view = channel.review
    times = []
    for _ in range(repeats):
        response, ms = measure(lambda: channel.call("epistemic_exec", SCRIPT))
        times.append(ms)
    result, = response["structuredContent"]["results"]
    other = {"script": [dict(op="batch", table="@e1", rule=["all", ["<", "padj", .05],
                                                               [">", "log2FoldChange", 2.5]])]}
    changed = channel.call("epistemic_exec", other)["structuredContent"]["results"][0]
    assert changed["delta_sha256"] != result["delta_sha256"]
    if n >= 5:
        assert changed["current"] != result["current"]
    assert result["rows"] == n and result["events"] == expected
    stats = dict(rows=n, unique_raw_probabilities=n, unique_effects=n,
                 lock_replay_with_bh_ms=load_ms, first_query_ms=times[0], batch_ms=times,
                 warm_median_ms=median(times[1:]) if repeats > 1 else None, median_ms=median(times),
                 changes=result["changed"], events=result["events"], examples=len(result["examples"]),
                 rows_per_second=round(1000*n/median(times)))
    if reference:
        direct = [measure(lambda: _direct(view, result))[1] for _ in range(repeats)]
        oracle, scalar_ms = measure(lambda: _scalar(view, n))
        assert all(result[k] == v for k, v in oracle.items())
        stats.update(direct_loop_ms=direct, direct_median_ms=median(direct), same_direct_digest=True,
                     direct_to_first_ratio=round(median(direct)/times[0], 2),
                     direct_to_warm_ratio=round(median(direct)/median(times[1:]), 2) if repeats > 1 else None,
                     scalar_receipts_ms=scalar_ms, same_counts_and_events=True,
                     scalar_to_first_ratio=round(scalar_ms/times[0], 2),
                     scalar_receipts_to_aggregate_ratio=round(scalar_ms/median(times), 2))
    return stats, response


def _reports(root, output):
    entry = root / "living"
    pins = living.prepare(entry)
    before = bm.open_session(entry / "first/biomount.lock", expect_lock=pins["previous_pin"])
    after = bm.open_session(entry / "second/biomount.lock", expect_lock=pins["expect_lock"])
    template = (entry / "template.md").read_text(encoding="utf-8")
    spec = living.BINDINGS
    report = before.report(template, spec)
    latest, times = None, []
    for _ in range(250):
        latest, ms = measure(lambda: report.advance(after))
        times.append(ms)
    ids = [c["paragraph"] for c in latest.narrative_invalidation_diff]
    assert ids == [4, 11] and latest.markdown == after.report(template, spec).markdown
    if output:
        for name, raw in latest.files().items():
            (output / name).write_bytes(raw)
        (output / "original.md").write_text(report.markdown, encoding="utf-8")
    return dict(verified_in_memory=True, iterations=len(times), median_ms=median(times),
                p95_ms=sorted(times)[237], max_ms=max(times), model_calls=0, paragraphs=pins["paragraphs"],
                versions=pins["versions"], archive_sha256=pins["archive_sha256"],
                rendered=latest.manifest["rendered"], invalidated=ids, agrees_with_full_compile=True)


def nfcore(root):
    assert sha256(SOURCE.read_bytes()).hexdigest() == PIN
    with bm.session("nf", root=root / "nf", public=True) as s:
        t = s.bind_table(SOURCE, key="gene_id", check_bh=True)
        s.claim("missing", t["ENSMUSG00000023978"].padj < .05)
    study = bm.open_session(s.lock, expect_lock=s.receipt["sha256"])
    rows = study.sources.parsed["@e1"]["current"][1]
    return dict(sha256=PIN, **methodology.summary(rows, check_bh=True))


def swarm(root, n, output):
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey

    # Use independent issuer keys. The two synthetic evidence editions are shared
    # intentionally so that duplicate claims cannot acquire statistical weight.
    editions = make_editions(root)
    trusted = {}
    inputs = []
    t = perf_counter_ns()
    for i in range(n):
        name = f"https://agent-{i:04}.example/a2a"
        key = Ed25519PrivateKey.generate()
        trusted[name] = wire.public_text(key.public_key())
        signer = bm.fact_signer(name, key)
        part = signer.issue(editions[int(i == n-1)], "signal", entity="HGNC:6407", scope=SCOPE, pack=PACK)
        inputs.append((signer.card, part))
    signing_ms = (perf_counter_ns()-t) / 1e6

    def replica():
        return bm.fact_bus(trusted, packs=[PACK], require_bh=True, status="supported", max_age_days=30,
                           as_of=date(2026, 3, 1))

    def receive(shard, items):
        for card, part in items:
            shard.add(card, part)

    replicas = [replica() for _ in range(min(n, 16))]
    rng = random.Random(13)
    shuffled = inputs + inputs[::10]
    rng.shuffle(shuffled)
    start = perf_counter_ns()
    with ThreadPoolExecutor(max_workers=len(replicas)) as workers:
        jobs = [workers.submit(receive, r, shuffled[j::len(replicas)]) for j, r in enumerate(replicas)]
        for job in jobs:
            job.result()
    receive_ms = (perf_counter_ns()-start) / 1e6
    x = replica()
    _, merge_ms = measure(lambda: [x.merge(peer) for peer in replicas])
    y = replica()
    receive(y, reversed(inputs))
    result = x.snapshot()
    assert result["facts"] == n and result["states"] == {"conflicted": 1} and result["authorized"] == 0
    assert y.export() == x.export() and x.merge(y) == 0
    proposition, = result["adjudicate"]
    assert len(x.inspect(proposition)["witnesses"]) == n
    dissent = x.witnesses(proposition, status="falsified")
    assert dissent["total"] == 1 and dissent["active_by_status"] == {"supported": n-1, "falsified": 1}
    assert x.evidence(dissent["witnesses"][0]["member"])["summary"]["status"] == "falsified"
    _, elapsed = measure(lambda: [x.decision(proposition) for _ in range(10000)])
    if output:
        # Two synthetic, independently verifiable examples. No private key is exported.
        sample = [inputs[0], inputs[-1]]
        keys = {c["supportedInterfaces"][0]["url"]: trusted[c["supportedInterfaces"][0]["url"]] for c, _ in sample}
        (output / "handoff.json").write_text(json.dumps(dict(illustrative_keys=keys, packets=[
            dict(card=card, message=wire.message(p)) for card, p in sample]), indent=2), encoding="utf-8")
    sizes = [len(wire.canonical(p)) for _, p in inputs]
    stats = dict(issuers=n, distinct_input_editions=2, replicas=len(replicas), duplicate_deliveries=len(shuffled)-n,
                 support=n-1, refute=1, dissent_retrieved=len(dissent["witnesses"]), state="conflicted", authorized=False, witnesses=n, order_independent=True,
                 sign_and_reopen_ms=signing_ms, receive_ms=receive_ms, verified_merge_ms=merge_ms,
                 mean_lookup_us=elapsed/10, max_part_bytes=max(sizes), card_bytes=len(wire.canonical(inputs[0][0])),
                 max_combined_bytes=max(len(wire.canonical(c))+len(wire.canonical(p)) for c, p in inputs))
    return stats, inputs[0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rows", type=int, default=100000)
    p.add_argument("--issuers", type=int, default=1000)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--scalar", action="store_true", help="also compare a direct loop and the scalar receipt oracle")
    p.add_argument("--tokens", action="store_true", help="requires a local Node.js installation of js-tiktoken")
    p.add_argument("--out", type=Path, help="new directory for the measurements and two synthetic messages")
    args = p.parse_args()
    if not 2 <= args.rows <= 200000 or not 2 <= args.issuers <= 4096 or not 1 <= args.repeats <= 50:
        p.error("choose 2..200000 rows, 2..4096 issuers and 1..50 repeats")
    if args.out:
        args.out.mkdir(mode=0o700, exist_ok=False)
    with TemporaryDirectory() as work, policy.mount("offline"):
        root = Path(work)
        classic, code = listing(True), listing(False)
        assert len(classic["tools"]) == 14 and len(code["tools"]) == 2
        data, summary = batch(root, args.rows, args.repeats, args.scalar)
        reports = _reports(root, args.out)
        result, (card, part) = swarm(root, args.issuers, args.out)
        stats = dict(python=platform.python_version(), platform=platform.system(), batch=data, reports=reports,
                     swarm=result, nfcore=nfcore(root), tool_counts=dict(classic=14, code=2))
        if args.tokens:
            stats["compact_json_tokens"] = _token_counts(dict(classic=classic, code=code, batch=summary,
                script=SCRIPT, fact_summary=part["data"]["fact"]["summary"], part=part, card=card))
        if args.out:
            for name, doc in (("metrics", stats), ("script", SCRIPT), ("batch", summary), ("tools", code)):
                (args.out / f"{name}.json").write_text(json.dumps(doc, indent=2, sort_keys=True)+"\n", encoding="utf-8")
        print(json.dumps(stats, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
