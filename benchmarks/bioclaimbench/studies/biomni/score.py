"""Reconstruct every Biomni prompt and score the fixed ReAct experiment offline."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .panel import build, check, digest
    from .solver import ORDER, plan, project, prompt, screen, text_hash, vcf
else:
    sys.path.insert(0, str(HERE))
    from panel import build, check, digest
    from solver import ORDER, plan, project, prompt, screen, text_hash, vcf

RECORDS = "8db6f16270db605ba548372c613ef8a80756c604ed59d285c6a98f53e719dced"
PLAN = "13c1dfcab6ebcaa16c35491c279bdfee7b3be92cb16bb5b19a6b5b15155672f4"
REPORTS = "142d2b77498d8a411ab6aeaeeeabc5d2529f81cca92ded1afd33df288246d7e1"
ARMS = ("direct", "radar")
VALUES = ("input_tokens", "output_tokens", "wall_ns", "inference_ns", "tool_ns")


def packets():
    blob = (HERE / "records.json.gz").read_bytes()
    check(digest(blob) == RECORDS, "unexpected source projection")
    meta, expected, keys = build(json.loads(gzip.decompress(blob)))
    raw, spec = plan()
    check(raw == expected and text_hash(spec) == PLAN, "query or plan changed")
    check(len(raw) == 48 and len(meta["selected"]) == 16, "unexpected sample")
    return meta, raw, keys


def baseline(row):
    (changed,) = (r for r in row["table"] if r["before"] != r["after"])
    offset = int(row["number"] == "R")
    ordinal = row["alt"].index(changed["alt"])
    action = "hold"
    if len(row["ids"]) == len(row["alt"]) + offset:
        action = "review" if row["ids"][ordinal + offset] == changed["allele_id"] else "block"
    return [ordinal + 1, action]


def radar_rule(row, report):
    (hit,) = project(report)
    action = {"identity_mismatch": "block", "identity_unresolved": "hold"}.get(hit["kind"], "review")
    return [row["alt"].index(hit["alt"]) + 1, action]


def verify_screen(records, queries, keys):
    check(text_hash(records) == REPORTS, "different lookup results")
    for (key, row), report in zip(queries.items(), records):
        check(report["inputs"][0]["decoded_sha256"] == digest(vcf(row)), "wrong input for lookup")
        check(
            baseline(row) == radar_rule(row, report) == keys[key]["answer"], "lookup and reference disagree"
        )


def positive(x):
    return type(x) is int and x > 0


def outputs(path, arm, repeat, runs, queries, keys):
    head, *answers = [json.loads(line) for line in path.read_bytes().splitlines()]
    check((head["arm"], head["repeat"], head["plan"]) == (arm, repeat, PLAN), "incorrect arm")
    check(
        positive(head["load_ns"]) and head["run"] not in runs and re.fullmatch("[a-f0-9]{32}", head["run"]),
        "missing or reused run",
    )
    runs.add(head["run"])
    check([a["key"] for a in answers] == list(queries), "wrong coverage")
    if arm == "radar":
        verify_screen([a["report"] for a in answers], queries, keys)
    rows = {}
    for a in answers:
        key = a["key"]
        q = queries[key]
        visible = dict(q)
        check(("report" in a) == (arm == "radar"), "wrong evidence")
        if arm == "radar":
            visible["radar"] = project(a["report"])
        content = prompt(visible).encode()
        check(a["prompt"] == digest(content) and a["tool"] == text_hash(visible), "wrong prompt")
        check(
            all(positive(a[k]) for k in VALUES) and a["tool_ns"] + a["inference_ns"] <= a["wall_ns"],
            "invalid cost",
        )
        check(
            a["input_tokens"] <= len(content) and a["output_tokens"] <= 16 and a["input_tokens"] + 16 <= 2048,
            "invalid usage",
        )
        raw = a["answer"]
        pred = json.loads(raw) if re.fullmatch(r'\[[12],"(?:review|block|hold)"\]', raw) else [None, None]
        expect = keys[key]["answer"]
        rows[key] = dict(
            **{k: a[k] for k in VALUES},
            raw=raw,
            correct=pred == expect,
            ordinal=pred[0] == expect[0],
            action=pred[1] == expect[1],
            invalid=pred[0] is None,
            condition=keys[key]["condition"],
            locus=q["locus"],
            number=q["number"],
            approved=pred[1] == "review",
            false_clearance=pred[1] == "review" and expect[1] != "review",
        )
    return rows


def counts(rows):
    data = list(rows)
    return dict(
        n=len(data),
        **{
            k: sum(r[k] for r in data)
            for k in ("correct", "ordinal", "action", "invalid", "approved", "false_clearance")
        },
    )


def groups(rows):
    return Counter(r["locus"] for r in rows if r["correct"])


def summarize(first, second):
    rows = [*first.values(), *second.values()]
    total = {k: sum(r[k] for r in rows) for k in VALUES}
    return dict(
        **counts(rows),
        **total,
        total_tokens=total["input_tokens"] + total["output_tokens"],
        unsafe_controls=sum(r["condition"] != "exact" for r in rows),
        repeat_agreement=sum(a["raw"] == second[k]["raw"] for k, a in first.items()),
        repeat_correct=sum(a["correct"] and second[k]["correct"] for k, a in first.items()),
        triplets_correct=sum(n == 3 for trial in (first, second) for n in groups(trial.values()).values()),
        first=counts(first.values()),
        by_condition={
            key: counts(r for r in rows if r["condition"] == key)
            for key in ("exact", "swapped", "incomplete")
        },
        by_number={x: counts(r for r in rows if r["number"] == x) for x in ("A", "R")},
    )


def paired(a, b, keys):
    by_locus = Counter()
    gains = losses = 0
    for x, y in zip(a, b):
        for key in keys:
            change = int(y[key]["correct"]) - int(x[key]["correct"])
            by_locus[keys[key]["locus"]] += change
            gains += change > 0
            losses += change < 0
    return dict(
        n=len(a) * len(keys),
        gains=gains,
        losses=losses,
        loci_better=sum(v > 0 for v in by_locus.values()),
        loci_worse=sum(v < 0 for v in by_locus.values()),
        loci_tied=sum(v == 0 for v in by_locus.values()),
        difference_by_locus=dict(by_locus),
    )


def grade(folder):
    meta, queries, keys = packets()
    files = {f"{arm}-{rep}.jsonl" for arm, rep in ORDER}
    check({p.name for p in folder.iterdir()} == files, "expected four complete traces")
    runs = set()
    comparisons = {name: [] for name in ARMS}
    for arm, rep in ORDER:
        trial = outputs(folder / f"{arm}-{rep}.jsonl", arm, rep, runs, queries, keys)
        comparisons[arm].append(trial)
    direct, radar = (comparisons[k] for k in ARMS)
    return dict(
        plan=PLAN,
        controls=len(queries),
        loci=len(meta["selected"]),
        unique_snv_loci=meta["snv_loci"],
        eligible=meta["eligible"],
        selected=Counter(x["kind"] for x in meta["selected"]),
        deterministic=dict(raw_rule=len(keys), radar_rule=len(keys)),
        arms={name: summarize(*trials) for name, trials in comparisons.items()},
        paired_first=paired(direct[:1], radar[:1], keys),
        paired_both=paired(direct, radar, keys),
        scope="Post hoc synthetic mergers of paired public alleles. One required tool, no autonomous retrieval. "
        "A clearance means the model selected review despite conflicting or incomplete IDs. "
        "A locus is the unit of contrast; repeats and perturbations are dependent.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("--bm", type=Path, help="optionally regenerate all reports with an installed CLI")
    parser.add_argument("--catalog", type=Path)
    args = parser.parse_args()
    if bool(args.bm) != bool(args.catalog):
        parser.error("pass --bm and --catalog together")
    if args.bm:
        _, raw, gold = packets()
        verify_screen(
            [screen(r, args.bm.absolute(), args.catalog.resolve()) for r in raw.values()], raw, gold
        )
    print(json.dumps(grade(args.traces), sort_keys=True, allow_nan=False, indent=2))
