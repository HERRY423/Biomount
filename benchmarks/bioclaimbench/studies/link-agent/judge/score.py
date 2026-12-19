"""Regrade the two bibliographic source views, reference rules and model without a network."""

import argparse
from collections import Counter
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path[:0] = [str(HERE), str(BASE / "solver"), str(BASE / "tools")]
from select_panel import blind, build, digest, require
from infer import ORDER, pack, plan, prompt
from fetch_records import inputs


def read(name):
    return json.loads((BASE / name).read_bytes())


def article_cue(row):
    return row.get("available", False) and (
        "retracted publication" in (row.get("publication_type") or "").casefold()
        or row.get("title_marker") in {"retracted", "retraction", "withdrawal", "withdrawn"}
    )


def radar_cues(hits):
    return [e for e in hits if e["kind"] == "retraction"]


def view(queries, metadata, mounted, arm):
    for case in queries:
        msg = dict(key=case["key"])
        for side in "AB":
            uid = str(case[side])
            meta = metadata[uid]
            value = dict(
                available=meta["available"],
                publication_type=meta.get("publication_type"),
                opening_marker=meta.get("title_marker"),
            )
            if arm == "paired":
                value["screen"] = [
                    e["kind"] for e in mounted[uid]["examples"] if e["source"] == "retractions"
                ]
            msg[side] = value
        yield msg


def validated():
    keys = build()
    require(read("judge/answers.json") == keys, "different notice population")
    q, ids = inputs()
    require(q == blind(keys), "blind list differs")
    md = read("protocol/metadata.json")
    screens = read("protocol/screens.json")
    services = read("protocol/services.json")
    require(
        md["server"] == {"name": "biomcp", "version": "0.9.3"}
        and md["calls"] == len(ids)
        and "get" in md["tools"],
        "wrong service",
    )
    require(screens["catalog"] == read("protocol/design.json")["catalog"], "wrong catalog")
    src, res = md["records"], screens["records"]
    require(
        set(map(str, ids)) == set(src) == set(res) == set(services) == set(md["requested"]),
        "different IDs",
    )
    for uid in src:
        require(src[uid]["pmid"] == int(uid) and "pub" in md["requested"][uid], "no PMID retrieval")
        require(set(md["requested"][uid]) <= set(services[uid]), "unrecognized source")
        require(
            set(src[uid]) <= {"pmid", "available", "error", "title_marker", "doi", "publication_type"},
            "unexpected metadata disclosure",
        )
        r = res[uid]
        actual = sorted((e["kind"], e["id"]) for e in r["examples"] if e["source"] == "retractions")
        require(actual == sorted((e["kind"], e["id"]) for e in r["resolved"]), "MCP examples differ")
        if not src[uid].get("doi"):
            require(r["pmid"] == r["resolved"], "unexpected fallback")
    return keys["questions"], q, src, res


def measured(label, predicted, counts):
    counts[("true_" if label == predicted else "false_") + ("positive" if predicted else "negative")] += 1


def evidence(keys, src, res):
    comparisons = {k: Counter() for k in ("article", "pmid", "resolved", "union")}
    totals = Counter()
    for case in keys:
        for side in "AB":
            link = case[side]
            uid = str(link["original"])
            r = res[uid]
            meta = src[uid]
            p = article_cue(meta)
            label = link["positive"]
            totals["positive" if label else "control"] += 1
            totals["available"] += meta["available"]
            if meta.get("doi"):
                totals["doi_returned"] += 1
                totals["doi_agrees_with_pubmed"] += meta["doi"] in link["original_doi"]
            measured(label, p, comparisons["article"])
            measured(label, p or bool(radar_cues(r["resolved"])), comparisons["union"])
            for stage in ("pmid", "resolved"):
                hits = radar_cues(r[stage])
                ctr = comparisons[stage]
                measured(label, bool(hits), ctr)
                if label and hits:
                    if not link["notice_doi"] or not any(e.get("notice") for e in hits):
                        ctr["doi_unavailable"] += 1
                    elif any(e["notice"] in link["notice_doi"] for e in hits):
                        ctr["exact"] += 1
                    else:
                        ctr["other_notice"] += 1
            if not radar_cues(r["pmid"]) and radar_cues(r["resolved"]):
                totals["doi_gain_positive" if label else "doi_gain_control"] += 1
            if radar_cues(r["pmid"]) and not radar_cues(r["resolved"]):
                totals["doi_loss_positive" if label else "doi_loss_control"] += 1
    return dict(records=len(src), questions=len(keys), coverage=totals, confusion=comparisons)


def grade(keys, queries, src, res, arm, repeat, lines, bound):
    header, *records = [json.loads(line) for line in lines]
    require(
        header["arm"] == arm
        and header["repeat"] == repeat
        and header["plan"] == bound
        and header["load_ns"] > 0
        and len(records) == len(keys),
        "wrong trace",
    )
    ctr = Counter()
    witnesses = {}
    for key, msg, row in zip(keys, view(queries, src, res, arm), records):
        require(
            row["key"] == msg["key"] == key["key"]
            and row["packet"] == digest(pack(msg).encode())
            and row["prompt"] == digest(prompt(msg).encode()),
            "unexpected model input",
        )
        for field in ("input_tokens", "output_tokens", "wall_ns"):
            require(type(row[field]) is int and row[field] > 0, "invalid usage")
            ctr[field] += row[field]
        answer = row["answer"]
        ctr["questions"] += 1
        if not re.fullmatch(r"[PR-]{2}", answer):
            ctr["invalid"] += 1
            ctr["records"] += 2
            witnesses[row["key"]] = [answer, False, False]
            continue
        joint, exact = [], []
        for side, choice in zip("AB", answer):
            label = key[side]["positive"]
            uid = str(key[side]["original"])
            p = article_cue(src[uid])
            hits = radar_cues(res[uid]["resolved"]) if arm == "paired" else []
            supported = {"P": p, "R": bool(hits), "-": not p and not hits}[choice]
            matches = (choice != "-") == label
            measured(label, choice != "-", ctr)
            ctr["records"] += 1
            ctr["decision_correct"] += matches
            ctr["cue_followed"] += supported
            ctr["unfounded_marker"] += bool(choice != "-" and not supported)
            ctr["available_but_missed"] += bool(choice == "-" and (p or hits))
            exact_link = choice != "R" or any(e["notice"] in key[side]["notice_doi"] for e in hits)
            ctr["grounded_correct"] += bool(matches and supported)
            ctr["verified_correct"] += bool(matches and supported and exact_link)
            joint.append(matches and supported)
            exact.append(matches and supported and exact_link)
        ctr["both_grounded"] += all(joint)
        ctr["both_verified"] += all(exact)
        witnesses[row["key"]] = [answer, *exact]
    return header["run"], ctr, witnesses


def verify_model(keys, q, src, res, traces):
    proposal = plan(BASE / "solver")
    bound = digest(pack(proposal).encode())
    require(
        read("protocol/model-plan.json") == dict(plan=proposal, sha256=bound),
        "different model configuration",
    )
    runs = set()
    values, per_run = {}, {}
    for arm, rep in ORDER:
        name = f"{arm}-{rep}"
        rows = (traces / (name + ".jsonl")).read_bytes().splitlines()
        uid, counts, witness = grade(keys, q, src, res, arm, rep, rows, bound)
        require(uid not in runs, "duplicate trace")
        runs.add(uid)
        per_run[name] = counts
        values[arm, rep] = witness
    results = {}
    for arm in ("article", "paired"):
        merged = per_run[arm + "-0"] + per_run[arm + "-1"]
        first, second = values[arm, 0], values[arm, 1]
        merged["repeat_agreement"] = sum(first[k][0] == second[k][0] for k in first)
        merged["repeat_verified_both"] = sum(all(first[k][1:] + second[k][1:]) for k in first)
        results[arm] = merged
    changes = Counter()
    for rep in (0, 1):
        for k in values["article", rep]:
            before = values["article", rep][k][1:]
            after = values["paired", rep][k][1:]
            for a, b in zip(before, after):
                changes[("retained" if a else "gained") if b else ("lost" if a else "both_failed")] += 1
    return dict(
        usage_scope="Model inference only. Separate service and startup timings.",
        plan=bound,
        by_run=per_run,
        arms=results,
        paired_changes=changes,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--traces", type=Path)
    args = p.parse_args()
    keys, q, src, res = validated()
    for arm in ("article", "paired"):
        packets = "".join(pack(x) + "\n" for x in view(q, src, res, arm)).encode()
        path = BASE / "solver" / (arm + ".jsonl")
        if args.prepare:
            with path.open("xb") as f:
                f.write(packets)
        require(packets == path.read_bytes(), "blinded inputs differ")
    report = evidence(keys, src, res)
    if args.traces:
        report["model"] = verify_model(keys, q, src, res, args.traces)
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
