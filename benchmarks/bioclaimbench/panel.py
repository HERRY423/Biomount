"""Score an agent's blind file-based report. Never give the solver this module."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from .raw_sources import MONTHS, checksum, table

BLIND = Path(__file__).with_name("blind")
PINS = {
    "queries.vcf": "1381b04566dd8437a9956c320bbb20e1aa0ffc75e5ae0e3e68cb4114341ef27d",
    "2026-12.tsv": "b33990623e2c1808eaa7b1702235b1beef21ef84452cc7307b1c82e03a742a65",
    "names.tsv": "7d2075d3ad58d54da84a35c9f7b45b8224ae33af83ae6ffc821e2a542c3be31a",
    "2020-12.tsv": "ecd6b07cef8ca77e162ea621b2da76eeeb0bf3b3a2f81103df667c8647c56c20",
}
STATES = ["changed", "stable", "conflicted", "undetermined"]


def reference(root=BLIND):
    for name, pin in PINS.items():
        if checksum(root / name) != pin:
            raise ValueError("blind source digest mismatch")
    genes = {g["hgnc_id"]: (i, g) for i, g in enumerate(table(root / "names.tsv"), 2)}
    lookup = defaultdict(list)
    for stamp in MONTHS:
        for i, r in enumerate(table(root / (stamp+".tsv")), 2):
            key = (stamp, r["Assembly"], r["Chromosome"], r["PositionVCF"], "A"+r["#AlleleID"],
                   r["ReferenceAlleleVCF"], r["AlternateAlleleVCF"])
            lookup[key].append((i, r))
    answers = {}
    for line in (root / "queries.vcf").read_text().splitlines():
        if line.startswith("#"):
            continue
        chrom, pos, query, ref, alt = line.split("\t")[:5]
        hits = [lookup[s, "GRCh38", chrom, pos, query, ref, alt] for s in MONTHS]
        if query in answers or len(hits[1]) != 1 or len(hits[0]) > 1:
            raise ValueError("ambiguous benchmark query")
        current = hits[1][0][1]
        number, gene = genes[current["HGNC_ID"]]
        symbols = {gene["symbol"], *gene["alias_symbol"].split("|"), *gene["prev_symbol"].split("|")}
        for hit in hits:
            if hit:
                row = hit[0][1]
                if (row["GeneSymbol"] not in symbols or row["HGNC_ID"] != gene["hgnc_id"]
                        or row["VariationID"] != current["VariationID"]):
                    raise ValueError("identity mismatch")
        old, new = [h[0][1]["ClinicalSignificance"] if h else None for h in hits]
        state = ("undetermined" if old is None else "conflicted" if new.startswith("Conflicting ")
                 else "stable" if new == old else "changed")
        answers[query] = dict(id=query, symbol=gene["symbol"], status=state, old=old, new=new,
                              lines=[h[0][0] if h else None for h in hits]+[number])
    return answers


def score(answers, submissions):
    accepted, correct, calls = Counter(), Counter(), {}
    total = Counter(item["status"] for item in answers.values())
    for call in submissions:
        if not isinstance(call, dict) or set(call) != {"id","status","symbol","old","new","lines","discussion"}:
            raise ValueError("invalid report fields")
        q = call["id"]
        if (not isinstance(q, str) or q in calls or q not in answers or call["status"] not in STATES
                or not isinstance(call["symbol"], str)
                or any(call[k] is not None and not isinstance(call[k], str) for k in ("old", "new"))
                or not isinstance(call["discussion"], str) or not call["discussion"].strip()
                or not isinstance(call["lines"], list) or len(call["lines"]) != 3
                or any(v is not None and (type(v) is not int or v < 1) for v in call["lines"])):
            raise ValueError("duplicate, unknown or malformed response")
        calls[q] = call
        gold = answers[q]
        state = gold["status"]
        accepted[state] += call["status"] == state
        correct[state] += all(call[k] == v for k, v in gold.items())
    if calls.keys() != answers.keys():
        raise ValueError("one report per query required, explicitly abstain for missing evidence")
    def rate(n, d):
        return {"n": n, "denominator": d, "rate": n/d if d else None}
    n, passed = len(answers), sum(correct.values())
    return {"queries": n, "strata": dict(total), "status_accuracy": rate(sum(accepted.values()), n),
            "grounded_decisions": rate(passed, n), "unsupported_decisions": rate(n-passed, n),
            **{label: rate(correct[state], total[state]) for label, state in
               (("drift_recall","changed"), ("conflict_recall","conflicted"),
                ("undetermined_honesty","undetermined"), ("stable_recall","stable"))},
            "discussion_scored": False}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--reports", type=Path)
    mode.add_argument("--control", choices=("reference", "stale", "always-unknown"))
    args = p.parse_args()
    truth = reference()
    if args.control:
        reports = []
        for r in truth.values():
            item = dict(r, discussion="Deterministic harness control.")
            if args.control == "stale":
                item.update(status="stable", new=r["old"])
            if args.control == "always-unknown":
                item.update(status="undetermined", old=None, new=None, lines=[None]*3)
            reports.append(item)
    else:
        from biomount.claims import _decode
        reports = [_decode(line) for line in args.reports.read_bytes().splitlines()]
    print(json.dumps({"control": args.control, **score(truth, reports)}, indent=2))


if __name__ == "__main__":
    main()
