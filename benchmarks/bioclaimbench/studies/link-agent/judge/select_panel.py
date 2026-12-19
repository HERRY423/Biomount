"""Build a fixed, de-duplicated test panel without reading a scanner prediction or model output."""

from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PLAN = "1897f2693a70bb21517074c75a950a89c94a39907b97006dc8577ecae055aefc"
EARLIER = BASE.parent / "judge/benchmarks/bioclaimbench"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load(path):
    with gzip.open(path) as f:
        raw = f.read(1 << 20)
        require(not f.read(1), "oversize panel")
    data = json.loads(raw)
    return data["queries"], {int(k): v for k, v in data["records"].items()}, digest(raw)


def pairs(queries, records, group):
    positive = group == "positive"
    query, forward, reverse = (
        ("Retraction Notice", "Retraction of", "Retraction in")
        if positive
        else ("Published Erratum", "Erratum for", "Erratum in")
    )
    item = queries[query]
    require(item["term"] == f'"{query}"[pt] AND 2026/09/01:2026/09/30[EDAT]', "different population")
    linked = set()
    for notice in item["ids"]:
        for kind, original in records[notice]["links"]:
            if kind != forward or not original or notice == original:
                continue
            rec = records[original]
            if [reverse, notice] not in rec["links"]:
                continue
            if not positive and any(
                "retract" in label.lower() for label in rec["pt"] + [k for k, _ in rec["links"]]
            ):
                continue
            linked.add((notice, original))
    return linked


def rank(group, n, u):
    return digest(f"link-agent-160-v1|{group}|{n}|{u}".encode())


def build(earlier=EARLIER):
    require(digest((BASE / "protocol/design.json").read_bytes()) == PLAN, "different protocol")
    q, rs, sha = load(HERE / "pubmed-2026-09.json.gz")
    used, previous = set(), {}
    for month in ("02", "03", "05", "07", "10", "11"):
        _, records, previous[month] = load(earlier / f"pubmed-2026-{month}.json.gz")
        used.update(records)
    historical = set(used)
    groups = ("positive", "control")
    candidates = {g: pairs(q, rs, g) for g in groups}
    conflict = set.intersection(*({u for _, u in v} for v in candidates.values()))
    attrition, selected = {}, {}
    for g in groups:
        counts = Counter(reciprocal_eligible=len(candidates[g]))
        chosen = []
        for n, u in sorted(candidates[g], key=lambda pair: rank(g, *pair)):
            if u in conflict:
                counts["mixed_group"] += 1
            elif historical.intersection((n, u)):
                counts["earlier_record"] += 1
            elif used.intersection((n, u)):
                counts["previously_selected"] += 1
            elif len(chosen) < 80:
                used.update((n, u))
                chosen.append(
                    dict(
                        notice=n,
                        original=u,
                        positive=(g == "positive"),
                        notice_doi=rs[n]["doi"],
                        original_doi=rs[u]["doi"],
                    )
                )
            else:
                counts["unselected"] += 1
        require(len(chosen) == 80, "insufficient eligible works")
        attrition[g], selected[g] = dict(counts, selected=len(chosen)), iter(chosen)
    questions = []
    for mask in ("00", "01", "10", "11"):
        for _ in range(20):
            a, b = [next(selected["positive" if bit == "1" else "control"]) for bit in mask]
            key = rank("order", a["original"], b["original"])
            questions.append(dict(key=key[:16], order=key, A=a, B=b))
    questions.sort(key=lambda r: r.pop("order"))
    require(len({v["key"] for v in questions}) == 80, "collision")
    require(len(used - historical) == 320, "case identifier leaked")
    return dict(
        protocol=PLAN,
        panel=sha,
        prior=previous,
        excluded_prior_ids=len(historical),
        n_records=len(rs),
        selection=attrition,
        questions=questions,
    )


def blind(data):
    return [{"key": q["key"], **{side: q[side]["original"] for side in "AB"}} for q in data["questions"]]


if __name__ == "__main__":
    result = build()
    require(json.loads((HERE / "answers.json").read_bytes()) == result, "panel changed")
    require(
        json.loads((BASE / "protocol/pmids.json").read_bytes()) == blind(result),
        "retrieval identifiers changed",
    )
    print(
        json.dumps(
            dict(records=result["n_records"], cases=len(result["questions"]), counts=result["selection"])
        )
    )
