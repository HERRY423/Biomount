"""Transfer cases for the eight public method rubrics. Keep the trial seed off the solver host.

Interventions and exact arithmetic supply the key. No Biomount module or solver
is imported to compute it. These are controlled questions, not independent human labels.
"""

import csv
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import json
import random
import re

from . import method_cases as public

POOL_PIN = "7ec4e6ee3381852ece50ef59bb70c8e66e95bf78f830e03f0ddf0e982adb6953"


def reuse(training, tasks):
    """A memory baseline. Remove opaque IDs, sort rows, transfer the last seen answer by row position."""
    def shape(task):
        def mask(x):
            return re.sub('"[0-9a-f]{16}"', '"?"', json.dumps(x, sort_keys=True))
        rows = sorted((mask(r), r["row"]) for r in task["rows"])
        return (task["family"], mask(task["query"]), tuple(x[0] for x in rows)), [x[1] for x in rows]

    known = {}
    for task, gold in training:
        key, ids = shape(task)
        known[key] = gold["verdict"], gold["value"], [ids.index(r) for r in gold["witness"]]
    for task in tasks:
        key, ids = shape(task)
        verdict, n, selected = known.get(key, ("abstain", 0, []))
        yield dict(id=task["id"], verdict=verdict, value=n, witness=[ids[i] for i in selected])


def cases(seed):
    rng = random.Random(seed)
    raw = Path(__file__).with_name("challenge_sources.json")
    data = raw.read_bytes()
    if sha256(data).hexdigest() != POOL_PIN:
        raise ValueError("source pool digest mismatch")
    pool = json.loads(data)
    items = []

    def token():
        return "%016x" % rng.getrandbits(64)

    def add(family, group, query, rows, use, verdict, value):
        observations = [dict(r, row=token()) for r in rows]
        refs = sorted(observations[i]["row"] for i in use)
        rng.shuffle(observations)
        task = dict(id=token(), family=family, instruction=public.INSTRUCTION + public.RULES[family],
                    query=query, rows=observations)
        items.append((task, dict(id=task["id"], group=family+"/"+group, verdict=verdict, value=value, witness=refs)))

    if sha256(public.DE.read_bytes()).hexdigest() != public.DE_PIN:
        raise ValueError("DESeq2 source digest mismatch")
    with public.DE.open(encoding="utf8", newline="") as stream:
        source = [r for r in csv.DictReader(stream, delimiter="\t") if r["pvalue"] == r["padj"] == "NA"]
    # Reuse the same evidence within a group. Only the requested target changes.
    for k, contrasts in enumerate((
        [({}, "raw_and_adjusted_missing"), (dict(cook_outlier="TRUE"), "cook_outlier_reported"),
         (dict(baseMean="0"), "zero_mean")],
        [({}, "adjusted_missing_unexplained"), (dict(independent_filter="TRUE"), "independent_filter_reported"),
         (dict(cook_outlier="TRUE"), "inconsistent")],
    )):
        rows = []
        for original, (edit, _) in zip(rng.sample(source, 3), contrasts):
            row = {key: original[key] for key in ("gene_id", "baseMean", "pvalue", "padj")}
            if k:
                row["pvalue"] = f"0.{rng.randrange(100, 999)}"
            rows.append(dict(row, **edit))
        for i, (_, verdict) in enumerate(contrasts):
            add("missing", str(k), {"gene": rows[i]["gene_id"]}, rows, [i], verdict, k)

    # Exact decimal inputs and a direct suffix minimum for the oracle. One
    # contrast substitutes a test ID while keeping inventory length fixed.
    for group in ("ties", "untied"):
        n = rng.randrange(4, 7)
        ids = [token() for _ in range(n)]
        p = sorted(Decimal(v) / 100000 for v in rng.sample(range(100, 81000), n))
        if group == "ties":
            p[0] = p[1]
        adjusted = [min(p[j] * n / (j+1) for j in range(i, n)) for i in range(n)]
        for label in ("consistent", "inconsistent", "family_mismatch"):
            inventory, q = ids.copy(), adjusted.copy()
            if label == "inconsistent":
                q[rng.randrange(n)] += Decimal("0.002")
            if label == "family_mismatch":
                inventory[rng.randrange(n)] = token()
            rng.shuffle(inventory)
            rows = [dict(test=t, pvalue=str(a), padj=format(v, ".7g")) for t, a, v in zip(ids, p, q)]
            add("adjustment", group, dict(inventory=inventory), rows, range(n), label, n)

    donors = [token() for _ in range(9)]
    for group, layout, model, label in (
        ("units", ("012", "345"), "independent", "passed"),
        ("units", ("012", "344"), "independent", "pseudoreplication"),
        ("units", ("000", "345"), "independent", "insufficient_independent_units"),
        ("overlap", ("012", "234"), "pseudobulk", "unmodeled_pairing"),
        ("overlap", ("012", "234"), "donor_blocked", "passed"),
        ("overlap", ("012", "345"), "donor_blocked", "aliased_condition_and_donor"),
        ("links", ("012", "234", "156"), "donor_blocked", "passed"),
        ("links", ("012", "123", "456"), "donor_blocked", "aliased_condition_and_donor"),
    ):
        # Both three-arm graphs have nine rows and seven donors.
        rows = [dict(donor=donors[int(i)], condition=arm) for arm, part in zip("ABC", layout) for i in part]
        add("replication", group, dict(model=model), rows, range(len(rows)), label, len(set("".join(layout))))

    size, start = rng.randrange(8, 19), rng.randrange(300, 30000)
    for group, second, change, outcome in (
        ("identity", ("AA", "A"), "", "equivalent"), ("identity", ("AAA", "A"), "", "distinct"),
        ("identity", ("AAA", "AA"), "", "equivalent"), ("scope", ("AAA", "AA"), "build", "build_mismatch"),
        ("scope", ("AAA", "AA"), "flank", "unverified"), ("scope", ("TAA", "TA"), "", "unverified"),
    ):
        window = dict(start=start, bases="GC" + "A"*size + ("" if change == "flank" else "TG"))
        rows = [dict(assembly="GRCh37", pos=start+3, ref="AAA", alt="AA"),
                dict(assembly="GRCh38" if change == "build" else "GRCh37",
                     pos=start+rng.randrange(4, size+1), ref=second[0], alt=second[1])]
        add("allele", group, dict(chrom="2", window=window), rows, [0, 1], outcome,
            size if group == "identity" else 0)

    selected = rng.sample(pool["changed"], 2) + rng.sample(pool["stable"], 2)
    current = [dict(hgnc=g, refseq=r, ensembl=e) for g, _, r, _, e in selected]
    for i in range(2):
        gene, old, ref, previous, ens = selected[i]
        controls = [(ens, "current"), (previous, "version_mismatch"),
                    (old, "different_transcript") if i else (ref.split(".")[0], "unversioned")]
        for t, verdict in controls:
            add("mane", str(i), dict(hgnc=gene, transcript=t), current, [i], verdict, int(ref.split(".")[1]))

    # Use the same five records across contrasting documents. A reinstatement
    # and a retraction refer to one work. Keep a notice DOI distinct from its source.
    chosen = pool["mixed"] + [rng.choice(pool[k]) for k in ("retraction", "correction", "reinstatement")]
    rows = [dict(record=k, original=d, pmid=p, notice=u, nature=v) for k, d, p, u, v in chosen]
    mixed, single, correction, restored = [r["pmid"] for r in rows[1:]]
    for group, text, refs, label in (
        ("fields", f"@article{{{single}, pmid={{{mixed}}}}}", [0, 1], "notice_history"),
        ("fields", f"@article{{{mixed}, doi={{{rows[0]['notice']}}}}}", [], "no_match"),
        ("fields", f"@comment{{PMID: {mixed}}}\n@article{{y, pmid={{{single}}}}}", [2], "retraction"),
        ("roles", f"See PMID: {correction}.", [3], "other_notice"),
        ("roles", f"See PMID: {restored}.", [4], "reinstatement"),
        ("roles", f"PMID: {mixed} and DOI: {rows[0]['original']}.", [0, 1], "notice_history"),
    ):
        add("citation", group, dict(document=text, format="bib" if group == "fields" else "qmd"),
            rows, refs, label, len(refs))

    for group, pattern in (("join", [(1, -1), (1, 1), (0, 0)]), ("missing", [(-1, -1), (0, 1), (-1, 0)])):
        entity, other = token(), token()
        contexts = [token() for _ in pattern]
        rows = []
        for ctx, pair in zip(contexts, pattern):
            for channel, delta in zip(["RNA", "protein"], pair):
                cutoff = rng.randint(6, 28)
                value = None
                if delta:
                    value = cutoff + rng.randint(0, 4) if delta > 0 else cutoff - rng.randint(1, 4)
                rows.append(dict(entity=entity, context=ctx, source=channel, minimum=cutoff, measurement=value))
        rows.append(dict(entity=other, context=contexts[0], source="RNA", minimum=2, measurement=3))
        for i, pair in enumerate(pattern):
            verdict = {(1, -1): "conflicted", (1, 1): "supported", (0, 0): "undetermined",
                       (-1, -1): "falsified", (0, 1): "supported", (-1, 0): "falsified"}[pair]
            add("synthesis", group, dict(entity=entity, context=contexts[i]), rows,
                [2*i+j for j, x in enumerate(pair) if x], verdict, pair.count(1))

    for group, points in (("lower", [(16, -4), (17, -2), (184, -1)]),
                          ("upper", [(643, 0), (644, 1), (None, 0)])):
        feature = f"T.{rng.randint(5, 35)}"
        rows = [dict(feature=feature, alt=alt, consequence="missense_variant",
                     revel=None if x is None else f"0.{x:03d}") for alt, (x, _) in zip("ACT", points)]
        rows.append(dict(feature="T.2", alt="A", consequence="missense_variant", revel=".999"))
        for j, (x, pts) in enumerate(points):
            label = "unavailable" if x is None else "negative" if pts < 0 else "neutral" if pts == 0 else "positive"
            add("calibration", group, dict(feature=feature, alt=rows[j]["alt"]), rows,
                [] if x is None else [j], label, pts)
    rng.shuffle(items)
    return items
