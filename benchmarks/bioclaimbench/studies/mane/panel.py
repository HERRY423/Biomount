"""Reconstruct MANE accession contrasts. Only the versioned source accessions enter the projection."""

from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re

from ... import compact_trial, kernel_control, method_cases

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design.json").read_bytes())
ARMS = {"raw": "raw", "compact": "assisted", "bound": "assisted", "source": "raw"}


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def project(root):
    """Verify two archived MANE summaries and join unique, nonempty HGNC identifiers."""
    tables = []
    for item in DESIGN["archives"].values():
        path = root / item["url"].split("/")[-1]
        check(sha256(path.read_bytes()).hexdigest() == item["sha256"], "unexpected MANE release")
        table = {}
        with gzip.open(path, "rt", encoding="utf-8") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                gene = row["HGNC_ID"]
                if not gene or row["MANE_status"] != "MANE Select":
                    continue
                check(gene not in table, "ambiguous HGNC ID")
                table[gene] = row["RefSeq_nuc"], row["Ensembl_nuc"]
        tables.append(table)
    old, new = tables
    check((len(old), len(new)) == (19024, 19311), "incomplete MANE summaries")
    return "".join("\t".join((g, *old[g], *new[g])) + "\n" for g in sorted(old.keys() & new.keys())).encode()


def shared(data):
    previous = json.loads((HERE.parents[1] / "challenge_sources.json").read_bytes())
    exclude = {g for g, *_ in (*method_cases.MANE, *previous["stable"], *previous["changed"])}
    rows = {}
    for line in data.decode("ascii").splitlines():
        gene, ref_old, enst_old, ref, enst = line.split("\t")
        check(gene not in rows and re.fullmatch(r"HGNC:[1-9]\d*", gene), "invalid or duplicate gene")
        for r, e in ((ref_old, enst_old), (ref, enst)):
            check(re.fullmatch(r"N[MR]_\d+\.[1-9]\d*", r) and re.fullmatch(r"ENST\d+\.[1-9]\d*", e),
                  "invalid transcript")
        rows[gene] = (ref_old, enst_old, ref, enst)
    check(len(rows) == 19018 and len(exclude) == 53 and exclude <= rows.keys(), "unexpected prior overlap")
    return {g: row for g, row in rows.items() if g not in exclude}


def rank(*parts):
    return sha256("|".join([DESIGN["salt"], *parts]).encode()).hexdigest()


def build(data):
    table = shared(data)
    changed = [g for g, (_, old, _, now) in table.items() if old != now]
    stable = sorted(table.keys() - set(changed), key=lambda g: rank("context", g))
    check(len(changed) == 27, "wrong held-out cohort")
    cases, labels = [], Counter()
    # Spread the four prior same-stem queries over all four aliases, and rotate within each gene.
    changed.sort(key=lambda g: (table[g][1].split(".")[0] != table[g][3].split(".")[0], rank("group", g)))
    for i, gene in enumerate(changed):
        _, old, ref, now = table[gene]
        stem = now.split(".")[0]
        prior = "version_mismatch" if old.split(".")[0] == stem else "different_transcript"
        for j, (query, verdict) in enumerate(((now, "current"), (stem, "unversioned"), (old, prior))):
            key = rank("question", gene, query)[:16]
            rows = []
            for g in (gene, stable.pop(), stable.pop(), stable.pop()):
                _, _, r, e = table[g]
                rows.append(dict(row=rank("row", key, g)[:16], hgnc=g, refseq=r, ensembl=e))
            target = rows.pop(0)
            witness = target["row"]
            rows.sort(key=lambda row: rank("order", row["row"]))
            rows.insert((i + j) % 4, target)
            task = dict(id=key, family="mane", instruction=method_cases.INSTRUCTION + method_cases.RULES["mane"],
                        query=dict(hgnc=gene, transcript=query), rows=rows)
            gold = dict(id=key, verdict=verdict, witness=[witness], value=int(ref.split(".")[1]), group=gene)
            labels[verdict] += 1
            cases.append((task, gold))
    check(labels == dict(current=27, unversioned=27, version_mismatch=4, different_transcript=23),
          "different prior accession mix")
    check(len({t["id"] for t, _ in cases}) == 81, "duplicate question")
    return sorted(cases, key=lambda item: item[0]["id"])


def view(task, name):
    """Select by HGNC only, never use the answer key. Preserve all four row handles and order."""
    if name not in ARMS or task["family"] != "mane" or "kernel" in task:
        raise ValueError("expected an unmodified transcript query")
    gene = task["query"]["hgnc"]
    targets = [row for row in task["rows"] if row["hgnc"] == gene]
    check(len(targets) == 1 and len({r["row"] for r in task["rows"]}) == len(task["rows"]),
          "missing or ambiguous row")
    if name == "raw":
        return task
    target, = targets
    rows = [r if r is target else {"row": r["row"]} for r in task["rows"]]
    if name == "source":
        return dict(task, rows=rows)
    result, = compact_trial.project([task])
    check(result["kernel"]["gene_row"] == target["row"], "observation belongs to another row")
    return result if name == "compact" else dict(result, rows=rows)


def baseline(data):
    """Replay the same deterministic reference on all eligible pairs, including unchanged genes."""
    counts = Counter()
    for g, (_, old, ref, new) in shared(data).items():
        row = dict(row="source", hgnc=g, refseq=ref, ensembl=new)
        stem = new.split(".")[0]
        prior = "current" if old == new else ("version_mismatch" if old.startswith(stem + ".")
                                              else "different_transcript")
        for value, expected in {new: "current", stem: "unversioned", old: prior}.items():
            task = dict(id="probe", family="mane", query=dict(hgnc=g, transcript=value), rows=[row])
            answer = kernel_control.decide(task)
            check(answer == dict(id="probe", verdict=expected, witness=["source"], value=int(ref.split(".")[1])),
                  "deterministic cross-check disagrees")
            counts[expected] += 1
    return dict(counts)
