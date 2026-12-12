"""Check that an annotation update on public airway counts agrees with all ten native refits.

All gene sets and crosswalks in this exercise are synthetic controls. No biological inference.
Run from the repository root with the optional public validation dependencies installed.
"""

import argparse
import csv
import hashlib
import json
import os
import random
import subprocess
import sys
from collections import defaultdict
from io import StringIO
from pathlib import Path

import numpy as np
import public_check
import scipy
from scipy.stats import false_discovery_control, hypergeom

from biomount import policy
from biomount.projects import json_bytes

URL = "https://example.invalid/test/"
RECORD = "transcriptome/airway/record.json"


def read(path):
    return json.loads(path.read_bytes())


def prepare(airway, work):
    """Assign the 72 blocks using only sorted feature IDs, independently of model outcomes."""
    inputs = work / "counts"
    public_check.airway(airway, inputs)
    names = sorted(row["feature_id"] for row in public_check.rows(inputs / "input-counts.tsv"))
    assert len(names) == len(set(names)) == 63677
    ids = random.Random(24613).sample(names, 72 * 128)
    public_check.write(
        work / "map.tsv",
        ["accession", "gene_id", "assembly"],
        ((f"Q{90000 + i}", gene, "GRCh37") for i, gene in enumerate(ids)),
    )
    study = read(inputs / "study.json")
    study["files"] = {key: "counts/" + name for key, name in study["files"].items()}
    study["contrast"]["engine"] = "DESeq2"
    study["sensitivity"] = {"methods": ["DESeq2", "edgeR"], "leave_one_donor_out": True, "max_q": 0.05}
    study["gsea"] = {"permutations": 999, "seed": 17}
    study["selection"] = {"max_q": 0.05, "min_delta": 0}
    for tag in ("a", "b"):
        # Change four existing sets, drop four, and introduce four new ones.
        groups = range(64) if tag == "a" else [*range(60), *range(64, 68)]
        with (work / f"{tag}.tsv").open("w", encoding="utf-8") as out:
            for g in groups:
                block = g + 68 if tag == "b" and g < 4 else g
                term = f"R-HSA-{99000000 + g}"
                for i in range(block * 128, (block + 1) * 128):
                    out.write(f"Q{90000 + i}\t{term}\t{URL}{term}\tsynthetic-{term}\tTAS\tHomo sapiens\n")
        study["pathway_recipe"] = {
            "mode": "track",
            "releases": {"ensembl-map": "m", "reactome": tag},
            "evidence": {"reactome": ["TAS"]},
            "reactome_levels": "all",
        }
        (work / f"{tag}.json").write_bytes(json_bytes(study))
    project = {
        "format": "biomount.project.v1",
        "name": "airway-demo",
        "assembly": "GRCh37",
        "privacy": "offline",
        "sample_derived": [],
        "transcriptomes": ["airway"],
    }
    (work / "project.json").write_bytes(json_bytes(project))
    steps = [
        {"id": k, "depends": [{"record": RECORD, "field": "rna." + k}]}
        for k in ("differential", "sensitivity", "enrichment", "gsea")
    ]
    for key, idx in (("updated", 0), ("retained", 4), ("withdrawn", 60)):
        row = {"cell_type": "bulk", "pathway": f"R-HSA-{99000000 + idx}"}
        steps.append(
            {
                "id": key,
                "claims": [key + "-test"],
                "depends": [{"record": RECORD, "field": "rna.gsea", "row": row, "column": "p_value"}],
            }
        )
    (work / "steps.json").write_bytes(json_bytes({"format": "biomount.dependencies.v1", "steps": steps}))


def build(work, *, fresh):
    """Use separate data, cache and ledger directories. Do not expose Rscript during refresh."""
    root = work / ("fresh" if fresh else "selective")
    root.mkdir(mode=0o700)
    env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
    env.update(
        BIOMOUNT_MODE="offline",
        BIOMOUNT_DATA_DIR=str(root / "data"),
        BIOMOUNT_CACHE_DIR=str(root / "cache"),
        BIOMOUNT_EGRESS_LEDGER=str(root / "ledger"),
    )

    def cmd(label, *args):
        print(root.name, label, flush=True, file=sys.stderr)
        data = subprocess.check_output([sys.executable, "-m", "biomount", *args], env=env)
        (root / (label + ".json")).write_bytes(data)

    def install(name, tag, file):
        cmd("install-" + tag, "data", "install", name, "--input", work / file, "--release", tag,
            "--complete-release", "--source-url", URL + file)

    install("ensembl-map", "m", "map.tsv")
    tag, release = ("b", "recomputed") if fresh else ("a", "original")
    install("reactome", tag, tag + ".tsv")
    cmd(release, "data", "import-rna", "--input", work / (tag + ".json"), "--release", release,
        "--source-url", URL + "airway")
    if not fresh:
        env["PATH"] = str(root / "empty")
        cmd("register", "impact", "register", "--name", "airway", "--project", work / "project.json",
            "--dependencies", work / "steps.json")
        install("reactome", "b", "b.tsv")
        cmd("adopt", "data", "refresh-rna", "--from", release, "--release", "adopted", "--source-url", URL + "airway")
        cmd("verify", "impact", "verify", "--name", "airway")


def rows(tables, name):
    return csv.DictReader(StringIO(tables[name]), delimiter="\t", quoting=csv.QUOTE_NONE)


def members(root, tag):
    mapping = {r["accession"]: r["gene_id"] for r in public_check.rows(root / "map.tsv")}
    terms = defaultdict(set)
    for line in (root / f"{tag}.tsv").read_text().splitlines():
        acc, term, *_ = line.split("\t")
        terms[term].add(mapping[acc])
    assert len(terms) == 64 and all(len(group) == 128 for group in terms.values())
    return terms


def walks(weights, positions, return_members=False):
    """Construct the entire empirical running sum independently of Biomount's sparse walk."""
    n, m = len(weights), positions.shape[1]
    score = weights[positions]
    score = score / score.sum(axis=1)[:, None]
    increments = np.full((len(positions), n), -1 / (n - m), dtype=np.float64)
    np.put_along_axis(increments, positions, score, axis=1)
    path = increments.cumsum(axis=1)
    apex = np.abs(path).argmax(axis=1)
    es = path[np.arange(len(positions)), apex]
    if return_members:
        i = apex[0]
        directional = positions[0] <= i if es[0] > 0 else positions[0] > i
        return es[0], positions[0][directional]
    return es


def compute_null(weights, size):
    """Reproduce the exact pseudorandom draws while calculating all sums via NumPy."""
    n = len(weights)
    rng = random.Random(f"17/{n}/{size}")
    hits = [rng.sample(range(n), size) for _ in range(999)]
    data = np.array(hits)
    return np.concatenate([walks(weights, idx) for idx in np.array_split(data, 20)])


def verify_stats(tables, terms, nulls):
    winners = {"up": set(), "down": set()}
    scores = {}
    for r in rows(tables, "differential.tsv"):
        if r["status"] != "tested":
            continue
        k = r["gene_id"]
        assert k and k not in scores
        scores[k] = float(r["statistic"])
        if float(r["q_value"]) <= 0.05 and float(r["log2_fold_change"]) != 0:
            winners["up" if float(r["log2_fold_change"]) > 0 else "down"].add(k)
    labels = sorted(scores, key=lambda x: (-scores[x], x))
    position = {k: i for i, k in enumerate(labels)}
    assert len(labels) == 22369
    assert [(r["gene_id"], float(r["score"])) for r in rows(tables, "ranks.tsv")] == [(k, scores[k]) for k in labels]
    assert {r["pathway"]: set(r["member_ids"].split(";")) for r in rows(tables, "gene_sets.tsv")} == terms
    weights = np.abs([scores[k] for k in labels])
    result = {}
    for name, count in [("enrichment.tsv", 128), ("gsea.tsv", 64)]:
        errors = defaultdict(float)
        data = list(rows(tables, name))
        assert len(data) == count
        expected = []
        for r in data:
            assert r["status"] == "tested"
            hits = terms[r["pathway"]].intersection(scores)
            size = len(hits)
            assert len(labels) == int(r["universe_size"]) and size == int(r["in_background"])
            if name == "enrichment.tsv":
                chosen = winners[r["direction"]]
                k = len(chosen & hits)
                assert int(r["hits"]) == k and int(r["selected"]) == len(chosen)
                assert r["hit_ids"] == ";".join(sorted(chosen & hits))
                p = hypergeom.sf(k - 1, len(labels), size, len(chosen))
            else:
                observed = np.array([sorted(position[k] for k in hits)])
                es, lead = walks(weights, observed, True)
                assert r["direction"] == ("up" if es > 0 else "down")
                assert r["leading_edge"] == ";".join(labels[i] for i in lead)
                if size not in nulls:
                    nulls[size] = compute_null(weights, size)
                null = nulls[size]
                same = np.abs(null[np.sign(null) == np.sign(es)])
                assert len(same) == int(r["same_sign"]) and int(r["permutations"]) == len(null)
                nes = es / same.mean()
                errors["es"] = max(errors["es"], abs(es - float(r["es"])))
                errors["nes"] = max(errors["nes"], abs(nes - float(r["nes"])))
                p = (np.sum(same >= abs(es) - 1e-12) + 1) / (len(same) + 1)
            expected.append(p)
            errors["p_value"] = max(errors["p_value"], abs(float(r["p_value"]) - p))
        q = false_discovery_control(expected, method="bh")
        errors["q_value"] = max(abs(qi - float(r["q_value"])) for qi, r in zip(q, data))
        assert max(errors.values()) < 1e-10, errors
        result[name] = {
            "tested": count,
            "max_absolute_error": {k: float(v) for k, v in errors.items()},
        }
    return result


def keyed(tables, method):
    data = list(rows(tables, method + ".tsv"))
    result = {(r["pathway"], r["direction"] if method == "enrichment" else ""): r for r in data}
    assert len(result) == len(data)
    return result


def changes(before, after, old_sets, new_sets):
    """Derive the expected audit independently from the source membership and raw output tables."""
    old, new = [{(k, gene) for k, genes in sets.items() for gene in genes} for sets in (old_sets, new_sets)]
    expected = {(k, gene, "added" if (k, gene) in new else "removed") for k, gene in old ^ new}
    summary, stats = {}, {}
    for method in ("gsea", "enrichment"):
        left, right = keyed(before, method), keyed(after, method)
        common = left.keys() & right.keys()
        retained = [key for key in common if old_sets[key[0]] == new_sets[key[0]]]
        assert len(retained) == (56 if method == "gsea" else 112)
        for key in left.keys() | right.keys():
            a, b = left.get(key, {}), right.get(key, {})
            if a == b:
                continue
            if not a:
                status = "added"
            elif not b:
                status = "removed"
            elif a["p_value"] != b["p_value"]:
                assert key not in retained
                status = "raw_p"
            else:
                assert {k for k, v in a.items() if b[k] != v} == {"q_value"}
                status = "adjusted_q_only"
            stats[(method, *key)] = (status, *(r.get(f, "") for f in ("p_value", "q_value") for r in (a, b)))
        summary[method + ".tsv"] = {
            "total": len(left),
            "added": len(right.keys() - left.keys()),
            "removed": len(left.keys() - right.keys()),
            "common_modified_members": len(common) - len(retained),
            "unchanged_members": len(retained),
            "unchanged_members_same_p": len(retained),
            "unchanged_members_different_q": sum(left[k]["q_value"] != right[k]["q_value"] for k in retained),
        }
    return expected, stats, summary


def audit(event, tag, expected, stats, hashes):
    """Check both the change from the baseline and the change since the last event."""
    candidate = tag == "candidate"
    root = event / "workspace/snapshots/current/transcriptome/airway"
    rec = read(root / "record.json")
    assert rec["derivation"]["status"] == tag and rec["tables_sha256"].keys() == hashes.keys()
    diff = sorted(k for k, v in rec["tables_sha256"].items() if v != hashes[k])
    assert diff == (["summary.md"] if candidate else [])
    actions = {k: v["action"] for k, v in read(event / "plan.json")["steps"].items()}
    assert actions == {
        "differential": "reuse",
        "sensitivity": "reuse",
        "enrichment": "rerun",
        "gsea": "rerun",
        "updated": "rerun",
        "retained": "reuse",
        "withdrawn": "review",
    }, actions
    with (event / "claims.tsv").open() as f:
        decisions = {r["claim"]: r["action"] for r in csv.DictReader(f, delimiter="\t")}
    assert decisions == {"retained-test": "reuse", "updated-test": "reassess", "withdrawn-test": "review"}

    def report(name):
        with (event / "derivations/airway" / (name + ".diff.tsv")).open() as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    changed, recorded = report("membership"), report("statistics")
    for against in ("baseline", "previous"):
        compare = against == "baseline" or candidate
        actual = [(r["pathway"], r["gene_id"], r["change"]) for r in changed if r["comparison"] == against]
        assert len(actual) == len(set(actual)) and set(actual) == (expected if compare else set())
        seen = {}
        for r in recorded:
            if r["against"] != against:
                continue
            direction = (r["before_direction"] or r["after_direction"]) if r["method"] == "enrichment" else ""
            key = r["method"], r["pathway"], direction
            assert key not in seen
            seen[key] = tuple(r[k] for k in ("change", "before_p", "after_p", "before_q", "after_q"))
        assert seen == (stats if compare else {})
    factor = 2 if candidate else 1
    assert len(changed) == factor * len(expected) and len(recorded) == factor * len(stats)
    checked = {
        "checked_vs_baseline": {"members": len(expected), "statistics": len(stats)},
        "checked_vs_previous": {"members": len(changed) - len(expected), "statistics": len(recorded) - len(stats)},
        "claims": decisions,
    }
    return {"status": tag, "actions": actions, "different_views_from_adopted": diff, "audit": checked}


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def compare(work):
    files = work / "selective/data/rna-studies"
    adopted = files / "adopted/source.json"
    fresh = work / "fresh/data/rna-studies/recomputed/source.json"
    a, b = digest(adopted), digest(fresh)
    assert a == b, "selective and fresh study records differ"
    (init,) = read(files / "original/source.json")
    (final,) = read(adopted)
    before, after = init.pop("_tables"), final.pop("_tables")
    assert before.keys() == after.keys()
    for record, views in [(init, before), (final, after)]:
        assert record["tables_sha256"] == {k: hashlib.sha256(v.encode()).hexdigest() for k, v in views.items()}
    assert init["differential"] == final["differential"] and init["sensitivity"] == final["sensitivity"]
    fits = init["sensitivity"]["groups"]["bulk"]["fits"]
    assert len(fits) == 10 and len({r["inputs_sha256"] for r in fits}) == 10
    engines = {k: d["runtime"]["packages"] for k, d in init["sensitivity"]["designs"].items()}
    pinned = read(Path(__file__).with_name("airway-fits.json"))
    matches = [r["results_sha256"] for r in fits] == pinned["fit_sha256"]
    if all(engines[k][k] == pinned[k] for k in ("DESeq2", "edgeR")):
        assert matches, "different native bytes, check R and runtime libraries"
    shared = sorted(k for k in after if before[k] == after[k])
    assert set(shared) >= {"differential.tsv", "methods.tsv", "leave-one-out.tsv", "stability.tsv", "ranks.tsv"}
    old, new = members(work, "a"), members(work, "b")
    expected, stats, summary = changes(before, after, old, new)
    status = read(work / "selective/verify.json")
    assert status["pending"] == 0 and len(status["events"]) == 2
    events = [
        audit(Path(e["directory"]), tag, expected, stats, final["tables_sha256"])
        for e, tag in zip(status["events"], ["candidate", "accepted"])
    ]
    # The rank and differential tables are identical, so both versions share each matched null.
    nulls = {}
    checks = {"a": verify_stats(before, old, nulls), "b": verify_stats(after, new, nulls)}
    return {
        "scope": "Controlled synthetic labels on public GSE52778 expression. No biological interpretation.",
        "version": {"numpy": np.__version__, "scipy": scipy.__version__, "engines": engines},
        "matches_pinned_fits": matches,
        "assignment": "72 x 128 feature IDs, seed 24613. Use 64 groups per release.",
        "input_sha256": public_check.AIRWAY,
        "study": {"features": 63677, "donors": 4, "contrasts": 1, "paired": True},
        "fits": len(fits),
        "fit_results_sha256": [r["results_sha256"] for r in fits],
        "original_to_adopted": {"identical_views": shared, "changed_views": sorted(set(after) - set(shared))},
        "fresh_vs_adopted": {
            "all_source_bytes_equal": True,
            "bytes": adopted.stat().st_size,
            "fresh_sha256": b,
            "adopted_sha256": a,
            "view_count": len(after),
            "table_sha256": final["tables_sha256"],
        },
        "changes": summary,
        "registered_events": events,
        "reference": checks,
        "nulls": {"distinct_sizes": len(nulls), "draws_per_size": 999, "seed": 17},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--airway", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("the validation checks require normal Python assertion mode")
    root = args.work.resolve()
    if root.exists():
        parser.error("--work must be a new directory")
    root.mkdir(mode=0o700, parents=True)
    with policy.mount("offline"):
        prepare(args.airway, root)
        build(root, fresh=False)
        build(root, fresh=True)
        result = compare(root)
        (root / "results.json").write_bytes(json_bytes(result))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
