"""Reproducible offline numerical checks. Local inputs only. No biological inference from the subsets."""

import argparse
import csv
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

import public_check
from biomount.local import rna
from biomount.projects import json_bytes

SMALL = "f66811fa513a01a91dae01bad308e96ed5238277246b911d8e1cd5f4425c3ed9"
PANEL = "b74e0f904a11e022d26065510fe526841467e7e9b8a6c40575f827a326ed4c83"


def _write(work, matrix, labels, features, barcodes, version):
    import anndata as ad
    work.mkdir(mode=0o700)
    obs = pd.DataFrame(labels, index=pd.Index(barcodes, dtype=str))
    var = pd.DataFrame(index=pd.Index(features, dtype=str))
    ad.AnnData(obs=obs, var=var, layers={"counts": matrix}).write_h5ad(work / "counts.h5ad")
    # The fixtures provide symbols, not an audited assembly. This technical namespace is never used for mapping.
    spec = {"format": rna.FORMAT, "id": "technical", "assay": "single-cell",
            "reference": {"assembly": "GRCh37", "name": "symbol-only test namespace", "release": "unverified"},
            "pipeline_version": "count concordance only", "study_identity": {"namespace": "GSE96583-subset", "accession": version},
            "cell_vocabulary": {"name": "provided labels", "release": version}, "files": {"h5ad": "counts.h5ad"},
            "contrast": {"numerator": "stim", "denominator": "ctrl", "paired": True, "min_total": 10}}
    return spec, obs


def _small(path, work):
    data = public_check.read(path, SMALL, "example_sce")
    layer = data.assays.data.listData["counts"]
    raw = sparse.csc_matrix((layer.x, layer.i, layer.p), shape=tuple(layer.Dim)).T.tocsc()
    features, barcodes = layer.Dimnames
    meta = data.colData.listData
    ids = meta["sample_id"].astype(str)
    donors = [s[4:] for s in ids]
    labels = dict(cell_type=meta["cluster_id"], condition=meta["group_id"], sample_id=ids, donor_id=donors)
    spec, _ = _write(work, raw, labels, features, barcodes, SMALL)
    result = rna.project(spec, work)
    assert result["qc"]["donors"] == 2 and result["differential"]["tested"] == 0
    assert all(g["status"] == "insufficient_donors" for g in result["differential"]["groups"].values())
    return {"sha256": SMALL, "dimensions": list(raw.shape), "donors": 2, "types": 5, "storage": "CSC",
            "min_donors": 3, "tested": 0, "status": "insufficient_donors"}


def _rows(data, name):
    return list(csv.DictReader(data[name + ".tsv"].splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE))


def _estimate(delta):
    n = delta.shape[0]
    observed = delta.mean(axis=0)
    null = np.asarray(list(product((-1, 1), repeat=n))) @ delta / n
    p = np.mean(np.abs(null) >= np.abs(observed) - 1e-10, axis=0)
    return observed, stats.sem(delta, axis=0), p


def _check(rows, expected, effect, q):
    error = {}
    for key, values in zip((effect, "se", "p_value", "q_value"), (*expected, q)):
        actual = np.asarray([float(r[key]) for r in rows])
        np.testing.assert_allclose(actual, values, atol=1e-10, rtol=0)
        error[key] = float(np.max(np.abs(actual - values)))
    return error


def _panel(path, work):
    if hashlib.sha256(path.read_bytes()).hexdigest() != PANEL:
        raise ValueError("expected the pinned 8-donor count panel")
    with np.load(path, allow_pickle=False) as data:
        raw = sparse.csr_matrix((data["csr_data"].astype(np.int64), data["csr_indices"], data["csr_indptr"]),
                                shape=tuple(data["shape"]))
        labels = {k: data[k] for k in ("sample_id", "donor_id", "condition", "cell_type")}
        labels["batch"] = data["batch_id"]
        features = data["gene_names"]
        spec, obs = _write(work, raw, labels, features, data["cell_id"], PANEL)
    assert raw.has_canonical_format and raw.shape == (2800, 1100)
    assert obs["donor_id"].nunique() == 8 and obs["sample_id"].nunique() == 16
    assert np.all(obs["batch"] == "batch2_" + obs["condition"])
    spec["qc"] = {"min_cells": 10}
    pairs = {"b-vs-cd4": ("B_cell", "CD4_T"), "nk-vs-cd8": ("NK", "CD8_T")}
    spec["interactions"] = {"pairs": [dict(id=k, left=v[0], right=v[1]) for k, v in pairs.items()]}
    # Preserve the alias between batch and condition in the actual study. Do not infer treatment effects.
    spec["object"] = {"batch": "batch"}
    blocked = rna.project(spec, work)
    assert blocked["differential"]["tested"] == blocked["interactions"]["tested"] == 0
    assert all(g["status"] == "confounded_design" for g in blocked["interactions"]["groups"].values())
    # Numerical positive control with paired technical labels. Reverse half the donors to break
    # the original group contrast. The count matrix, donor IDs, coverage and cell labels stay intact.
    donors = sorted(obs["donor_id"].unique())
    mask = obs["donor_id"].isin(donors[::2])
    obs["technical"] = obs["condition"].copy()
    obs.loc[mask, "technical"] = obs.loc[mask, "condition"].map({"stim": "ctrl", "ctrl": "stim"})
    import anndata as ad
    ad.AnnData(obs=obs, var=pd.DataFrame(index=features), layers={"counts": raw}).write_h5ad(work / "technical.h5ad")
    spec["files"]["h5ad"] = "technical.h5ad"
    spec["object"] = {"condition": "technical"}
    result = rna.project(spec, work)
    tables = result.pop("_tables")
    ids = dict(zip(features, range(len(features))))
    libraries = _rows(tables, "libraries")
    counts = sorted(_rows(tables, "counts"), key=lambda r: ids[r["feature_id"]])
    sums, by_type, errors = {}, {}, {}
    for lib in libraries:
        cell, donor, arm = (lib[k] for k in ("cell_type", "donor_id", "condition"))
        selected = (obs.cell_type == cell) & (obs.donor_id == donor) & (obs.technical == arm)
        value = raw[selected.values].sum(axis=0).A1
        np.testing.assert_array_equal(value, [int(r[lib["library_id"]]) for r in counts])
        if selected.sum() >= 10:
            sums[cell, donor, arm] = value
    diff = _rows(tables, "differential")
    usable = {t: {d for d in donors if all((t, d, a) in sums for a in ("ctrl", "stim"))} for t in sorted(obs.cell_type.unique())}

    def delta(t, use):
        a, b = (np.vstack([sums[t, d, arm] for d in sorted(use)]) for arm in ("stim", "ctrl"))
        return np.log2(1 + a * 1e6 / a.sum(axis=1)[:, None]) - np.log2(1 + b * 1e6 / b.sum(axis=1)[:, None]), (a+b).sum(axis=0) >= 10

    def tested(rows, keep):
        rows = sorted(rows, key=lambda r: ids[r["feature_id"]])
        assert [r["status"] == "tested" for r in rows] == list(keep)
        return [r for r in rows if r["status"] == "tested"]

    for cell, use in usable.items():
        changes, keep = delta(cell, use)
        rows = tested([r for r in diff if r["cell_type"] == cell], keep)
        values = _estimate(changes[:, keep])
        errors[cell] = _check(rows, values, "delta_log2_cpm", stats.false_discovery_control(values[2]))
        by_type[cell] = dict(donors=len(use), tested=len(rows))
    comparisons, all_rows, estimates = {}, [], []
    for key, (left, right) in pairs.items():
        use = usable[left] & usable[right]
        a, first = delta(left, use)
        b, second = delta(right, use)
        keep = first & second
        rows = tested([r for r in _rows(tables, "interactions") if r["comparison"] == key], keep)
        all_rows.extend(rows)
        estimates.append(_estimate((a-b)[:, keep]))
        comparisons[key] = dict(donors=len(use), tested=len(rows))
    values = [np.concatenate(v) for v in zip(*estimates)]
    errors["joint_interaction"] = _check(all_rows, values, "delta_delta_log2_cpm", stats.false_discovery_control(values[2]))
    return {"sha256": PANEL, "dimensions": list(raw.shape), "nonzero": raw.nnz, "storage": "CSR", "donors": len(donors),
            "samples": 16, "libraries": len(libraries), "verified_counts": len(libraries) * len(counts),
            "original_design": "condition and supplied batch coincide, no tests",
            "control": "technical paired labels with half the donors reversed, no biological interpretation",
            "min_cells": 10, "within_types": by_type, "interactions": comparisons, "max_abs_error": errors}


def _threshold(result, spec, work):
    """Re-evaluate a second reporting cutoff without refitting a single primary or omitted model."""
    from collections import Counter
    from unittest.mock import patch
    from biomount import policy, rna_stats
    from biomount.config import CONFIG
    from biomount.local import load, projections
    url = "https://bioconductor.org/packages/airway/"
    tables = {name: (work / name).read_text() for name in result["tables_sha256"]}
    with policy.mount("offline"), patch.object(CONFIG, "data_dir", work / "registry"):
        projections.save(rna.DATASET, [{**result, "_tables": tables}], "base", url)
        params = {**spec, "sensitivity": {**spec["sensitivity"], "max_q": 0.01}}
        changed = work / "threshold.json"
        changed.write_bytes(json_bytes(params))
        with patch.object(rna_stats, "differential", side_effect=AssertionError("a threshold change refitted an RNA model")):
            counts = rna.install([changed], "threshold", url, reuse="base")["reuse"]
        assert counts["reused_groups"] == {"differential": 1}
        assert counts["reused_sensitivity_fits"] == {"edgeR": 5, "DESeq2": 4}
        view, revised = projections.lookup(load(rna.DATASET, "threshold"), "airway", "RNA")
        assert result["sensitivity"]["groups"]["bulk"]["fits"] == view["sensitivity"]["groups"]["bulk"]["fits"]
    hits = Counter()
    for name in ("methods.tsv", "leave-one-out.tsv"):
        for row in public_check.rows(work / name):
            if row["q_value"]:
                hits[row["feature_id"]] += float(row["q_value"]) <= 0.01
    for row in _rows(revised, "stability"):
        assert int(row["passes"]) == hits[row["feature_id"]]
    return {**counts, "checked_rows": result["expression"]["features"], "alternative_max_q": 0.01,
            "all_ten_pass": sum(v == 10 for v in hits.values())}


def _airway(path, work, check_reuse=False):
    public_check.airway(path, work)
    spec = json.loads((work / "study.json").read_bytes())
    spec["contrast"]["engine"] = "DESeq2"
    spec["sensitivity"] = {"methods": ["DESeq2", "edgeR"], "leave_one_donor_out": True, "max_q": 0.05}
    result = public_check.project(work, spec)
    group = result["sensitivity"]["groups"]["bulk"]
    reference = json.loads(Path(__file__).with_name("airway-fits.json").read_bytes())
    hashes = [f["results_sha256"] for f in group["fits"]]
    same_runtime = all(result["sensitivity"]["designs"][m]["runtime"]["packages"][m] == reference[m]
                       for m in ("DESeq2", "edgeR"))
    if same_runtime:
        assert hashes == reference["fit_sha256"], "different native bytes, check R and runtime libraries"
    reuse = {"threshold_check": _threshold(result, spec, work)} if check_reuse else {}
    return {**{k: v for k, v in group.items() if k != "fits"}, "fit_sha256": hashes, **reuse,
            "matches_pinned_fits": hashes == reference["fit_sha256"], "same_engine_versions": same_runtime,
            "engines": {m: design["runtime"]["packages"] for m, design in result["sensitivity"]["designs"].items()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--small", type=Path, required=True)
    parser.add_argument("--airway", type=Path)
    parser.add_argument("--check-reuse", action="store_true", help="verify all airway sensitivity fits at another cutoff")
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    if args.check_reuse and not args.airway:
        parser.error("--check-reuse requires --airway")
    args.work.mkdir(mode=0o700, parents=True, exist_ok=False)
    checks = {"muscat": _small(args.small, args.work / "muscat"), "panel": _panel(args.panel, args.work / "panel")}
    if args.airway:
        checks["airway"] = _airway(args.airway, args.work / "airway", args.check_reuse)
    (args.work / "results.json").write_bytes(json_bytes(checks))
    print(json.dumps(checks, indent=2))
