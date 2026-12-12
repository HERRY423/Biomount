"""Offline count concordance for the four-donor Baron human pancreas subset packaged by CAME.

Only the named human H5AD is read. No source data is fetched. Library labels are used as a
technical contrast for software validation only. No clinical or biological comparison is implied.
"""

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats

from biomount import policy
from biomount.local import rna
from biomount.projects import json_bytes
from public_sensitivity import _check, _estimate

SOURCE = "https://github.com/XingyanLiu/CAME/blob/7bc3842599da519813845f2d0763dd467eed4780/came/sample_data.zip"
ARCHIVE = "98efd434429a3931f1bb836cd30bbbcff0ee903dd01c18e6431a2bb8264c6476"
HUMAN = "c0fca7f46d5ae82d8b5753ed5ce246cded66e2e870face389bd11084aab17700"


def _read(archive, work):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("unexpected CAME sample archive SHA-256")
    with zipfile.ZipFile(archive) as z:
        raw = z.read("raw-Baron_human.h5ad")
    if hashlib.sha256(raw).hexdigest() != HUMAN:
        raise ValueError("unexpected human H5AD SHA-256")
    original = work / "baron.h5ad"
    original.write_bytes(raw)
    data = ad.read_h5ad(original)
    assert data.shape == (2142, 20125) and sparse.isspmatrix_csr(data.X)
    assert data.X.has_canonical_format and data.X.nnz == 4015200 and data.X.data.min() > 0
    assert (data.X.data == np.floor(data.X.data)).all() and data.obs_names.is_unique and data.var_names.is_unique
    obs = data.obs[["donor", "library", "organ", "cell_type1"]].copy()
    assert not obs.isna().any().any() and set(obs["organ"]) == {"Pancreas"}
    obs = obs.astype(str)
    obs["sample_id"] = obs["donor"] + "-" + obs["library"]
    obs.rename(columns={"cell_type1": "cell_type", "organ": "condition", "donor": "donor_id"}, inplace=True)
    assert obs.donor_id.nunique() == 4 and obs.sample_id.nunique() == 12 and obs.cell_type.nunique() == 14
    return data.X.astype(np.int64), obs, data.var_names


def _rows(tables, name):
    return csv.DictReader(io.StringIO(tables[name + ".tsv"]), delimiter="\t", quoting=csv.QUOTE_NONE)


def _h5ad(work, matrix, obs, genes):
    ad.AnnData(obs=obs, var=pd.DataFrame(index=genes), layers={"counts": matrix}).write_h5ad(work / "input.h5ad")
    spec = {"format": rna.FORMAT, "id": "baron", "assay": "single-cell", "files": {"h5ad": "input.h5ad"},
            "study_identity": {"namespace": "GEO", "accession": "GSE84133-CAME-subset"},
            "reference": {"assembly": "GRCh37", "name": "symbol-only test namespace", "release": "unverified"},
            "pipeline_version": "technical counts only", "cell_vocabulary": {"name": "cell_type1", "release": HUMAN},
            "qc": {"min_cells": 5}}
    (work / "study.json").write_bytes(json_bytes(spec))
    return spec, rna.project(spec, work)


def _pool(matrix, obs, genes, tables):
    columns = list(_rows(tables, "libraries"))
    labels = [(r["donor_id"], r["condition"], r["cell_type"]) for r in columns]
    position = {key: i for i, key in enumerate(labels)}
    index = np.array([position[key] for key in zip(obs.donor_id, obs.condition, obs.cell_type)])
    groups = sparse.csr_matrix((np.ones(len(index), dtype=np.int64), (index, np.arange(len(index)))),
                               shape=(len(labels), len(index)))
    retained = groups.getnnz(axis=1)
    expected = (groups @ matrix).toarray().T  # Features x donor groups only.
    observed = pd.read_csv(io.StringIO(tables["counts.tsv"]), sep="\t", index_col=0, keep_default_na=False,
                           na_values=[""], quoting=csv.QUOTE_NONE)
    assert list(observed.columns) == [r["library_id"] for r in columns]
    observed = observed.loc[genes].to_numpy()
    assert np.isnan(observed[:, retained == 0]).all()
    np.testing.assert_array_equal(expected[:, retained > 0], observed[:, retained > 0])
    for i, r in enumerate(columns):
        assert int(r["retained_units"]) == retained[i]
        assert r["status"] == ("absent" if not retained[i] else "too_few_cells" if retained[i] < 5 else "ok")
    return {"statuses": dict(Counter(r["status"] for r in columns)),
            "nonempty_counts_checked": int((retained > 0).sum() * len(genes)),
            "empty_counts_checked": int((retained == 0).sum() * len(genes)),
            "counts_sha256": hashlib.sha256(tables["counts.tsv"].encode()).hexdigest()}


def _seurat(work, matrix, obs, genes, spec, original):
    from scipy.io import mmwrite
    mmwrite(work / "matrix.mtx", matrix.T, field="integer")
    (work / "genes.txt").write_text("\n".join(genes) + "\n")
    obs.to_csv(work / "cells.tsv", sep="\t", index_label="barcode")
    program = """
        suppressPackageStartupMessages(library(SeuratObject))
        m <- as(Matrix::readMM("matrix.mtx"), "CsparseMatrix")
        obs <- read.delim("cells.tsv", row.names=1, colClasses="character", check.names=FALSE)
        dimnames(m) <- list(readLines("genes.txt"), rownames(obs))
        obj <- CreateSeuratObject(m, meta.data=obs)
        saveRDS(obj, "counts.rds", compress=FALSE)
    """
    subprocess.run(["Rscript", "--vanilla", "-e", program], cwd=work, check=True)
    other = rna.project({**spec, "files": {"seurat_rds": "counts.rds"}}, work)
    assert original["_tables"] == other["_tables"]
    return {"packages": other["input_adapter"]["packages"], "identical_views": len(original["_tables"])}


def _paired(work, matrix, obs, genes):
    # Both technical labels exist for every donor. Preserve all cells in the two chosen libraries.
    take = obs.library.isin(["lib1", "lib3"])
    sample = obs[take].copy()
    sample["condition"] = sample.library
    path = work / "technical"
    path.mkdir()
    x = matrix[take.to_numpy()]
    spec, _ = _h5ad(path, x, sample, genes)
    spec.update(contrast={"paired": True, "numerator": "lib1", "denominator": "lib3", "min_total": 10},
                interactions={"pairs": [{"id": "a-b", "left": "alpha", "right": "beta"}]})
    (path / "study.json").write_bytes(json_bytes(spec))
    tested = rna.project(spec, path)
    tables = tested["_tables"]
    _pool(x, sample, genes, tables)
    c = {}
    for (cell, donor, label), idx in sample.groupby(["cell_type", "donor_id", "library"]).indices.items():
        if len(idx) >= 5:
            c[cell, donor, label] = x[idx, :].sum(axis=0).A1
    donors = sorted(sample.donor_id.unique())

    def covered(cell):
        return {d for d in donors if all((cell, d, k) in c for k in ("lib1", "lib3"))}

    def reference(cell, paired):
        a, b = (np.stack([c[cell, d, k] for d in paired]) for k in ("lib1", "lib3"))
        return (np.log2(1 + 1e6 * a / a.sum(axis=1)[:, None]) -
                np.log2(1 + 1e6 * b / b.sum(axis=1)[:, None])), (a+b).sum(axis=0) >= 10

    def check(selected, diff, eligible, effect):
        assert set(selected) == set(genes[eligible])
        expected = _estimate(diff[:, eligible])
        q = stats.false_discovery_control(expected[2], method="bh")
        return _check([selected[g] for g in genes[eligible]], expected, effect, q)

    errors, coverage = {}, {}
    results = {}
    for row in _rows(tables, "differential"):
        if row["status"] == "tested":
            results.setdefault(row["cell_type"], {})[row["feature_id"]] = row
    for cell, summary in tested["differential"]["groups"].items():
        paired = sorted(covered(cell))
        coverage[cell] = {"paired_donors": len(paired), "tested": summary["tested"], "status": summary["status"]}
        if len(paired) < 3:
            assert summary["status"] == "insufficient_donors" and cell not in results
            continue
        errors[cell] = check(results[cell], *reference(cell, paired), "delta_log2_cpm")
    shared = sorted(covered("alpha") & covered("beta"))
    alpha, a = reference("alpha", shared)
    beta, b = reference("beta", shared)
    pair = {r["feature_id"]: r for r in _rows(tables, "interactions") if r["status"] == "tested"}
    errors["a-b"] = check(pair, alpha - beta, a & b, "delta_delta_log2_cpm")
    return {"scope": "technical library contrast only, no biological inference", "cells": len(sample),
            "within_type": coverage, "paired_interaction_donors": len(shared), "interaction_features": len(pair),
            "max_abs_error": errors, "within_type_features": sum(len(rows) for rows in results.values())}


def run(archive, work, seurat, paired):
    work.mkdir(mode=0o700, parents=True)
    matrix, obs, genes = _read(archive, work)
    spec, view = _h5ad(work, matrix, obs, genes)
    assert view["qc"]["retained_units"] == len(obs)
    result = {"source": SOURCE, "archive_sha256": ARCHIVE, "h5ad_sha256": HUMAN, "dimensions": list(matrix.shape),
              "nnz": matrix.nnz, "donors": view["qc"]["donors"], "samples": view["qc"]["samples"],
              "cell_types": obs.cell_type.nunique(), "qc_min_cells": 5, "assembly_verified": False,
              **_pool(matrix, obs, genes, view["_tables"])}
    if seurat:
        result["seurat"] = _seurat(work, matrix, obs, genes, spec, view)
    if paired:
        result["paired_check"] = _paired(work, matrix, obs, genes)
    (work / "results.json").write_bytes(json_bytes(result))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--seurat", action="store_true")
    parser.add_argument("--paired", action="store_true")
    args = parser.parse_args()
    with policy.mount("offline"):
        print(json.dumps(run(args.archive, args.work.resolve(), args.seurat, args.paired), indent=2))
