"""Independent offline checks on two pinned public R data objects. Optional validation dependencies only."""

import argparse
import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import warnings

import numpy as np
import rdata
from scipy import sparse, stats

from biomount.local import rna


AIRWAY = "98d05e82867ae4bed92295eb8863ab6c1aa694876f2b29b455c30a559f801cd0"
PBMC = "b0532db6b5e09e9e2c6d61c880ad31eea96697bb92b4c44bcea3e972d54a1c74"


def read(path, expected, key):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"unexpected version of {key}, verify the input SHA-256")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Missing constructor.*", category=UserWarning)
        return rdata.read_rda(path)[key]


def write(path, header, rows):
    with path.open("w", encoding="utf-8") as stream:
        stream.write("\t".join(header) + "\n")
        for row in rows:
            stream.write("\t".join(map(str, row)) + "\n")


def project(work, spec):
    (work / "study.json").write_text(json.dumps(spec, indent=2) + "\n")
    record = rna.project(spec, work)
    tables = record.pop("_tables")
    for name, text in tables.items():
        (work / name).write_text(text)
    (work / "projection.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)


def airway(path, work):
    work.mkdir()
    data = read(path, AIRWAY, "airway")
    c = data.colData.listData
    samples = data.colData.rownames
    genes = data.rowRanges.elementMetadata.listData
    raw = data.assays.data.listData["counts"]
    assert raw.shape == (63677, 8)
    assert list(c["dex"]) == ["untrt", "trt"] * 4 and list(c["cell"][::2]) == list(c["cell"][1::2])
    write(work / "input-samples.tsv", ["sample_id", "donor_id", "condition"], zip(samples, c["cell"], c["dex"]))
    write(work / "input-counts.tsv", ["feature_id", "symbol", *samples],
          ((gene, symbol, *values) for gene, symbol, values in zip(genes["gene_id"], genes["gene_name"], raw)))
    study = project(work, {"format": rna.FORMAT, "id": "airway", "assay": "bulk",
                           "reference": {"assembly": "GRCh37", "name": "Ensembl", "release": "75"},
                           "pipeline_version": "Bioconductor airway 1.35.0",
                           "study_identity": {"namespace": "GEO", "accession": "GSE52778-airway"},
                           "contrast": {"numerator": "trt", "denominator": "untrt", "paired": True, "min_total": 10},
                           "files": {"samples": "input-samples.tsv", "counts": "input-counts.tsv"}})
    # Compute all signed differences independently in the original cell-line order.
    keep = raw.sum(axis=1) >= 10
    norm = np.log2(1 + 1e6 * raw[keep].astype(float) / raw.sum(axis=0))
    delta = norm[:, 1::2] - norm[:, ::2]
    effect = delta.mean(axis=1)
    all_flips = delta @ np.array(list(product((-1, 1), repeat=4))).T / 4
    p = (np.abs(all_flips) >= np.abs(effect[:, None]) - 1e-10).mean(axis=1)
    actual = {r["feature_id"]: r for r in rows(work / "differential.tsv")}
    assert len(actual) == len(raw)
    assert all(actual[g]["status"] == "low_count" and not actual[g]["p_value"] for g in genes["gene_id"][~keep])
    selected = [actual[g] for g in genes["gene_id"][keep]]
    for k, expected in (("delta_log2_cpm", effect), ("se", stats.sem(delta, axis=1)), ("p_value", p),
                        ("q_value", stats.false_discovery_control(p))):
        np.testing.assert_allclose([float(r[k]) for r in selected], expected, atol=1e-10, rtol=0)
    return {"input_sha256": AIRWAY, "features": len(raw), "tested": len(p), "min_p": float(p.min()),
            "donors": study["qc"]["donors"], "samples": study["qc"]["samples"],
            "compared": ["delta_log2_cpm", "se", "paired exact p", "BH q"], "absolute_tolerance": 1e-10}


def pbmc(path, work):
    work.mkdir()
    data = read(path, PBMC, "pbmc_small")
    matrix = data.assays["RNA"].counts
    raw = sparse.csc_matrix((matrix.x, matrix.i, matrix.p), shape=matrix.Dim)
    features, barcodes = matrix.Dimnames
    clusters = np.asarray(vars(data)["active.ident"], dtype=str)
    assert raw.shape == (230, 80) and np.all(matrix.x == np.floor(matrix.x))
    assert list(vars(data)["meta.data"].index) == list(barcodes)
    write(work / "input-samples.tsv", ["sample_id", "donor_id", "condition"], [["pbmc", "single", "observed"]])
    write(work / "input-cells.tsv", ["barcode", "sample_id", "cell_type"],
          ((b, "pbmc", "cluster-" + k) for b, k in zip(barcodes, clusters)))
    (work / "input-features.tsv").write_text("".join(f"{f}\t{f}\tGene Expression\n" for f in features))
    (work / "barcodes.tsv").write_text("".join(b + "\n" for b in barcodes))
    from scipy.io import mmwrite
    mmwrite(work / "matrix.mtx", raw.astype(int), symmetry="general")
    study = project(work, {"format": rna.FORMAT, "id": "pbmc-small", "assay": "single-cell",
                           "reference": {"assembly": "GRCh37", "name": "10x PBMC 3k (assumed hg19)", "release": "1.1.0"},
                           "pipeline_version": "SeuratObject pbmc_small " + PBMC[:12],
                           "study_identity": {"namespace": "SeuratObject", "accession": "pbmc_small"},
                           "cell_vocabulary": {"name": "Seurat active.ident clusters", "release": PBMC[:12]},
                           "files": {"samples": "input-samples.tsv", "cells": "input-cells.tsv", "matrix": "matrix.mtx",
                                     "features": "input-features.tsv", "barcodes": "barcodes.tsv"}})
    assert study["design"] is None
    cells = {r["barcode"]: r for r in rows(work / "cells.tsv")}
    for key, expected in (("total_counts", raw.sum(axis=0).A1), ("detected_genes", raw.getnnz(axis=0))):
        np.testing.assert_array_equal([int(cells[b][key]) for b in barcodes], expected)
    counts = {r["feature_id"]: r for r in rows(work / "counts.tsv")}
    for row in rows(work / "libraries.tsv"):
        mask = clusters == row["cell_type"].removeprefix("cluster-")
        np.testing.assert_array_equal([int(counts[f][row["library_id"]]) for f in features], raw[:, mask].sum(axis=1).A1)
    return {"input_sha256": PBMC, "features": len(features), "cells": len(cells), "nonzeros": raw.nnz,
            "cluster_sizes": dict(zip(*np.unique(clusters, return_counts=True))),
            "compared": ["cell total", "cell detected genes", "all pseudobulk counts"], "contrast": None}


def pathway():
    here = Path(__file__).resolve().parent
    checked = 0
    for name in ("bulk", "cells", "cells-current"):
        study = rna.project(json.loads((here / (name + ".json")).read_text()), here)
        result = list(csv.DictReader(study["_tables"]["enrichment.tsv"].splitlines(), delimiter="\t"))
        for group in {r["cell_type"] for r in result}:
            family = [r for r in result if r["cell_type"] == group and r["status"] == "tested"]
            p = [stats.hypergeom.sf(int(r["hits"]) - 1, int(r["universe_size"]), int(r["in_background"]),
                                    int(r["selected"])) for r in family]
            np.testing.assert_allclose(p, [float(r["p_value"]) for r in family], rtol=1e-12)
            np.testing.assert_allclose(stats.false_discovery_control(p), [float(r["q_value"]) for r in family], rtol=1e-12)
            checked += len(family)
    return {"synthetic_tests": checked, "compared": ["hypergeom.sf", "BH q"], "relative_tolerance": 1e-12}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--airway", required=True, type=Path)
    parser.add_argument("--pbmc", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    opts = parser.parse_args()
    work = opts.work.resolve()
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    checks = {"pbmc_small": pbmc(opts.pbmc, work / "pbmc"), "airway": airway(opts.airway, work / "airway"),
              "pathway": pathway()}
    print(json.dumps(checks, indent=2, default=int))
