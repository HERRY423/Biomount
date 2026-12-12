"""Reproduce the optional native checks on the same pinned objects as public_check.py."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import random
import subprocess

import anndata
import pandas as pd
from scipy.io import mmread

import public_check
from biomount import rna_gsea
from biomount.local import rna


def study(directory):
    return json.loads((directory / "study.json").read_bytes())


def check_enrichment(work):
    # Same scores and universe, independently ranked by fgsea_reference.R.
    # The groups are numerical test cases, not biological pathways.
    observed = {}
    for engine in ("DESeq2", "edgeR"):
        root = work / engine
        rows = []
        for row in public_check.rows(root / "differential.tsv"):
            if row["status"] == "tested":
                rows.append(
                    dict(
                        cell_type="bulk",
                        gene_id=row["gene_id"],
                        status="tested",
                        log2_fold_change=float(row["log2_fold_change"]),
                        statistic=float(row["statistic"]),
                        p_value=float(row["p_value"]),
                    )
                )
        ids = sorted(r["gene_id"] for r in rows)
        rng = random.Random(701)
        sets = {f"mock-{i:02}": set(rng.sample(ids, size)) for i, size in enumerate([16, 32, 64, 128] * 16)}
        public_check.write(
            root / "synthetic.tsv",
            ["pathway", "gene"],
            ((key, gene) for key, members in sets.items() for gene in sorted(members)),
        )
        opts = rna_gsea.settings({"permutations": 99, "seed": 701}, engine)
        info, _, result = rna_gsea.analyze(rows, set(ids), sets, opts)
        observed[engine] = info, {r["pathway"]: r for r in result}
    subprocess.run(
        ["Rscript", "--vanilla", str(Path(__file__).with_name("fgsea_reference.R").resolve())], cwd=work, check=True
    )
    summary = {}
    for engine, (info, table) in observed.items():
        refs = list(public_check.rows(work / engine / "fgsea.tsv"))
        if len(refs) != 64 or {r["pathway"] for r in refs} != set(table):
            raise ValueError("incomplete fgsea reference")
        errors = []
        signs = set()
        for ref in refs:
            row = table[ref["pathway"]]
            error = abs(float(ref["es"]) - row["es"])
            if (
                not math.isfinite(error)
                or error >= 1e-10
                or (sorted(row["leading_edge"].split(";")) != sorted(ref["members"].split(";")))
            ):
                raise ValueError(f"fgsea mismatch for {engine} {row['pathway']}")
            signs.add(row["direction"])
            errors.append(error)
        if signs != {"up", "down"}:
            raise ValueError("expected both enrichment directions")
        summary[engine] = {
            **info,
            "fgsea": refs[0]["version"],
            "synthetic_sets": len(errors),
            "identical_leading_edge_membership": len(errors),
            "max_abs_error_es": max(errors),
            "compared": ["weighted ES", "leading edge membership"],
            "not_compared": ["NES", "p_value", "q_value"],
        }
    return summary


def validate(work, airway, pbmc, *, fgsea=False):
    if not __debug__:
        raise ValueError("native validation requires Python assertions")
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    public = {
        "airway": public_check.airway(airway, work / "airway"),
        "pbmc_small": public_check.pbmc(pbmc, work / "pbmc"),
    }
    # public_check validates both raw object hashes before invoking R.
    for engine in ("DESeq2", "edgeR"):
        target = work / engine
        target.mkdir()
        spec = study(work / "airway")
        spec["contrast"]["engine"] = engine
        projection = rna.project(spec, work / "airway")
        for name, text in projection.pop("_tables").items():
            (target / name).write_text(text, encoding="utf-8")
        (target / "record.json").write_text(json.dumps(projection, indent=2) + "\n")
        public[engine] = {"tested": projection["differential"]["tested"], **projection["design"]["runtime"]}
    subprocess.run(
        ["Rscript", "--vanilla", str(Path(__file__).with_name("reference.R").resolve()), str(pbmc.resolve())],
        cwd=work,
        check=True,
    )
    for engine in ("DESeq2", "edgeR"):
        with (work / engine / "error.tsv").open() as handle:
            (delta,) = csv.DictReader(handle, delimiter="\t")
        public[engine]["max_abs_error"] = {k: float(v) for k, v in delta.items()}
        (corr,) = public_check.rows(work / engine / "pearson.tsv")
        public[engine]["pearson"] = {k: float(v) for k, v in corr.items()}
    if fgsea:
        public["enrichment"] = check_enrichment(work)
    public["validation"] = {
        "python": platform.python_version(),
        "anndata": anndata.__version__,
        "reference_sha256": {
            name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in (["reference.R", "fgsea_reference.R"] if fgsea else ["reference.R"])
        },
        "de_max_error_below": 1e-8,
        "de_min_pearson": 0.999999,
    }
    root = work / "pbmc"
    cells = pd.read_table(root / "input-cells.tsv", index_col=0)
    cells["donor_id"], cells["condition"] = "single", "observed"
    features = pd.read_table(root / "input-features.tsv", header=None, index_col=0)
    data = anndata.AnnData(obs=cells, var=pd.DataFrame(index=features.index.rename("gene")))
    data.layers["counts"] = mmread(root / "matrix.mtx").T.tocsr()
    data.write_h5ad(root / "counts.h5ad")
    spec = study(root)
    ref = rna.project(spec, root)
    for kind, filename in (("h5ad", "counts.h5ad"), ("seurat_rds", "counts.rds")):
        projection = rna.project({**spec, "files": {kind: filename}}, root)
        if projection.pop("_tables") != ref["_tables"]:
            raise ValueError("single-cell tables differ from the independent MEX representation")
        (root / (kind + ".json")).write_text(json.dumps(projection, indent=2) + "\n")
        public[kind] = {
            **projection["input_adapter"],
            "identical_views": len(ref["_tables"]),
            "counts_sha256": ref["expression"]["counts_sha256"],
        }
    return public


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("airway", "pbmc", "work"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--fgsea", action="store_true", help="also check ES and leading edges against fgsea")
    args = parser.parse_args()
    print(
        json.dumps(validate(args.work.resolve(), args.airway, args.pbmc, fgsea=args.fgsea), default=int, indent=2)
    )
