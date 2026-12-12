"""Reproduce the optional native checks on the same pinned objects as public_check.py."""

import argparse
import csv
import json
from pathlib import Path
import subprocess

import anndata
import pandas as pd
from scipy.io import mmread

import public_check
from biomount.local import rna


def study(directory):
    return json.loads((directory / "study.json").read_bytes())


def validate(work, airway, pbmc):
    work.mkdir(mode=0o700, parents=True, exist_ok=False)
    public = {"airway": public_check.airway(airway, work / "airway"),
              "pbmc_small": public_check.pbmc(pbmc, work / "pbmc")}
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
    subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("reference.R").resolve()),
                    str(pbmc.resolve())], cwd=work, check=True)
    for engine in ("DESeq2", "edgeR"):
        with (work / engine / "error.tsv").open() as handle:
            delta, = csv.DictReader(handle, delimiter="\t")
        public[engine]["max_abs_error"] = {k: float(v) for k, v in delta.items()}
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
        public[kind] = {**projection["input_adapter"], "identical_views": len(ref["_tables"]),
                        "counts_sha256": ref["expression"]["counts_sha256"]}
    return public


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("airway", "pbmc", "work"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(validate(args.work.resolve(), args.airway, args.pbmc), default=int, indent=2))
