"""Verify rejection of an unconfirmed GO export and a Seurat object without counts. No downloads."""

import argparse
from collections import Counter
from contextlib import closing
import hashlib
import json
from pathlib import Path
import subprocess
from unittest.mock import patch

from biomount import local, policy
from biomount.config import CONFIG
from biomount.local import pathways, rna
from biomount.projects import json_bytes

GAF_URL = "https://github.com/ELELAB/DDR-candidates/blob/5e2425d025fd3574872a577beeb1f8b22dbc47dc/go/goa_human.gaf"
GAF_SHA = "867a798a934a3b5225551772471f726161e962a3f78b060f68ff49c1bf681d99"
SEURAT_URL = ("https://github.com/Powers-Brissova-Research-Group/single-cell-app-islets/"
              "tree/94d4e7a0d31625d93b305535b6ab8f98b8f1e5f4/DATA")
SEURAT_SHA = "38f0561dec5ca49e2a0f0692284057733ed404d5d70908790d332db8e2c87f07"


def _go(work, path):
    meta = local._install("go-annotations", "archive", path, GAF_URL, GAF_SHA, False)
    dataset = local.load("go-annotations", "archive")
    local.verify(dataset)
    with path.open(encoding="utf-8") as stream:
        codes = Counter(row[2] for row in pathways._annotations(stream))
    with closing(dataset.connect()) as db:
        terms, ids = db.execute("SELECT COUNT(DISTINCT term), COUNT(DISTINCT accession) FROM records").fetchone()
    example = work / "example.tsv"
    example.write_text("accession\tgene_id\tassembly\nP90001\tENSG90000000001\tGRCh38\n")
    local._install("ensembl-map", "fixture", example, "https://example.invalid/test", None, False, True)
    params = {"mode": "track", "releases": {"go-annotations": "archive", "ensembl-map": "fixture"},
              "evidence": {"go-annotations": ["EXP"]}}
    try:
        pathways.derive(params, "GRCh38")
    except pathways.Unresolved as exc:
        reason = str(exc)
        assert reason == "incomplete release declaration for go-annotations"
    else:
        raise AssertionError("an unconfirmed release entered a pathway analysis")
    return {"source": GAF_URL, "sha256": GAF_SHA, "gaf_version": "2.1", "parsed_annotations": sum(codes.values()),
            "evidence_codes": dict(codes), "distinct_indexed_annotations": meta["records"], "terms": terms,
            "accessions": ids, "index_rebuilt": True, "complete_release": meta["complete_release"], "blocked": reason}


def _seurat(work, path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SEURAT_SHA:
        raise ValueError("unexpected Islets2.Rda digest")
    # Re-serialize the distributed object without changing any fields. Only trusted R files are supported.
    code = """
    suppressPackageStartupMessages(library(SeuratObject))
    box <- new.env(parent=emptyenv())
    stopifnot(identical(load(commandArgs(TRUE)[1], envir=box), "Islets"))
    assay <- attr(box$Islets, "assays", exact=TRUE)[["RNA"]]
    stopifnot(all(dim(attr(assay,"counts")) == c(0,0)), all(dim(attr(assay,"data")) == c(26107,44953)))
    saveRDS(box$Islets, "islets.rds", compress=FALSE)
    """
    subprocess.run(["Rscript", "--vanilla", "-e", code, str(path.resolve())], cwd=work, check=True)
    spec = {"format": rna.FORMAT, "id": "negative", "assay": "single-cell", "files": {"seurat_rds": "islets.rds"},
            "study_identity": {"namespace": "DOI", "accession": "10.1172/jci.insight.151621"},
            "reference": {"assembly": "GRCh38", "name": "technical input check", "release": "unverified"},
            "pipeline_version": "expected rejection", "cell_vocabulary": {"name": "CellTypes", "release": SEURAT_SHA},
            "object": {"sample_id": "Library_ID", "donor_id": "orig.ident", "condition": "Batch", "cell_type": "CellTypes"}}
    try:
        rna.project(spec, work)
    except ValueError as exc:
        reason = str(exc)
        assert "raw counts layer is missing or empty" in reason
    else:
        raise AssertionError("missing counts were accepted")
    return {"source": SEURAT_URL, "sha256": SEURAT_SHA, "data_shape": [26107, 44953], "counts_shape": [0, 0],
            "blocked": reason}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--gaf", type=Path)
    parser.add_argument("--seurat", type=Path)
    args = parser.parse_args()
    if not args.gaf and not args.seurat:
        parser.error("supply --gaf or --seurat")
    out = args.work.resolve()
    out.mkdir(mode=0o700, parents=True)
    results = {}
    with policy.mount("offline"), patch.object(CONFIG, "data_dir", out / "registry"):
        if args.gaf:
            results["go"] = _go(out, args.gaf)
        if args.seurat:
            results["seurat"] = _seurat(out, args.seurat)
    (out / "results.json").write_bytes(json_bytes(results))
    print(json.dumps(results, indent=2))
