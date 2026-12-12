"""Check the actual optional importers when installed. Core tests are dependency-free."""

import csv
from itertools import combinations
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import xml.etree.ElementTree as ET

import pytest

from biomount import local, policy, rna_gsea, rna_native, server, snapshots, workflow, workspace
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project

SOURCE = Path(__file__).resolve().parents[1] / "examples/rna"
URL = "https://example.org/synthetic-rna"


@pytest.fixture
def study(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(CONFIG, "l0_snapshot", None)
    root = shutil.copytree(SOURCE, tmp_path / "input")
    spec = json.loads((root / "cells.json").read_bytes())
    spec["gsea"] = {"min_size": 2, "max_size": 9, "seed": 7}
    with policy.mount("offline"):
        yield root, spec


def install(root, spec, release="one", reuse=None):
    path = root / "study.json"
    path.write_text(json.dumps(spec))
    return rna.install([path], release, URL, reuse=reuse)


def snapshot(root):
    spec = json.loads((root / "project.json").read_bytes())
    spec["transcriptomes"] = ["cells-demo"]
    return Path(snapshots.freeze(root.parent / "store", project=Project.parse(spec))["directory"])


def _es(weights, subset):
    # Independent, full O(N) running-sum reference for every combination.
    total = sum(weights[i] for i in subset)
    increments = [(weights[i]/total if total else 1/len(subset)) if i in subset
                  else -1/(len(weights)-len(subset)) for i in range(len(weights))]
    running = [math.fsum(increments[:i+1]) for i in range(len(weights))]
    hi, lo = max(running), min(running)
    return 0 if abs(hi+lo) < 1e-13 else hi if hi > -lo else lo


def test_gsea_exhaustive_null_direction_bh_and_sampling():
    scores = [8, 5, 3, 1, 0, -1, -4, -7]
    weights = list(map(abs, scores))
    rows = [dict(cell_type="a", status="tested", delta_log2_cpm=x, gene_id=str(i)) for i, x in enumerate(scores)]
    ids = {r["gene_id"] for r in rows}
    sets = {"up": {"0", "1"}, "down": {"6", "7"}, "mid": {"1", "4"}, "full": ids, "absent": {"NA"}}
    opts = rna_gsea.settings({"min_size": 2}, "permutation")
    info, ranks, results = rna_gsea.analyze(rows, ids, sets, opts)
    assert info["tested"] == 3 and [x[-1] for x in ranks] == scores
    observed = {r["pathway"]: r for r in results}
    assert observed["up"]["leading_edge"] == "0;1" and observed["down"]["leading_edge"] == "6;7"
    assert observed["full"]["status"] == "full_universe" and observed["absent"]["q_value"] is None
    null = [_es(weights, positions) for positions in combinations(range(len(scores)), 2)]
    tested = sorted([observed[k] for k in ("up", "down", "mid")], key=lambda r: r["p_value"])
    for i, r in enumerate(tested):
        es = _es(weights, set(map(int, sets[r["pathway"]])))
        same = [abs(x) for x in null if x*es > 0]
        assert r["es"] == pytest.approx(es)
        assert r["nes"] == pytest.approx(es * len(same)/sum(same))
        assert r["p_value"] == sum(x >= abs(es)-1e-12 for x in same)/len(same)
        assert r["q_value"] == pytest.approx(min(s["p_value"]*3/(j+1) for j, s in enumerate(tested) if j >= i))
    opts.update(permutations=17)
    first = rna_gsea.analyze(rows, ids, sets, opts)
    assert first == rna_gsea.analyze(rows[::-1], ids, dict(reversed(list(sets.items()))), opts)
    assert all(r.get("null_mode") == "sampled" and r["p_value"] > 0 for r in first[2] if r["status"] == "tested")


def test_mcp_ranked_tables_and_unchanged_results(study, monkeypatch):
    root, spec = study
    install(root, spec)
    old = snapshot(root)
    data = server.call_tool("pathway_enrichment", {"study": spec["id"], "cell_type": "Alpha",
                            "method": "gsea", "direction": "up", "pathway": "module-one"}, None)["structuredContent"]
    assert data["results"][0]["es"] == 1 and data["results"][0]["leading_edge"] == "g01;g02;g03;g04"
    assert data["gsea"]["groups"]["Beta"]["tested"] == 0
    assert set(data["groups"]) == {"Alpha"}
    ET.parse(old / "transcriptome/cells-demo/gsea.svg")
    import biomount.rna_stats as stats
    def forbidden(*a, **kw):
        pytest.fail("unchanged results must not be recomputed")
    with monkeypatch.context() as m:
        m.setattr(rna_gsea, "analyze", forbidden)
        m.setattr(stats, "differential", forbidden)
        spec["selection"]["max_q"] = 0
        meta = install(root, spec, "two", "one")
        assert meta["reuse"]["reused_groups"] == {"differential": 2, "gsea": 2}
        now = snapshot(root)
    rec = rna.project(spec, root)
    for name, value in rec["_tables"].items():
        assert (now / "transcriptome/cells-demo" / name).read_text() == value
    path = root / "view"
    view = workspace.Workspace(path, workspace.build(old, now, path))
    deps = {"format": workflow.DEPENDENCIES, "steps": json.loads((root / "impact.json").read_bytes())["steps"]}
    plan = workflow.plan(view, deps)
    assert plan["steps"]["alpha-gsea"]["action"] == "reuse"
    assert plan["steps"]["beta-gsea"]["action"] == "review"
    assert {r["evidence"] for r in view.verify()["items"] if r["material"]} == {"rna.enrichment", "rna.selection"}
    spec["files"]["gmt"] = "current.gmt"
    assert install(root, spec, "three", "two")["reuse"]["reused_groups"] == {"differential": 2}
    other = root / "view-3"
    view = workspace.Workspace(other, workspace.build(now, snapshot(root), other))
    plan = workflow.plan(view, deps)
    assert plan["steps"]["alpha-gsea"]["action"] == "rerun"
    row, = workflow.extract(view, plan, "alpha-gsea")["observations"]
    assert row["pointer"] == "/gsea/groups/Alpha" and row["value"]["tested"] == 3


@pytest.mark.parametrize("bad", [{"min_size": 0}, {"seed": -1}, {"permutations": True}, {"method": "other"}, None])
def test_bad_rank_parameters(study, bad):
    root, spec = study
    spec["gsea"] = bad
    with pytest.raises(ValueError, match="GSEA"):
        install(root, spec)
    assert not local.active_versions()


def test_no_implicit_fallback(study, monkeypatch):
    root, spec = study
    spec["contrast"].update(engine="DESeq2")
    monkeypatch.setattr(rna_native.shutil, "which", lambda *args: None)
    with pytest.raises(ValueError, match="Rscript"):
        install(root, spec)
    spec["contrast"].update(engine="permutation", adjust_batch=True)
    with pytest.raises(ValueError, match="batch"):
        install(root, spec)
    assert not local.active_versions()


def object_fields(spec, kind, filename):
    spec["files"] = {k: v for k, v in spec["files"].items() if k not in {"samples", "cells", "counts"}}
    spec["files"][kind] = filename
    spec["object"] = {"sample_id": "sample", "donor_id": "patient", "cell_type": "cluster"}


def test_h5ad_sparse_raw_labels_self_containment(study):
    ad = pytest.importorskip("anndata", minversion="0.11")
    import numpy as np
    import pandas as pd
    import h5py
    import scipy.sparse as sp
    root, spec = study
    old = rna.project(spec, root)
    obs = pd.read_table(root / "cells.tsv", index_col=0).join(pd.read_table(root / "samples.tsv", index_col=0), on="sample_id")
    counts = pd.read_table(root / "cells-counts.tsv", index_col=0)
    obs = obs.loc[counts.columns[1:]].rename(columns={"sample_id": "sample", "donor_id": "patient", "cell_type": "cluster"})
    a = ad.AnnData(X=np.ones((len(obs), len(counts)))*.1, obs=obs, var=counts[["symbol"]])
    a.layers["counts"] = sp.csr_matrix(counts.iloc[:, 1:].T.to_numpy(dtype=float))
    path = root / "data.h5ad"
    a.write_h5ad(path)
    object_fields(spec, "h5ad", path.name)
    spec["object"]["symbol"] = "symbol"
    new = rna.project(spec, root)
    assert old["_tables"] == new["_tables"]
    assert "h5ad" in new["input_sha256"] and new["input_adapter"]["fields"]["layer"] == "counts"
    spec["object"]["layer"] = "X"
    with pytest.raises(ValueError, match="raw"):
        rna.project(spec, root)
    spec["object"]["layer"] = "missing"
    with pytest.raises(ValueError, match="missing"):
        rna.project(spec, root)
    spec["object"]["layer"] = "counts"
    with h5py.File(path, "a") as handle:
        handle["link"] = h5py.ExternalLink("external.h5", "/x")
    with pytest.raises(ValueError, match="external"):
        rna.project(spec, root)
    a.obs["patient"] = a.obs["patient"].astype(str)
    a.obs.iloc[1, a.obs.columns.get_loc("patient")] = "other"
    a.write_h5ad(path)
    with pytest.raises(ValueError, match="inconsistent"):
        rna.project(spec, root)


def native(package):
    if not shutil.which("Rscript") or subprocess.run(
            ["Rscript", "--vanilla", "-e", f'quit(status=as.integer(!nzchar(system.file(package="{package}"))))']
    ).returncode:
        pytest.skip(f"optional R package {package} unavailable")


def test_reader_and_native_fit_code_have_separate_inputs():
    reader, model = rna_native._script("seurat"), rna_native._script("DESeq2")
    assert b"LayerData" in reader and b"DESeq2::" not in reader
    assert b"LayerData" not in model and b"DESeq2::" in model
    assert model == rna_native._script("edgeR")


def test_seurat_object_roundtrip(study):
    native("SeuratObject")
    root, spec = study
    spec.pop("qc")
    spec["files"].pop("id_map")
    spec.pop("mapping")
    spec["files"].pop("background")
    counts = root / "cells-counts.tsv"
    rows = [r.split("\t") for r in counts.read_text().splitlines()]
    for row in rows[1:]:
        row[1] = row[0]
    counts.write_text("".join("\t".join(r) + "\n" for r in rows))
    old = rna.project(spec, root)
    subprocess.run(["Rscript", "--vanilla", "-e", '''
library(SeuratObject)
m <- read.delim("cells-counts.tsv",row.names=1)
a <- CreateSeuratObject(as.matrix(m[,-1]))
b <- read.delim("cells.tsv",row.names=1)
s <- read.delim("samples.tsv",row.names=1)
a$cluster <- b$cell_type
a$sample <- b$sample_id
a$patient <- s[b$sample_id,"donor_id"]
a$condition <- s[b$sample_id,"condition"]
saveRDS(a, "test.rds")
if (inherits(a[["RNA"]], "Assay5")) {
    x <- LayerData(a[["RNA"]], layer="counts")
    a[["RNA"]] <- CreateAssay5Object(data=log1p(x))
    saveRDS(a, "normalized.rds")
}
'''], cwd=root, check=True)
    object_fields(spec, "seurat_rds", "test.rds")
    new = rna.project(spec, root)
    assert old["_tables"] == new["_tables"] and "SeuratObject" in new["input_adapter"]["packages"]
    spec["object"]["assay"] = "private-label"
    with pytest.raises(ValueError, match="requested RNA assay is missing") as exc:
        rna.project(spec, root)
    assert "private-label" not in str(exc.value)
    if (root / "normalized.rds").exists():
        spec["object"]["assay"] = "RNA"
        spec["files"]["seurat_rds"] = "normalized.rds"
        with pytest.raises(ValueError, match="raw counts layer is missing"):
            rna.project(spec, root)


def _batch_fixture(root, spec):
    rng = random.Random(72001)
    path = root / "cells-counts.tsv"
    with path.open("a") as out:
        for i in range(300):
            base = rng.randint(20, 200)
            counts = [max(0, int(rng.gauss(base, math.sqrt(base + .03 * base**2)))) for _ in range(30)]
            out.write("\t".join([f"x{i}", f"SY{i}", *map(str, counts)]) + "\n")
    samples = root / "samples.tsv"
    samples.write_text("\n".join(r + "\t" + ("batch" if not i else str(i % 2))
                                 for i, r in enumerate(samples.read_text().splitlines())) + "\n")
    spec["contrast"].update(adjust_batch=True)
    spec["qc"]["min_cells"] = 2
    return samples


@pytest.mark.parametrize("engine", ["edgeR", "DESeq2"])
def test_native_donor_models_with_batch(study, engine):
    native(engine)
    root, spec = study
    samples = _batch_fixture(root, spec)
    spec["contrast"]["engine"] = engine
    result = rna.project(spec, root)
    alpha = result["differential"]["groups"]["Alpha"]
    assert alpha["tested"] >= 300 and alpha["formula"] == "~ batch + arm"
    assert result["differential"]["groups"]["Beta"]["status"] == "insufficient_donors"
    assert result["design"]["runtime"]["packages"][engine]
    tests = list(csv.DictReader(result["_tables"]["differential.tsv"].splitlines(), delimiter="\t"))
    row = next(r for r in tests if r["cell_type"] == "Alpha" and r["feature_id"] == "f01")
    assert float(row["log2_fold_change"]) > 0 and row["statistic"] and not row["delta_log2_cpm"]
    assert 0 <= float(row["p_value"]) <= float(row["q_value"]) <= 1
    assert result["gsea"]["groups"]["Alpha"]["tested"] > 0
    if engine == "edgeR":
        samples.write_text("\n".join(r.rsplit("\t", 1)[0] + "\t" + ("batch" if not i else str(int(i > 5)))
                                     for i, r in enumerate(samples.read_text().splitlines())) + "\n")
        assert rna.project(spec, root)["differential"]["groups"]["Alpha"]["status"] == "confounded_design"


def test_native_engine_change_requires_new_fit_and_review_even_with_same_decision(study):
    native("DESeq2")
    native("edgeR")
    root, spec = study
    _batch_fixture(root, spec)
    spec["contrast"]["engine"] = "DESeq2"
    install(root, spec)
    before = snapshot(root)
    spec["contrast"]["engine"] = "edgeR"
    reuse = install(root, spec, release="two", reuse="one")["reuse"]
    assert not reuse["reused_groups"] and not reuse["unadjusted_rows"]
    after = snapshot(root)
    record = "transcriptome/cells-demo/record.json"
    for side in (before, after):
        table = side / record.replace("record.json", "differential.tsv")
        rows = csv.DictReader(table.read_text().splitlines(), delimiter="\t")
        row = next(r for r in rows if r["cell_type"] == "Alpha" and r["feature_id"] == "f01")
        assert row["status"] == "tested" and float(row["log2_fold_change"]) > 0
    view = workspace.Workspace(root / "view", workspace.build(before, after, root / "view"))
    graph = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "direction", "depends": [{"record": record, "field": "rna.differential",
            "row": {"cell_type": "Alpha", "feature_id": "f01"},
            "predicate": {"op": "gt", "column": "log2_fold_change", "value": 0}}]},
        {"id": "pathways", "depends": [{"record": record, "field": "rna.gsea", "cell_type": "Alpha"}]},
        {"id": "figure", "after": ["direction"]},
    ]}
    assert {v["action"] for v in workflow.plan(view, graph)["steps"].values()} == {"review"}


def test_specific_pathway_tracks_adjusted_probability_and_members(study):
    root, spec = study
    install(root, spec)
    old = snapshot(root)
    spec["files"]["gmt"] = "current.gmt"
    install(root, spec, "two", "one")
    path = root / "view"
    view = workspace.Workspace(path, workspace.build(old, snapshot(root), path))
    deps = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": name, "depends": [{"record": "transcriptome/cells-demo/record.json", "cell_type": "Alpha",
                                 "field": "rna.enrichment", "pathway": name}]}
        for name in ("module-one", "module-two", "stable", "unmeasured")]}
    plan = workflow.plan(view, deps)
    assert {k: step["action"] for k, step in plan["steps"].items()} == {
        "module-one": "rerun", "module-two": "rerun", "stable": "reuse", "unmeasured": "review"}
    observation, = workflow.extract(view, plan, "module-two")["observations"]
    assert observation["value"]["rows"][0]["q_value"] == pytest.approx(6/495)
    assert observation["value"]["members"] == "g05;g06;g07;g08"


def test_edger_negative_null_f_keeps_native_statistics_and_has_zero_rank():
    # Observed for a tested gene on the pinned airway counts with edgeR 4.4.2.
    rows = [dict(cell_type="bulk", gene_id=gene, log2_fold_change=lfc, statistic=f, p_value=p, status="tested")
            for gene, lfc, f, p in [("a", 1, 4, 0.1), ("b", 1.28e-4, -1.70200292681088e-7, 1.0),
                                    ("c", -1, 1, 0.4), ("d", -1, 0.25, 0.6)]]
    opts = rna_gsea.settings({"min_size": 1}, "edgeR")
    info, ranks, tests = rna_gsea.analyze(rows, {"a", "b", "c", "d"}, {"up": {"a", "b"}}, opts)
    assert [(gene, score) for _, _, gene, score in ranks] == [("a", 2), ("b", 0), ("d", -0.5), ("c", -1)]
    assert rows[1]["statistic"] < 0 and info["negative_f_zero_rank"] == 1
    assert tests[0]["es"] == 1
    rows[1]["p_value"] = 0.04
    with pytest.raises(ValueError, match="negative edgeR"):
        rna_gsea.analyze(rows, {"a", "b", "c", "d"}, {"up": {"a", "b"}}, opts)
