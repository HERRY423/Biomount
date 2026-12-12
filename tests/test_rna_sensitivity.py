"""Statistical and storage regressions independent of optional R and scientific Python packages."""

import csv
import json
from itertools import combinations, product
import math
from pathlib import Path
import shutil
import statistics

import pytest

from biomount import local, policy, rna_stats, server, snapshots, workflow, workspace
from biomount.config import CONFIG
from biomount.local import rna, rna_index
from biomount.projects import Project
from biomount.readset import ReadSet

SOURCE = Path(__file__).resolve().parents[1] / "examples/rna"
URL = "https://example.invalid/technical"
BASE = "transcriptome/cells-demo/"


@pytest.fixture
def cohort(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(CONFIG, "l0_snapshot", None)
    root = shutil.copytree(SOURCE, tmp_path / "source")
    spec = json.loads((root / "cells.json").read_bytes())
    spec.update(sensitivity={"leave_one_donor_out": True, "max_q": 0.05},
                interactions={"pairs": [{"id": "a-b", "left": "Alpha", "right": "Beta"}], "gsea": True},
                gsea={"min_size": 2, "max_size": 9})
    with policy.mount("offline"):
        yield root, spec


def install(root, spec, tag="one", reuse=None):
    file = root / "study.json"
    file.write_text(json.dumps(spec))
    return rna.install([file], tag, URL, reuse)


def freeze(root):
    project = json.loads((root / "project.json").read_bytes())
    project["transcriptomes"] = ["cells-demo"]
    directory = snapshots.freeze(root / "store", project=Project.parse(project))["directory"]
    snap = snapshots.Snapshot(directory)
    snap.verify()
    return snap


def test_controlled_changes_match_fresh_imports(cohort, tmp_path, monkeypatch):
    from examples.rna import reuse_audit
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    result = reuse_audit.run(tmp_path / "controlled")
    assert result["mismatched_imports"] == []
    assert result["cases"] == len(reuse_audit.CASES) >= 30
    assert result["reused_sensitivity_fits"]["permutation"] > 0
    assert 0 < result["untestable_groups"]["interactions"] < result["total_groups"]["interactions"]


def call(name="rna_differential", **args):
    response = server.call_tool(name, {"study": "cells-demo", **args}, None)
    assert not response.get("isError"), response
    return response["structuredContent"]


def rows(tables, name):
    return list(csv.DictReader(tables[name + ".tsv"].splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE))


def test_omissions_recompute_the_filter_and_omit_whole_donors(cohort):
    root, spec = cohort
    spec["contrast"]["min_donors"] = 4
    obj = rna.project(spec, root)
    tables = obj["_tables"]
    beta = obj["sensitivity"]["groups"]["Beta"]
    assert [g["summary"]["status"] for g in beta["fits"]].count("insufficient_donors") == 4
    assert {r["status"] for r in rows(tables, "stability") if r["cell_type"] == "Beta"} == {"incomplete"}
    assert all(r["direction_retained"] == "" for r in rows(tables, "stability") if r["cell_type"] == "Beta")
    missing = [r for r in rows(tables, "leave-one-out") if r["status"] == "insufficient_donors"]
    assert missing and all(not r["q_value"] and not r["passes"] for r in missing)
    samples = root / "samples.tsv"
    header, *data = samples.read_text().splitlines()
    samples.write_text(header + "\n" + "".join(f"{r.split()[0]}\td{i % 5}\t{r.split()[2]}\n" for i, r in enumerate(data)))
    spec["contrast"].update(paired=True, min_donors=3)
    obj = rna.project(spec, root)
    alpha = obj["sensitivity"]["groups"]["Alpha"]
    assert len(alpha["fits"]) == 6
    assert all(f["summary"]["n_numerator"] == f["summary"]["n_denominator"] == 4 for f in alpha["fits"][1:])
    pair = obj["interactions"]["groups"]["a-b"]
    assert pair["n_numerator"] == pair["n_denominator"] == 4 and pair["permutations"] == 16
    assert pair["incomplete_pairs"] == 1
    _check_interaction(obj["_tables"], paired=True)


def _check_interaction(tables, paired):
    libraries = rows(tables, "libraries")
    counts = next(r for r in rows(tables, "counts") if r["feature_id"] == "f01")
    data = {(r["donor_id"], r["condition"], r["cell_type"]): math.log2(
        1 + 1e6*int(counts[r["library_id"]])/int(r["total_counts"])) for r in libraries if r["status"] == "ok"}
    values = [{d: v-data[d, c, "Beta"] for (d, c, cell), v in data.items() if c == arm and cell == "Alpha"
               and (d, c, "Beta") in data} for arm in ("B", "A")]
    common = set.intersection(*map(set, values))
    a, b = ([arm[d] for d in sorted(common if paired else arm)] for arm in values)
    observed = statistics.mean(a) - statistics.mean(b)
    if paired:
        diff = [x-y for x, y in zip(a, b)]
        null = [statistics.mean(v*s for v, s in zip(diff, labels)) for labels in product((-1, 1), repeat=len(diff))]
        se = statistics.stdev(diff) / math.sqrt(len(diff))
    else:
        null = [statistics.mean(selected)-(sum(a+b)-sum(selected))/len(b) for selected in combinations(a+b, len(a))]
        se = math.sqrt(statistics.variance(a)/len(a)+statistics.variance(b)/len(b))
    expected_p = sum(abs(v) >= abs(observed)-1e-10 for v in null)/len(null)
    first = next(r for r in rows(tables, "interactions") if r["feature_id"] == "f01")
    assert float(first["delta_delta_log2_cpm"]) == pytest.approx(observed)
    assert float(first["p_value"]) == expected_p
    assert float(first["se"]) == pytest.approx(se)


def test_interaction_rank_and_reuse_are_separate_from_within_type_results(cohort, monkeypatch):
    root, spec = cohort
    install(root, spec)
    before = freeze(root)
    _, tables = rna.study("cells-demo", "GRCh38")
    _check_interaction(tables, paired=False)
    first = call(analysis="interactions", comparison="a-b", gene="SYN01")["results"][0]
    assert first["delta_delta_log2_cpm"] != call(gene="SYN01", cell_type="Alpha")["results"][0]["delta_log2_cpm"]
    assert call("pathway_enrichment", method="interaction-gsea", comparison="a-b")["total_matches"] == 4
    assert call(analysis="methods", engine="permutation", cell_type="Beta")["total_matches"] == 12
    assert call(analysis="stability", gene="f01")["total_matches"] == 2
    omit = call(analysis="leave-one-out", cell_type="Alpha")["results"][0]["omitted_donor"]
    assert call(analysis="leave-one-out", omitted_donor=omit, cell_type="Alpha")["total_matches"] == 12
    reads = ReadSet(before, root / "reads.json")
    key = {"comparison": "a-b", "feature_id": "f01"}
    reads.deliver(BASE + "interactions.tsv", len, row=key, column="p_value")
    reads.cite(BASE + "interactions.tsv", None, "pair", row=key, column="p_value")
    spec["files"]["gmt"] = "current.gmt"
    expected = rna.project(spec, root)
    with monkeypatch.context() as m:
        m.setattr(rna_stats, "differential", lambda *args: pytest.fail("unchanged method refitted"))
        reused = install(root, spec, "two", "one")["reuse"]
        assert reused["reused_groups"] == {"differential": 2, "sensitivity": 2, "interactions": 1}
        assert reused["unadjusted_rows"]["interaction_gsea"] == 3
    with local.pin_releases({}):
        assert dict(rna.study("cells-demo", "GRCh38")[1]) == expected["_tables"]
    now = freeze(root)
    view = workspace.Workspace(root / "view", workspace.build(before.root, now.root, root / "view"))
    graph = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "i", "depends": [{"claim": "pair", "field": "rna.interactions"}]},
        {"id": "gs", "depends": [{"record": BASE+"record.json", "field": "rna.interaction_gsea",
                                  "row": {"comparison": "a-b", "pathway": "module-one"}}]},
        {"id": "s", "depends": [{"record": BASE+"record.json", "field": "rna.sensitivity",
                                 "row": {"cell_type": "Alpha", "feature_id": "f01"}, "column": "passes"}]}]}
    plan = workflow.plan(view, graph, reads.path)
    assert {k: v["action"] for k, v in plan["steps"].items()} == {"i": "reuse", "s": "reuse", "gs": "rerun"}
    assert workflow.extract(view, plan, "gs")["observations"][0]["value"]["comparison"] == "a-b"


@pytest.mark.parametrize("invalid", [
    {"sensitivity": {}}, {"sensitivity": {"methods": ["permutation", "permutation"]}},
    {"sensitivity": {"max_q": 2, "leave_one_donor_out": True}},
    {"sensitivity": {"leave_one_donor_out": 1}}, {"interactions": {"pairs": []}},
    {"interactions": {"pairs": [{"id": "x", "left": "Beta", "right": "Beta"}]}},
    {"interactions": {"pairs": [{"id": "x", "left": "Beta", "right": "missing"}]}},
    {"interactions": {"pairs": [{"id": "a", "left": "Alpha", "right": "Beta"},
                                 {"id": "b", "left": "Beta", "right": "Alpha"}]}}])
def test_invalid_statistical_contracts(cohort, invalid):
    root, spec = cohort
    with pytest.raises(ValueError):
        rna.project({**spec, **invalid}, root)


def test_confounded_batch_and_donor_floor_are_not_negative_tests(cohort):
    root, spec = cohort
    samples = root / "samples.tsv"
    header, *data = samples.read_text().splitlines()
    samples.write_text(header + "\tbatch\n" + "".join(r+"\t"+r.split()[-1]+"\n" for r in data))
    obj = rna.project(spec, root)
    assert obj["interactions"]["groups"]["a-b"]["status"] == "confounded_design"
    assert obj["interaction_gsea"]["tested"] == 0
    assert all(r["q_value"] == "" for r in rows(obj["_tables"], "interactions"))
    spec["contrast"]["min_donors"] = 6
    assert rna.project(spec, root)["interactions"]["groups"]["a-b"]["status"] == "insufficient_donors"


def test_indexed_panels_do_not_decode_large_tables_and_preserve_paging(cohort, monkeypatch):
    root, spec = cohort
    install(root, spec)
    ds = local.load("rna-studies", "one")
    local.verify(ds)
    original = rna_index.Tables.__getitem__

    def guard(self, name):
        assert name == "libraries.tsv"
        return original(self, name)

    with monkeypatch.context() as m:
        m.setattr(rna_index.Tables, "__getitem__", guard)
        wanted = ["f01", "SYN04", "f11"]
        for name in ("rna_differential", "rna_expression"):
            values = call(name, genes=wanted)
            assert values["results"] == [r for r in call(name, limit=1000)["results"]
                                         if r["feature_id"] in ("f01", "f04", "f11")]
            for start, size in ((0, 1), (2, 5), (15, 19), (100, 10)):
                page = call(name, genes=wanted, offset=start, limit=size)
                assert page["results"] == values["results"][start:start+size]
                assert page["total_matches"] == len(values["results"])
        assert call("rna_expression", genes=wanted, cell_type="Beta", limit=1)["next_offset"] == 1
    for opts in (dict(genes=[]), dict(genes=["f01", "SYN01"]), dict(gene="f01", genes=["f02"]),
                 dict(genes=["f01", "not-available"]), dict(analysis="primary", comparison="a-b")):
        assert server.call_tool("rna_differential", {"study": "cells-demo", **opts}, None)["isError"]
    with ds.index.open("ab") as out:
        out.write(b"changed")
    with pytest.raises(ValueError, match="index digest"):
        rna.study("cells-demo", "GRCh38")


def test_sparse_blocks_validate_before_aggregation(tmp_path):
    np = pytest.importorskip("numpy")
    h5py = pytest.importorskip("h5py")
    from biomount.local import arrays
    with h5py.File(tmp_path / "a.h5", "w") as f:
        dense = f.create_dataset("dense", data=[[1, 0, 2], [0, 3, 0]])
        dense.attrs["encoding-type"] = "array"
        expected = [(0, 0, 1), (1, 1, 3), (2, 0, 2)]
        assert sorted(arrays.entries(dense, 2, 3)) == expected
        for name, indices, ptr, values in [("csr_matrix", [0, 2, 1], [0, 2, 3], [1, 2, 3]),
                                           ("csc_matrix", [0, 1, 0], [0, 1, 2, 3], [1, 3, 2])]:
            matrix = f.create_group(name)
            matrix.attrs.update({"encoding-type": name, "shape": [2, 3]})
            matrix["indptr"], matrix["indices"], matrix["data"] = ptr, indices, np.asarray(values, dtype=float)
            assert sorted(arrays.entries(matrix, 2, 3)) == expected
            matrix["data"][0] = 1.2
            with pytest.raises(ValueError, match="raw"):
                list(arrays.entries(matrix, 2, 3))
            matrix["data"][0] = 1
            matrix["indptr"][-1] = 2
            with pytest.raises(ValueError, match="pointers"):
                list(arrays.entries(matrix, 2, 3))
            matrix["indptr"][-1] = 3
            if name == "csr_matrix":
                matrix["indices"][1] = 0
                with pytest.raises(ValueError, match="duplicate"):
                    list(arrays.entries(matrix, 2, 3))


def test_omitting_the_only_paired_donor_preserves_unavailable_results(cohort):
    root, spec = cohort
    spec["contrast"]["paired"] = True
    path = root / "samples.tsv"
    header, *lines = path.read_text().splitlines()
    path.write_text(header + "\n" + "".join(row.split("\t")[0] + "\tonly\t" + row[-1] + "\n" for row in lines))
    result = rna.project(spec, root)
    assert result["differential"]["tested"] == result["interactions"]["tested"] == 0
    for group in result["sensitivity"]["groups"].values():
        assert group["status"] == "no_common_coverage"
        assert [fit["summary"]["n_denominator"] for fit in group["fits"]] == [1, 0]
    omitted = rows(result["_tables"], "leave-one-out")
    assert len(omitted) == 24
    assert all(r["status"] == "insufficient_donors" and not r["q_value"] for r in omitted)


def test_reuse_does_not_materialize_whole_result_tables(cohort, monkeypatch):
    root, spec = cohort
    install(root, spec)
    baseline = rna.project(spec, root)
    get = rna_index.Tables.__getitem__

    def guard(self, name):
        assert name == "gene_sets.tsv", f"unexpected full read: {name}"
        return get(self, name)

    with monkeypatch.context() as m:
        m.setattr(rna_index.Tables, "__getitem__", guard)
        status = install(root, spec, "two", "one")["reuse"]
    assert status["reused_groups"] == {"differential": 2, "gsea": 2, "sensitivity": 2, "interactions": 1}
    assert json.loads((CONFIG.data_dir / "rna-studies/two/source.json").read_bytes()) == [baseline]


def test_fit_inputs_exclude_reporting_threshold_and_omitted_donor(cohort, monkeypatch):
    root, spec = cohort
    install(root, spec)
    spec["sensitivity"]["max_q"] = 0.3
    full = rna.project(spec, root)
    with monkeypatch.context() as m:
        m.setattr(rna_stats, "differential", lambda *args, **kw: pytest.fail("threshold change refitted a donor model"))
        receipt = install(root, spec, "threshold", "one")["reuse"]
        assert receipt["reused_sensitivity_fits"] == {"permutation": 19}
    assert json.loads((CONFIG.data_dir / "rna-studies/threshold/source.json").read_bytes()) == [full]
    matrix = root / "cells-counts.tsv"
    matrix.write_text(matrix.read_text().replace("f01\tSYN01\t6\t6", "f01\tSYN01\t80\t6"))
    reference = rna.project(spec, root)
    receipt = install(root, spec, "changed", "threshold")["reuse"]
    assert receipt["reused_sensitivity_fits"] == {"permutation": 1}
    assert receipt["reused_groups"]["sensitivity"] == 1
    assert json.loads((CONFIG.data_dir / "rna-studies/changed/source.json").read_bytes()) == [reference]
