"""Three-valued logic, conservative citations, typed selectors and exact replay."""

import json
from itertools import product
from unittest.mock import patch

import pytest

from biomount import brief_cli, claim_index, claim_v3 as v3, claims, drift, snapshots
from biomount.projects import Project, json_bytes
from biomount.reference import chromosome
from test_claims import AF, CLASS, GENE, STARS, capture, command, isolated, rules
import test_rna as rna
import test_rna_sensitivity as sensitivity
from test_rna_sensitivity import cohort
import test_spatial_expression as spatial
from test_rna import inputs as rna_inputs
from test_spatial_expression import inputs as spatial_inputs

GAP = {"field": "criterion.PP3", "record": "gene/MISSING/record.json"}


def graph(nodes, **roots):
    return {"format": v3.FORMAT, "nodes": nodes, "claims": [{"id": k, "root": v} for k, v in roots.items()]}


def run(a, b, spec):
    _, files = v3.evaluate({"baseline": a, "current": b}, drift.compare(a, b), v3.parse(json_bytes(spec)))
    return json.loads(files["claims.json"]), files


@pytest.mark.parametrize("a,b", list(product([True, False, None], repeat=2)))
def test_kleene(a, b):
    order = [False, None, True]
    assert v3.kleene("all", [a, b]) is min([a, b], key=order.index)
    assert v3.kleene("any", [a, b]) is max([a, b], key=order.index)
    assert v3.kleene("not", [a]) is order[2-order.index(a)]


@pytest.mark.parametrize("nodes", [
    {"a": {"any": []}}, {"a": {"all": ["a"]}}, {"a": {"all": ["b", "b"]}, "b": STARS},
    {"a": {"not": "b"}, "b": {"any": ["a"]}}, {"a": {"not": "missing"}},
    {"a": {"all": ["b"], "note": "drop"}, "b": STARS}, {"a": STARS, "unused": CLASS},
    {"a": {**CLASS, "transform": "abs"}}, {"a": {**AF, "field": "gnomad.an", "value": True}},
    {"a": {**STARS, "op": "__import__"}}, {"a": {**STARS, "value": None}},
    {"a": {"not": ["b"]}, "b": STARS},
])
def test_closed_graph(nodes):
    with pytest.raises(ValueError):
        v3.parse(json_bytes(graph(nodes, claim="a")))


def test_shared_subpath_cannot_evade_depth_or_json_validation():
    nodes = {"n0": STARS, **{f"n{i}": {"not": f"n{i-1}"} for i in range(1, 65)}}
    with pytest.raises(ValueError, match="depth"):
        v3.parse(json_bytes(graph(nodes, x="n63", y="n64")))
    for raw in [b'{"a":1,"a":1}', b'{"x":NaN}', b'{"x":1e-999}', b'['*2000 + b']'*2000]:
        with pytest.raises(ValueError):
            v3.parse(raw)


def test_decision_without_complete_evidence_never_becomes_a_citation(tmp_path):
    a, b = capture(tmp_path, "one"), capture(tmp_path, "two", shifted=True)
    spec = graph({"score": STARS, "unknown": GAP, "either": {"any": ["score", "unknown"]},
                  "both": {"all": ["score", "unknown"]}, "opposite": {"not": "score"}},
                 pending="either", second="both", inverse="opposite", score="score")
    doc, files = run(a, b, spec)
    either, both, inverse, score = doc["claims"]
    assert either["logical"] == {"baseline": True, "current": None}
    assert both["logical"] == {"baseline": None, "current": False}
    assert both["witness"]["current"] == ["score"]
    assert both["unresolved"] == ["unknown"] and not both["machine_grounded"]
    assert either["status"] == both["status"] == "undetermined"
    assert inverse["status"] == "baseline_false" and score["status"] == "now_false"
    assert score["machine_grounded"] and not score["human_endorsed"]
    for side in ("baseline", "current"):
        reads = json.loads(files[f"{side}.reads.json"])
        assert set(reads["citations"]) == {"inverse", "score"}
        assert [r["delivered"] for r in reads["reads"].values()] == [1]
    graph_data = json.loads(files["dependencies.json"])
    index = tmp_path / "proof.index"
    meta = claim_index.build(graph_data, index)
    assert claim_index.Index(index, meta["index_sha256"]).query([GAP["record"]]) == [0, 1]


def test_migrate_deduplicate_dispatch_exact_files_and_replay(tmp_path, capsys):
    a, b = capture(tmp_path, "one"), capture(tmp_path, "two", shifted=True)
    raw = rules(("old", [CLASS, STARS, CLASS]), ("same", [CLASS]), ("missing", [GAP]))
    args = command(tmp_path, a, b, raw)
    assert brief_cli.main(["claim", *args, "--out", str(tmp_path / "old")]) == 0
    expected = json.loads(capsys.readouterr().out)["summary"]
    target, out = tmp_path / "v3", tmp_path / "new"
    assert brief_cli.main(["claim", "v3", "migrate", args[-1], "--out", str(target)]) == 0
    assert len(json.loads(target.read_bytes())["nodes"]) == 6
    capsys.readouterr()
    args[-1] = str(target)
    assert brief_cli.main(["claim", *args, "--out", str(out), "--fail-on", "now_false"]) == 1
    result = json.loads(capsys.readouterr().out)
    assert result["summary"] == expected
    verify = ["claim", "v3", *args, "--verify", str(out), "--expect", result["evaluation_id"]]
    assert brief_cli.main(verify) == 0
    assert brief_cli.main([*verify[:-1], "0" * 64]) == 2
    (out / "dependencies.json").write_text("{}")
    assert brief_cli.main(verify) == 2


def test_private_labels_paths_and_values(tmp_path):
    a, b = capture(tmp_path, "one", private=True), capture(tmp_path, "two", private=True, shifted=True)
    doc, files = run(a, b, graph({"secret_node": STARS}, secret_label="secret_node"))
    assert doc["redacted"] and doc["claims"][0]["status"] == "now_false"
    data = b"".join(files.values())
    for hidden in (b"secret", b"HBB", b"variation_id", b"actual"):
        assert hidden not in data


def test_count_predicate_has_af_count_context_and_absence_guard(tmp_path):
    project = Project.parse({"format": "biomount.project.v1", "name": "test", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"]})

    def snapshot(an, faf=None):
        value = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                              "refget": chromosome("GRCh38", "11").refget,
                              "vrs_id": "ga4gh:VA.fixture", "spdi": "NC_000011.10:5227001:T:A"}],
                 "population_frequency": {"reference_assembly": "GRCh38", "dataset": "gnomad_r4",
                                          "coverage": {"exome": "observed"},
                                          "exome": {"af": 0.0, "an": an, "ac": 0, "filters": [], "faf95": faf}}}
        with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else value):
            return snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])

    spec = graph({"n": {**AF, "field": "gnomad.an", "op": ">=", "value": 10000}}, enough="n")
    a = snapshot(10000)
    doc, files = run(a, snapshot(9999), spec)
    assert doc["claims"][0]["status"] == "now_false"
    assert len(json.loads(files["current.reads.json"])["citations"]["enough"]) == 3
    doc, _ = run(a, snapshot(0), spec)
    assert doc["claims"][0]["status"] == "undetermined"
    pop = graph({"p": {**AF, "field": "gnomad.faf95_popmax"}}, pop="p")
    known = snapshot(10000, {"popmax": .00009, "popmax_population": "afr"})
    for other, status in [(a, "undetermined"),
                          (snapshot(10000, {"popmax": .0001, "popmax_population": "afr"}), "now_false"),
                          (snapshot(10000, {"popmax": .0001, "popmax_population": "nfe"}), "undetermined")]:
        doc, _ = run(known, other, pop)
        assert doc["claims"][0]["status"] == status


def test_rna_workflow_predicates_use_full_adjustment_and_abs(rna_inputs):
    a = rna.freeze(rna_inputs)
    spec = graph({
        "q": {"field": "rna.differential", "record": rna.RECORD, "row": {"cell_type": "Alpha", "feature_id": "f01"},
              "predicate": {"column": "q_value", "op": "le", "value": .05}},
        "enrichment": {"field": "rna.enrichment", "record": rna.RECORD,
                       "row": {"cell_type": "Alpha", "pathway": "module-one", "direction": "up"},
                       "predicate": {"column": "q_value", "op": "lt", "value": .05}},
        "effect": {"field": "rna.differential.delta_log2_cpm", "record": rna.RECORD, "cell_type": "Alpha",
                   "engine": "permutation", "feature_id": "f01", "transform": "abs", "op": ">=", "value": 1},
        "all": {"all": ["q", "effect", "enrichment"]}}, confirmed="all")
    doc, _ = run(a, a, spec)
    assert doc["claims"][0]["status"] == "still_holds"
    assert doc["proof_tree"]["q"]["current"]["family_size"] == 12


def test_spatial_keyed_tables_use_separate_contexts(spatial_inputs):
    spatial.update(spatial_inputs, registration=spatial.REGISTERED, versions={"tissue_mask": "m1", "regions": "r1"})
    a = spatial.freeze(spatial_inputs, "v1")
    def term(field, row, col):
        return {"record": spatial.RECORD, "field": "spatial." + field, "row": row,
                "predicate": {"column": col, "op": "gt", "value": 0}}
    spec = graph({"g": term("expression", {"feature_id": "g1"}, "moran_i"),
                  "r": term("regional_expression", {"region_id": "west", "feature_id": "g1"}, "gene_umi"),
                  "xy": term("registration", {"barcode": "A"}, "registered_x"),
                  "all": {"all": ["xy", "r", "g"]}}, spatial="all")
    doc, _ = run(a, a, spec)
    assert doc["claims"][0]["status"] == "still_holds"
    assert doc["proof_tree"]["xy"]["baseline"]["actual"] == 30.25


def test_remaining_table_families_share_workflow_selectors(cohort):
    root, spec = cohort
    sensitivity.install(root, spec)
    snap = sensitivity.freeze(root)
    def term(field, row, col):
        return {"record": rna.RECORD, "field": "rna." + field, "row": row,
                "predicate": {"column": col, "op": "ge", "value": 0}}
    nodes = {"gsea": term("gsea", {"cell_type": "Alpha", "pathway": "module-one"}, "q_value"),
             "stability": term("sensitivity", {"cell_type": "Alpha", "feature_id": "f01"}, "tested"),
             "interact": term("interactions", {"comparison": "a-b", "feature_id": "f01"}, "p_value"),
             "pathway": term("interaction_gsea", {"comparison": "a-b", "pathway": "module-one"}, "q_value")}
    doc, _ = run(snap, snap, graph(nodes, **{key: key for key in nodes}))
    assert doc["summary"]["still_holds"] == 4, doc["proof_tree"]
    assert all(obs["current"]["family_size"] > 0 for obs in doc["proof_tree"].values())


def test_public_fields_and_synthetic_retraction_are_traceable(tmp_path):
    from benchmarks.report_adversarial import hybrid, retracted_derivative
    base = hybrid(tmp_path)
    changed = retracted_derivative(base, tmp_path / "synthetic")
    gene = "gene/APP/record.json"
    variant = "variant/GRCh38/21-25891784-C-T/annotation.json"
    nodes = {
        "mane": {"field": "mane.select", "record": gene, "op": "==", "value": "ENST00000346798.8"},
        "symbol": {"field": "gene.symbol", "record": gene, "op": "==", "value": "APP"},
        "vep": {"field": "vep.consequence", "record": variant, "op": "==", "value": "missense_variant"},
        "sift": {"field": "vep.sift", "record": variant, "transcript": "ENST00000346798",
                 "op": "==", "value": "tolerated(0.05)"},
        "flag": {"field": "literature.retraction", "record": "paper/1671712/record.json",
                 "pmid": "1671712", "op": "==", "value": False},
    }
    doc, _ = run(snapshots.Snapshot(base), snapshots.Snapshot(changed), graph(nodes, **{key: key for key in nodes}))
    assert doc["summary"]["still_holds"] == 4 and doc["claims"][-1]["status"] == "now_false"


def test_directional_project_effect_retained_without_overriding_predicate(tmp_path):
    from biomount.workflow import Selectors
    project = Project.parse({"format": "biomount.project.v1", "name": "direction", "assembly": "GRCh38",
                             "genes": ["HBB"], "claims": [{"id": "direction", "axis": "stars",
                             "supports": "down", "evidence": [GENE]}]})
    def freeze(tag, changed):
        capture(tmp_path, tag, shifted=changed)
        return snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])
    a, b = freeze("one", False), freeze("two", True)
    doc, files = run(a, b, graph({"lower": {**STARS, "value": 3}}, score="lower"))
    assert doc["proof_tree"]["lower"]["project_effects"] == [{"id": "direction", "effect": "WEAKENED"}]
    assert doc["claims"][0]["status"] == "still_holds"
    path = tmp_path / "baseline.reads.json"
    path.write_bytes(files["baseline.reads.json"])
    assert Selectors(a, path).selectors({"field": STARS["field"], "claim": "score"}) == [
        (GENE, "/clinvar_variants/rows/0/stars")]
