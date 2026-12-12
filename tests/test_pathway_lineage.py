"""Native releases, row delivery and differential/GSEA family boundaries."""

import csv
import io
import json
from pathlib import Path

import pytest

from biomount import impact, local, policy, rna_gsea, rna_stats, row_evidence, snapshots, workflow
from biomount.config import CONFIG
from biomount.local import pathways, rna
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from examples.rna.release_demo import STUDY, TERM, URL, dependencies, gap, inputs, save

ROW = {"cell_type": "Alpha", "pathway": TERM}
RECORD = STUDY + "record.json"
TABLE = STUDY + "gsea.tsv"


def install(root, name="reactome", release="b", file="reactome-b.tsv", complete=True):
    return local._install(name, release, root / file, URL + name, None, False, complete)


@pytest.fixture
def study(tmp_path, monkeypatch):
    for key in ("hgnc_tsv", "l0_snapshot", "clinvar_index"):
        monkeypatch.setattr(CONFIG, key, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    root = tmp_path / "inputs"
    spec = inputs(root)
    with policy.mount("offline"):
        install(root, "ensembl-map", "a", "ensembl.tsv")
        install(root, "reactome", "a", "reactome-a.tsv")
        yield root, spec


def register(study, private=False):
    root, spec = study
    save(root / "study.json", spec)
    rna.install([root / "study.json"], "one", URL)
    project = json.loads((root / "project.json").read_bytes())
    if private:
        project["sample_derived"] = ["transcriptomes"]
    snap = snapshots.Snapshot(snapshots.freeze(root.parent / "store", project=Project.parse(project))["directory"])
    reads = ReadSet(snap, root / "reads.json")
    reads.deliver(TABLE, len, row=ROW, column="q_value")
    reads.cite(TABLE, None, "figure-2a", row=ROW, column="q_value")
    save(root / "graph.json", dependencies())
    (root / "figure-2a.svg").write_text("registered graphic")
    impact.register("demo", snapshot=snap.root, dependencies=root / "graph.json", artifacts_root=root, read_set=reads.path)
    return reads


def event():
    status = impact.process("demo", sync=True, replay=True)
    return impact.ImpactView(status["events"][-1]["directory"])


def plan(view):
    return json.loads(view.read("plan.json")[1])


def test_candidate_adoption_matches_full_analysis_and_scoped_reuse(study, monkeypatch):
    root, spec = study
    reads = register(study)
    install(root)
    spec["pathway_recipe"]["releases"]["reactome"] = "b"
    full = rna.project(spec, root)
    assert local.active_versions()["rna-studies"] == "one"
    calls = []
    original = rna_gsea._null

    def profile(weights, size, settings):
        calls.append(size)
        return original(weights, size, settings)

    monkeypatch.setattr(rna_stats, "differential", lambda *args: pytest.fail("source update refitted a donor model"))
    monkeypatch.setattr(rna_gsea, "_null", profile)
    result = event()
    assert calls == [4, 4]  # Only the changed term, once per cell type.
    assert result.manifest["tracking"] == {"cells-demo": "candidate"}
    assert b"ENSG90000000004\tremoved" in result.read("derivations/cells-demo/membership.diff.tsv")[1]
    assert b"Ensembl" in result.read("sources/cells-demo/ensembl-map/manifest.json")[1]
    assert b"true`" in result.read("review/by-claim/figure-2a.md")[1]
    assert b"BH family" in result.read("review/by-output/figure-2a.svg.md")[1]
    assert b"../by-output/figure-2a.svg.md" in result.read("review/by-claim/figure-2a.md")[1]
    assert b"../by-claim/figure-2a.md" in result.read("review/by-output/figure-2a.svg.md")[1]
    path = "derivations/cells-demo/statistics.diff.tsv"
    assert path.encode() in result.read("review/by-output/figure-2a.svg.md")[1]
    diffs = list(csv.DictReader(io.StringIO(result.read(path)[1].decode()), delimiter="\t"))
    assert {row["against"] for row in diffs} == {"baseline", "previous"}
    group = {r["pathway"]: r for r in diffs if r["method"] == "gsea" and r["cell_type"] == "Alpha"}
    assert group[TERM]["change"] == "adjusted_q_only" and group[TERM]["before_p"] == group[TERM]["after_p"]
    assert group["R-HSA-90000001"]["change"] == "raw_p"
    p = plan(result)
    assert {k for k, v in p["steps"].items() if v["action"] == "rerun"} == {
        "figure", "primary", "all-pathways", "beta-pathways"}
    assert p["steps"]["secondary"]["action"] == p["steps"]["raw-p"]["action"] == "reuse"
    d = p["steps"]["primary"]["evidence"][0]
    assert d["family_changed"] and not d["context_changed"] and d["baseline_pass"] and not d["current_pass"]
    assert d["before"] == pytest.approx(0.0064102564) and d["after"] == pytest.approx(0.01282051282)
    o, = workflow.extract(result.inner, p, "primary")["observations"]
    assert o["passed"] is False and o["value"] == d["after"] and o["selector"]["row"] == ROW
    with local.pin_releases({}):
        assert rna.study("cells-demo", "GRCh38")[1]["gsea.tsv"].encode() == reads.snapshot.read(TABLE)[1]
    for name, data in full["_tables"].items():
        if name != "summary.md":
            assert data.encode() == result.inner.snapshots["current"].read(STUDY + name)[1]
    assert rna.refresh("one", "two", URL)["refreshed"] == ["cells-demo"]
    local.verify(local.load("rna-studies", "two"))
    assert json.loads((CONFIG.data_dir / "rna-studies/two/source.json").read_bytes()) == [full]
    assert event().manifest["tracking"] == {"cells-demo": "accepted"}
    with pytest.raises(ValueError, match="active RNA"):
        rna.refresh("one", "three", URL)


def test_pinning_and_incomplete_new_data(study):
    root, spec = study
    spec["pathway_recipe"]["mode"] = "pinned"
    reads = register(study)
    install(root, complete=False)
    view = event()
    assert view.manifest["tracking"] == {"cells-demo": "pinned"} and view.manifest["actions"] == {"reuse": 8}
    assert reads.snapshot.read(RECORD)[1] == view.inner.snapshots["current"].read(RECORD)[1]
    with pytest.raises(ValueError, match="no tracked"):
        rna.refresh("one", "two", URL)


def test_blocked_release_never_justifies_reuse(study):
    root, _ = study
    register(study)
    install(root, complete=False)
    result = event()
    assert result.manifest["tracking"] == {"cells-demo": "blocked"}
    assert result.manifest["actions"] == {"reuse": 2, "review": 6}
    assert b"incomplete release declaration" in result.read("review/unresolved.tsv")[1]
    assert json.loads(result.read("sources/cells-demo/reactome/attempted.json")[1])["release"] == "b"
    assert json.loads(result.read("sources/cells-demo/reactome/manifest.json")[1])["release"] == "a"
    assert "derivations/cells-demo/statistics.diff.tsv" not in result.views
    with pytest.raises(ValueError, match="incomplete"):
        rna.refresh("one", "two", URL)
    assert local.active_versions()["rna-studies"] == "one"
    local._select("reactome", local.load("reactome", "a"))
    assert event().manifest["actions"] == {"reuse": 8}


def test_unresolved_annotation_does_not_invalidate_stability_or_interaction(study):
    root, spec = study
    spec["sensitivity"] = {"leave_one_donor_out": True}
    spec["interactions"] = {"pairs": [{"id": "a-b", "left": "Alpha", "right": "Beta"}], "gsea": True}
    register(study)
    install(root, complete=False)
    result = event()
    deps = {
        "stability": {"field": "rna.sensitivity", "cell_type": "Alpha"},
        "passes": {"field": "rna.sensitivity", "row": {"cell_type": "Alpha", "feature_id": "f01"},
                   "column": "passes"},
        "gene": {"field": "rna.interactions", "row": {"comparison": "a-b", "feature_id": "f01"},
                 "column": "q_value"},
        "pathway": {"field": "rna.interaction_gsea", "row": {"comparison": "a-b", "pathway": TERM},
                    "column": "q_value"},
    }
    graph = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": name, "depends": [{"record": RECORD, **dep}]} for name, dep in deps.items()
    ]}
    steps = workflow.plan(result.inner, graph)["steps"]
    assert {k: v["action"] for k, v in steps.items()} == {
        "stability": "reuse", "passes": "reuse", "gene": "reuse", "pathway": "review"}


def test_register_with_older_tracked_sources_immediately_shows_pending(study):
    from biomount import workspace
    root, _ = study
    install(root)
    reads = register(study)
    result = impact.process("demo", replay=True)
    assert result["pending"] == 0 and result["events"] == []
    assert result["tracking"] == {"cells-demo": "pending"}
    snap = reads.snapshot
    dest = root.parent / "ordinary"
    w = workspace.Workspace(dest, workspace.build(snap.root, snap.root, dest))
    plan_at_registration = workflow.plan(w, dependencies(), reads.path)
    assert plan_at_registration["steps"]["primary"]["action"] == "review"
    assert plan_at_registration["steps"]["alpha"]["action"] == "reuse"
    assert rna.refresh("one", "two", URL)["refreshed"] == ["cells-demo"]
    assert event().manifest["tracking"] == {"cells-demo": "accepted"}
    assert impact.process("demo")["tracking"] == {"cells-demo": "accepted"}


def test_annotation_evidence_duplicates_and_corrupt_audits(study):
    root, _ = study
    path = root / "reactome-b.tsv"
    path.write_text(path.read_text() + path.read_text().splitlines(keepends=True)[0])
    register(study)
    install(root)
    current = event().inner.snapshots["current"]
    r = json.loads(current.read(RECORD)[1])
    recipe = r["derivation"]["recipe"]
    files = {k: current.read(STUDY + k)[1] for k in pathways.VIEWS}
    assert sum(recipe["annotation_counts"].values()) == len(files["members.tsv"].splitlines()) - 1
    gene_sets = current.read(STUDY + "gene_sets.tsv")[1]
    recipe["members"] += 1
    files["recipe.json"] = json_bytes(recipe)
    with pytest.raises(ValueError, match="membership counts"):
        pathways.verify_projection(r, files, gene_sets, current.manifest["release_lock"])
    recipe["members"] -= 1
    files["members.tsv"] = files["members.tsv"].replace(b"\tincluded\n", b"\tfiltered\n", 1)
    recipe["audit_sha256"] = snapshots.digest(files["members.tsv"])
    files["recipe.json"] = json_bytes(recipe)
    with pytest.raises(ValueError, match="annotation audit"):
        pathways.verify_projection(r, files, gene_sets, current.manifest["release_lock"])


def test_go_filter_negation_ambiguity_and_ensembl_reactivation(study):
    root, spec = study
    def annotations(indices):
        rows = ["!gaf-version: 2.2"]
        for i in indices:
            rows.append("\t".join(["UniProtKB", f"P9000{i}", "SY", ("NOT|" if i == 4 else "") + "involved_in",
                                   "GO:0000001", "PMID:1", "IEA" if i == 5 else "EXP", "", "P", "", "",
                                   "protein", "taxon:9606", "20220101", "synthetic", "", ""]))
        (root / "go.gaf").write_text("\n".join(rows) + "\n")

    annotations([1, 2, 3, 4, 5])
    install(root, "go-annotations", "a", "go.gaf")
    spec["pathway_recipe"]["releases"]["go-annotations"] = "a"
    spec["pathway_recipe"]["evidence"]["go-annotations"] = ["EXP"]
    reads = register(study)
    recipe = json.loads(reads.snapshot.read(STUDY + "recipe.json")[1])
    assert recipe["annotation_counts"] == {"included": 15, "negated": 1, "filtered": 1}
    annotations([1, 2, 6, 4, 5])
    install(root, "go-annotations", "b", "go.gaf")
    view = event()
    assert b"GO:0000001\tENSG90000000006\tadded" in view.read("derivations/cells-demo/membership.diff.tsv")[1]
    path = root / "ensembl.tsv"
    original = path.read_text()
    path.write_text(original.replace("P90006\tENSG90000000006", "P90006\tENSG90000000012"))
    install(root, "ensembl-map", "b", "ensembl.tsv")
    view = event()
    assert b"GO:0000001\tENSG90000000012\tadded" in view.read("derivations/cells-demo/membership.diff.tsv")[1]
    path.write_text(original + "P90006\tENSG90000000012\tGRCh38\n")
    install(root, "ensembl-map", "ambiguous", "ensembl.tsv")
    blocked = event()
    assert blocked.manifest["tracking"]["cells-demo"] == "blocked"
    problem = STUDY + "mapping-issues.tsv"
    assert b"P90006" in blocked.inner.snapshots["current"].read(problem)[1]
    assert problem.encode() in blocked.read("review/tracking.tsv")[1]
    assert problem.encode() in blocked.read("review/by-claim/figure-2a.md")[1]
    assert b"ambiguous" in blocked.read("sources/cells-demo/ensembl-map/attempted.json")[1]
    spec["pathway_recipe"]["releases"]["ensembl-map"] = "ambiguous"
    with pytest.raises(pathways.Unresolved, match="ambiguous"):
        rna.project(spec, root)
    spec["pathway_recipe"]["unmapped"] = "exclude"
    assert "\tambiguous\n" in rna.project(spec, root)["_tables"]["members.tsv"]


def test_local_coverage_and_reordered_rows(study):
    root, spec = study
    reads = register(study)
    gap(root)
    reuse = rna.install([root / "study.json"], "gap", URL, reuse="one")["reuse"]
    assert reuse["reused_groups"] == {"differential": 1, "gsea": 1}
    result = event()
    assert {k for k, v in plan(result)["steps"].items() if v["action"] == "review"} == {
        "all-pathways", "beta", "beta-pathways"}
    full = rna.project(spec, root)
    for name, data in full["_tables"].items():
        assert data.encode() == result.inner.snapshots["current"].read(STUDY + name)[1]
    snap = reads.snapshot
    rec = json.loads(snap.read(RECORD)[1])
    lines = snap.read(TABLE)[1].splitlines(keepends=True)
    selector = row_evidence.selector("rna.gsea", ROW, "q_value")
    old = row_evidence.resolve(snap, RECORD, rec, selector)

    def resolve(body):
        raw = b"".join([lines[0], *body])
        (snap.root / TABLE).write_bytes(raw)
        rec["tables_sha256"]["gsea.tsv"] = snapshots.digest(raw)
        snap.files[TABLE].update(sha256=snapshots.digest(raw), size=len(raw))
        return row_evidence.resolve(snap, RECORD, rec, selector)

    assert row_evidence.decision(resolve(lines[:0:-1]), None) == row_evidence.decision(old, None)
    with pytest.raises(ValueError, match="duplicate"):
        resolve(lines[1:] + lines[1:2])
    with pytest.raises(ValueError, match="incomplete"):
        resolve(lines[1:-1])
    with pytest.raises(ValueError, match="unexpected biological"):
        resolve([line.replace(b"R-HSA-90000001", b"R-HSA-99999999") for line in lines[1:]])
    forged = []
    for line in lines[1:]:
        values = line.split(b"\t")
        if values[:2] == [b"Alpha", TERM.encode()]:
            values[lines[0].split(b"\t").index(b"q_value")] = b"0.5"
        forged.append(b"\t".join(values))
    with pytest.raises(ValueError, match="BH adjustment"):
        resolve(forged)


def test_private_row_citations_and_pages(study):
    from biomount import impact_bundle
    root, _ = study
    reads = register(study, private=True)
    assert "Alpha" not in reads.path.read_text() and TERM not in reads.path.read_text()
    assert reads.verified()["citations"]
    install(root)
    result = event()
    assert result.manifest["affected_claims"] == 1
    for name in result.views:
        raw = result.read(name)[1].decode()
        for label in ("cells-demo", "Alpha", TERM, "figure-2a", "0.006410"):
            assert label not in raw + name
    p = plan(result)
    step = next(k for k, s in p["steps"].items() if s["evidence"][0].get("reason") == "predicate changed")
    assert workflow.extract(result.inner, p, step)["observations"][0]["value"] == "recorded"
    package = root.parent / "private"
    exported = impact_bundle.export("demo", package, include_artifacts=True)
    query = impact_bundle.verify(package, exported["bundle_id"], output="figure-2a.svg")
    hit, = query["events"][0]["matches"]
    assert hit["detail"].startswith("review/by-output/")
    assert "figure-2a" not in json.dumps(hit) + (package / "README.md").read_text()


def test_equal_adjusted_values_cannot_substitute_for_the_cited_pathway(study):
    reads = register(study)
    other = {**ROW, "pathway": "R-HSA-90000001"}
    with pytest.raises(ValueError, match="complete delivered"):
        reads.cite(TABLE, None, "other-claim", row=other, column="q_value")
    first, = reads.verified()["citations"]["figure-2a"]
    second = reads.deliver(TABLE, len, row=other, column="q_value")
    reads.cite(TABLE, None, "other-claim", row=other, column="q_value")
    value = reads.verified()
    a, b = (value["reads"][key]["selection"] for key in (first, second))
    assert a["payload_sha256"] == b["payload_sha256"] and a["family_sha256"] == b["family_sha256"]
    assert a["row_sha256"] != b["row_sha256"] and first != second
    assert value["citations"] == {"figure-2a": [first], "other-claim": [second]}
    a["selector"] = b["selector"]
    with pytest.raises(ValueError, match="receipt mismatch"):
        reads.verified(json_bytes(value))


def test_receipts_never_splice_ranges_across_rows_or_columns(study):
    root, _ = study
    verified = register(study)
    reads = ReadSet(verified.snapshot, root / "partial.json")
    reads.deliver(TABLE, len, row=ROW, column="q_value", end=3)
    reads.deliver(TABLE, len, row={**ROW, "cell_type": "Beta"}, column="q_value", start=3)
    reads.deliver(TABLE, len, row=ROW, column="p_value", start=3)
    with pytest.raises(ValueError, match="complete"):
        reads.cite(TABLE, None, "row", row=ROW, column="q_value")
    reads.deliver(TABLE, len, row=ROW, column="q_value", start=3)
    reads.cite(TABLE, None, "row", row=ROW, column="q_value")
    value = reads.verified()
    assert len(value["citations"]["row"]) == 2
    first = value["reads"][value["citations"]["row"][0]]["selection"]
    first["column"] = "p_value"
    with pytest.raises(ValueError, match="mismatch"):
        reads.verified(json_bytes(value))
    with pytest.raises(ValueError, match="column"):
        row_evidence.selection_for({"field": "rna.gsea", "column": "nes"}, first["selector"])


def test_unrelated_event_preserves_pending_candidate_identical_to_fresh_freeze(study, monkeypatch):
    root, spec = study
    register(study)
    install(root)
    first = event()
    assert first.manifest["tracking"] == {"cells-demo": "candidate"}
    (root / "genes.tsv").write_text("symbol\tname\thgnc_id\tentrez_id\tensembl_gene_id\tprev_symbol\tuniprot_ids\n"
                                    "HBB\tHemoglobin beta\tHGNC:4827\t3043\tENSG00000244734\tOLDHB\tP68871\n")
    install(root, "hgnc", "a", "genes.tsv", complete=False)
    with monkeypatch.context() as m:
        m.setattr(pathways, "refresh", lambda *a, **kw: pytest.fail("unrelated event rebuilt a candidate"))
        second = event()
    fresh = impact._freeze(root.parent / "check", Project.load(root / "project.json"),
                           local.updates.current()[1], candidate=True)
    assert fresh.id == second.inner.snapshots["current"].id
    assert second.manifest["event_material"] == 0 and second.manifest["tracking"] == first.manifest["tracking"]


def test_returned_outputs_bound_to_exact_event_and_portable_receipt(study, tmp_path, monkeypatch, capsys):
    from biomount.__main__ import main
    from biomount import impact_bundle, workflow_runs
    root, _ = study
    register(study)
    install(root)
    view = event()
    value = plan(view)
    proof = tmp_path / "return"
    results = proof / "steps"
    results.mkdir(parents=True)
    for group in value["execution_groups"]:
        for key in group:
            save(results / (key + ".json"), workflow.extract(view.inner, value, key, results))
    program = proof / "render.py"
    program.write_text("# synthetic producer\n")
    (proof / "figure-2a.svg").write_text("<svg/>")
    args = dict(plan=view.root / "plan.json", steps_dir=results, engine="fixture", engine_version="1.0", program=program)
    run = tmp_path / "receipt"
    info = workflow_runs.capture(view.inner, out=run, **args, artifact=["figure=figure-2a.svg"], artifacts_root=proof)
    assert info["impact_id"] == view.id
    assert info["summary"] == {"reuse": 4, "outputs_checked": 1, "evidence_checked": 3}
    assert info["steps"]["figure"]["outputs"]["figure-2a.svg"] == snapshots.digest(b"<svg/>")
    assert workflow_runs.verify(view.inner, run, info["id"], program)["id"] == info["id"]
    program.write_text("# another version\n")
    with pytest.raises(ValueError, match="program_sha256"):
        workflow_runs.verify(view.inner, run, program=program)
    package = tmp_path / "offline"
    exported = impact_bundle.export("demo", package, include_artifacts=True, run=[run])
    assert exported["runs"] == {info["id"]: view.id}
    index = (package / "README.md").read_text()
    assert "(artifacts/figure-2a.svg)" in index
    assert f'(runs/{info["id"]}/outputs/figure/figure-2a.svg)' in index
    with monkeypatch.context() as m:
        m.setattr(CONFIG, "data_dir", tmp_path / "no-registry")
        for kind, label in (("claim", "figure-2a"), ("output", "figure-2a.svg")):
            assert main(["impact", "trace", "--bundle", str(package), "--expect", exported["bundle_id"],
                         "--" + kind, label]) == 0
            entry, = json.loads(capsys.readouterr().out)["events"]
            row, = entry["matches"]
            assert row["detail"] == f"review/by-{kind}/{label}.md"
            assert (Path(entry["directory"]) / row["detail"]).is_file()
        assert not CONFIG.data_dir.exists()
    (run / "outputs/figure/figure-2a.svg").write_bytes(b"altered")
    with pytest.raises(ValueError, match="output digests"):
        workflow_runs.verify(view.inner, run)
    # The new output is independently copied, the registered artifact remains untouched.
    assert (package / "artifacts/figure-2a.svg").read_text() == "registered graphic"
    assert impact_bundle.verify(package, exported["bundle_id"])["runs"] == exported["runs"]
    (package / "runs" / info["id"] / "steps/primary.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="digest"):
        impact_bundle.verify(package)
    with pytest.raises(ValueError, match="unbound artifact"):
        workflow_runs.capture(view.inner, out=tmp_path / "unbound", **args, artifact=["primary=figure-2a.svg"], artifacts_root=proof)
    (results / "primary.json").unlink()
    with pytest.raises(ValueError, match="missing expected"):
        workflow_runs.capture(view.inner, out=tmp_path / "incomplete", **args)
    with pytest.raises(ValueError, match="log digest"):
        workflow_runs.capture(view.inner, out=tmp_path / "broken", exit_code=1, **args)
    log = proof / "engine.log"
    log.write_text("interrupted")
    failed = workflow_runs.capture(view.inner, out=tmp_path / "failed", exit_code=1, log=log, **args)
    assert failed["summary"]["not_returned"] == 1 and failed["runtime"]["exit_code"] == 1
    assert not (tmp_path / "failed" / "engine.log").exists()
    assert workflow_runs.verify(view.inner, tmp_path / "failed", log=log) == failed


def test_run_rejects_resealed_wrong_plan_and_forged_ancestors(study, tmp_path):
    from biomount import workflow_runs
    root, _ = study
    register(study)
    install(root)
    view = event()
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "source", "depends": [{"record": RECORD, "field": "rna.gsea"}]},
        {"id": "child", "after": ["source"]}, {"id": "grandchild", "after": ["child"]}]}
    result = workflow.plan(view.inner, spec)
    save(tmp_path / "graph.json", spec)
    output = tmp_path / "returned"
    output.mkdir()
    save(output / "source.json", workflow.extract(view.inner, result, "source"))
    child = workflow.extract(view.inner, result, "child", output)
    save(output / "child.json", {**child, "parent_results_sha256": {"source": "0" * 64}})
    with pytest.raises(ValueError, match="parent result"):
        workflow.extract(view.inner, result, "grandchild", output)
    save(output / "child.json", child)
    save(output / "grandchild.json", workflow.extract(view.inner, result, "grandchild", output))
    result["steps"]["source"]["action"] = "reuse"
    result.pop("plan_id")
    result["plan_id"] = snapshots.digest(json_bytes(result))
    save(tmp_path / "bad.json", result)
    with pytest.raises(ValueError, match="submitted plan"):
        workflow_runs.capture(view.inner, out=tmp_path / "not-written", steps_dir=output, engine="mock",
                              engine_version="1.0", program=__file__, dependencies=tmp_path / "graph.json",
                              plan=tmp_path / "bad.json")
    assert not (tmp_path / "not-written").exists()
