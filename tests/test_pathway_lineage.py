"""Native releases, row delivery and differential/GSEA family boundaries."""

import json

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
    with pytest.raises(ValueError, match="incomplete"):
        rna.refresh("one", "two", URL)
    assert local.active_versions()["rna-studies"] == "one"
    local._select("reactome", local.load("reactome", "a"))
    assert event().manifest["actions"] == {"reuse": 8}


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
    assert event().manifest["tracking"]["cells-demo"] == "blocked"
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


def test_private_row_citations_and_pages(study):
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
