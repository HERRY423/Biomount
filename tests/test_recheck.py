import json
import shutil
from pathlib import Path
from unittest.mock import patch

import pytest

from biomount import clinvar_variants, local, policy, snapshots
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.drift import compare
from biomount.fetch import Pending, start_call
from biomount.projects import Project
from biomount.reference import chromosome
from biomount.snapshots import Snapshot

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
ONE = "criteria provided, single submitter"
TWO = "criteria provided, multiple submitters, no conflicts"
CONFLICT = "Conflicting classifications of pathogenicity"


@pytest.fixture(autouse=True)
def isolated(monkeypatch, tmp_path):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    monkeypatch.setattr(CONFIG, "l0_snapshot", None)
    monkeypatch.setattr(CONFIG, "clinvar_index", None)
    monkeypatch.setattr(CONFIG, "hgnc_tsv", None)
    with policy.mount("offline"), patch("biomount.fetch._http", side_effect=AssertionError("unexpected network")):
        yield


def project(**kw):
    return Project.parse({"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38", "genes": ["HBB"], **kw})


def install(tmp, release, rows, *, complete=True, dataset="clinvar-variants"):
    path = tmp / (dataset + release + ".tsv")
    header = ["#AlleleID", "VariationID", "GeneSymbol", "Assembly", "Chromosome", "PositionVCF", "ReferenceAlleleVCF",
              "AlternateAlleleVCF", "ClinicalSignificance", "ReviewStatus", "NumberSubmitters", "LastEvaluated"]
    lines = ["\t".join(header)]
    for vid, cl, status, n, date in rows:
        lines.append("\t".join(map(str, [vid + 1000, vid, "HBB", "GRCh38", "11", 5227002 + vid - 1, "T", "A",
                                        cl, status, n, date])))
    path.write_text("\n".join(lines) + "\n")
    return local._install(dataset, release, path, URL, None, False, complete and dataset == "clinvar-variants")


def frozen(tmp, p=None):
    return Snapshot(snapshots.freeze(tmp / "store", project=p or project())["directory"])


def items(report, evidence):
    return [i for i in report["items"] if i["evidence"] == evidence]


def evidence_pairs():
    a = ["Pathogenic", "Uncertain significance", "Pathogenic", CONFLICT, "Pathogenic", "Pathogenic", "Pathogenic",
         "Pathogenic/Likely pathogenic", "Benign"]
    b = ["Likely pathogenic", "Likely pathogenic", CONFLICT, "Pathogenic", None, "Pathogenic", "Pathogenic",
         "Pathogenic", "Benign"]
    def rows(values, new):
        return [(i, cl, TWO if new and i == 7 else ONE, 2 if new and i == 6 else 1,
                 "2026-01-02" if new and i == 9 else "2025-01-01") for i, cl in enumerate(values, 1) if cl]
    return rows(a, False), rows(b, True)


def test_clinvar_end_to_end_and_pins(tmp_path):
    a, b = evidence_pairs()
    install(tmp_path, "old", a)
    base = frozen(tmp_path, project(claims=[{"id": "p", "axis": "pathogenicity", "supports": "up",
                                               "evidence": ["gene/HBB/record.json"]}]))
    install(tmp_path, "new", b)
    pinned = (CONFIG.data_dir / "manifest.json").read_bytes()
    assert main(["data", "verify", "clinvar-variants"]) == 0
    out = tmp_path / "out"
    cmd = ["recheck", str(base.root), "--against", "current", "--use", "clinvar=new", "--out", str(out)]
    assert main(cmd) == 1
    data = (out / "drift.json").read_bytes()
    report = json.loads(data)
    changes = {i["variation_id"]: i for i in items(report, "clinvar.classification")}
    for n, direction, status in [(1, "down", "CHANGED"), (2, "up", "CHANGED"), (3, "lateral", "CONTRADICTED"),
                                 (4, "lateral", "CHANGED"), (8, "lateral", "CHANGED")]:
        assert (changes[n]["direction"], changes[n]["status"], changes[n]["material"]) == (direction, status, True)
    disappeared, = items(report, "clinvar.membership")
    assert (disappeared["variation_id"], disappeared["status"]) == (5, "WITHDRAWN_OR_MERGED")
    stars = next(i for i in items(report, "clinvar.review_status") if i["variation_id"] == 7)
    assert (stars["from"], stars["to"], stars["material"]) == (1, 2, True)
    for field, vid in [("clinvar.submitters", 6), ("clinvar.last_evaluated", 9)]:
        item = next(i for i in items(report, field) if i["variation_id"] == vid)
        assert item["status"] == "CHANGED" and not item["material"]
        assert field not in (out / "DRIFT.md").read_text()
    assert {"WEAKENED", "STRENGTHENED"} == {c["effect"] for c in report["claims"]}
    assert main([*cmd, "--fail-on", "identity"]) == 0
    assert (out / "drift.json").read_bytes() == data
    again = Snapshot(out / "snapshots" / report["current"]["snapshot_id"])
    assert again.verify() == again.id
    assert main(["recheck", str(base.root), "--against", str(again.root), "--out", str(out)]) == 1
    assert (out / "drift.json").read_bytes() == data
    assert main(["recheck", str(base.root), "--against", "current", "--use", "clinvar=old", "--out", str(out),
                 "--fail-on", "contradicted"]) == 0
    assert (CONFIG.data_dir / "manifest.json").read_bytes() == pinned
    assert len(list((out / "reports").iterdir())) == 2


def test_old_extract_partial_index_and_invalid_header(tmp_path):
    a, b = evidence_pairs()
    install(tmp_path, "legacy", a, dataset="clinvar")
    old = frozen(tmp_path)
    install(tmp_path, "partial", b, complete=False)
    now = frozen(tmp_path)
    report = compare(old, now)
    by_id = {i["variation_id"]: i for i in items(report, "clinvar.classification")}
    assert by_id[1]["direction"] == "down" and by_id[3]["status"] == "CONTRADICTED"
    assert all(i["status"] == "NOT_COMPARABLE" for i in items(report, "clinvar.membership"))
    assert all(i["from"] is None and i["status"] == "NOT_COMPARABLE" for i in items(report, "clinvar.review_status"))
    counts = compare(old, now, material_gene_counts=True)
    assert counts["drift_id"] != report["drift_id"]
    path = tmp_path / "short.tsv"
    path.write_text("GeneSymbol\tClinicalSignificance\tVariationID\nHBB\tPathogenic\t1\n")
    with pytest.raises(ValueError, match="ReviewStatus"):
        clinvar_variants.build(path, tmp_path / "bad.sqlite")


def mock_gene(symbol, tx, number, version, *, louef=.3):
    from biomount.fetch import current
    current().data_versions["datasets"] = {name: {"release": version} for name in ("hgnc", "mane", "gnomad-constraint")}
    return {"gene": {"symbol": symbol, "hgnc_id": "HGNC:1", "components": {}, "mane": [
                {"type": "MANE_Select", "ensembl_transcript": tx, "refseq_transcript": "NM_000001.1"}]},
            "components": {}, "clinvar_counts": {"pathogenic": number, "likely_pathogenic": 0, "vus": 0}, "clinvar_count_method": "test-count",
            "gnomad_constraint": {"found": True, "transcript": "ENST123.1", "LOEUF": louef, "pLI": .8,
                                  "mis_z": 2, "rank_bin": version}}


def capture(tmp, p, factory):
    def acquire(kind, key, assembly):
        return {} if kind == "releases" else factory(kind, key, assembly)
    with patch("biomount.snapshots.acquire", side_effect=acquire):
        return frozen(tmp, p)


def test_identity_constraint_and_policy_overrides(tmp_path):
    p = project(constraint_thresholds={"default": {"LOEUF": .35}}, drift_rules={"clinvar.gene_counts": {"material_when": "never"}})
    a = capture(tmp_path, p, lambda *args: mock_gene("OLD", "ENST123.1", 1, "v1"))
    b = capture(tmp_path, p, lambda *args: mock_gene("NEW", "ENST456.1", 2, "v2"))
    report = compare(a, b, material_gene_counts=True)
    assert not report["unmatched"]
    assert items(report, "gene.symbol")[0]["status"] == items(report, "mane.select")[0]["status"] == "IDENTITY_CHANGED"
    assert items(report, "constraint.LOEUF")[0]["status"] == "VERSION_ONLY"
    assert not items(report, "clinvar.gene_counts")[0]["material"]
    c = capture(tmp_path, p, lambda *args: mock_gene("OLD", "ENST123.2", 1, "v2", louef=.4))
    switch = compare(a, c)
    assert not items(switch, "mane.select")[0]["material"]
    assert items(switch, "constraint.LOEUF")[0]["material"]


def variant(coverage="observed", af=.002, *, refget=None, dataset="gnomad_r4", consequence="missense_variant"):
    refget = refget or chromosome("GRCh38", "11").refget
    return {"results": [{"assembly": "GRCh38", "normalization_status": "normalized", "annotation_status": "annotated",
                         "vrs_id": "ga4gh:VA.fixture", "spdi": "NC_000011.10:5227001:T:A", "refget": refget,
                         "most_severe_consequence": consequence, "transcripts": [{"gene_symbol": "HBB", "mane_select": "NM_1",
                         "transcript_id": "ENST1", "hgvsc": "c.1T>A", "hgvsp": "p.Ala1Gly"}]}],
            "population_frequency": {"reference_assembly": "GRCh38", "dataset": dataset,
                                     **({"absence_basis": {"method": "callable-normalized-region-v1", "strata": ["exome"],
                                         "vrs_id": "ga4gh:VA.fixture", "refget": refget, "interval": [5227001, 5227002]},
                                         "coverage_details": {"exome": {"status": "callable", "min_an": 20,
                                             "minimum_observed_an": 100, "an_intervals": [[5227001, 5227002, 100]],
                                             "source_sha256": "sha256:" + "a" * 64}}}
                                        if coverage == "not_in_release_slice" else {}),
                                     "coverage": {"exome": coverage}, "exome": {"af": af}}}


def test_thresholds_refget_and_sample_privacy(tmp_path):
    p = project(genes=[], variants=["11-5227002-T-A"], sample_derived=["variants"],
                frequency_thresholds={"default": {"PM2": "absent_or_below:0.0001"}, "HBB": {"BS1": .001}})
    def snap(**kwargs):
        return capture(tmp_path, p, lambda *args: variant(**kwargs))
    old = snap(coverage="local_miss")
    now = snap()
    report = compare(old, now)
    assert items(report, "gnomad.af")[0]["status"] == "NOT_COMPARABLE"
    absent = compare(snap(coverage="not_in_release_slice"), now)
    assert items(absent, "gnomad.af")[0]["from"] == "absent" and items(absent, "gnomad.af")[0]["material"]
    legacy = variant(coverage="not_in_release_slice")
    legacy["population_frequency"]["absence_basis"]["method"] = "complete-normalized-region-v1"
    uncertain = compare(capture(tmp_path, p, lambda *_: legacy), now)
    assert items(uncertain, "gnomad.af")[0]["status"] == "NOT_COMPARABLE"
    misplaced = variant(coverage="not_in_release_slice")
    misplaced["population_frequency"]["absence_basis"]["interval"] = [5227002, 5227003]
    misplaced["population_frequency"]["coverage_details"]["exome"]["an_intervals"] = [[5227002, 5227003, 100]]
    assert items(compare(capture(tmp_path, p, lambda *_: misplaced), now), "gnomad.af")[0]["status"] == "NOT_COMPARABLE"
    assert items(compare(snap(af=.0005), now), "gnomad.af")[0]["material"]
    assert not items(compare(snap(af=.003), now), "gnomad.af")[0]["material"]
    assert items(compare(snap(dataset="gnomad_r4_non_ukb"), now), "gnomad.af")[0]["status"] == "NOT_COMPARABLE"
    assert report["contains_sample_data"]
    from biomount.recheck import markdown
    output = json.dumps(report) + markdown(report)
    for secret in ["11-5227002-T-A", "NC_000011.10:", "ga4gh:VA.fixture", "c.1T>A", "HBB"]:
        assert secret not in output
    with pytest.raises(ValueError, match="refget differs"):
        snap(refget="SQ.other")


def test_protein_literature_batch_and_errors(tmp_path):
    p = project(genes=[], proteins=["P68871"], literature=["network"])
    def make(fasta, flag):
        return capture(tmp_path, p, lambda kind, *_: fasta if kind == "protein" else
                       {"record": {"papers": [{"openalex_id": "W1", "pmid": "123", "is_retracted": flag}]}, "ris": "", "bibtex": ""})
    a = make(">old\nAC\nGT\n", False)
    b = make(">new\nACGT\n", True)
    c = make(">new\nACGA\n", None)
    r = compare(a, b)
    assert items(r, "protein.sequence_sha256")[0]["status"] == "UNCHANGED"
    assert items(r, "literature.retraction")[0]["status"] == "CONTRADICTED"
    r = compare(a, c)
    assert items(r, "protein.sequence_sha256")[0]["status"] == "IDENTITY_CHANGED"
    assert items(r, "literature.retraction")[0]["status"] == "NOT_COMPARABLE"
    out = tmp_path / "batch"
    with patch("biomount.recheck.freeze", wraps=snapshots.freeze) as freeze:
        assert main(["recheck", "--store", str(tmp_path / "store"), "--against", "current", "--out", str(out),
                     "--only-material"]) == 1
        assert freeze.call_count == 1
    assert len(json.loads((out / "summary.json").read_bytes())["reports"]) == 3
    assert main(["recheck", str(a.root), "--against", str(b.root), "--out", str(a.root / "reports")]) == 2
    corrupt = tmp_path / "copy"
    shutil.copytree(b.root, corrupt)
    (corrupt / "project.json").write_text("{}")
    assert main(["recheck", str(a.root), "--against", str(corrupt), "--out", str(out)]) == 2
    with patch("biomount.recheck.freeze", side_effect=Pending(["clinvar"])):
        assert main(["recheck", str(a.root), "--against", "current", "--out", str(out)]) == 75


def test_shipped_legacy_snapshot(tmp_path):
    legacy = Snapshot(next((Path(__file__).resolve().parents[1] / "sample").glob("[a-f0-9]" * 64)))
    report = compare(legacy, legacy)
    assert report["unmatched"] and items(report, "clinvar.records")[0]["status"] == "NOT_COMPARABLE"
    assert main(["recheck", str(legacy.root), "--against", "current", "--out", str(tmp_path / "drift"),
                 "--fail-on", "identity,contradicted"]) == 0


def test_verified_variant_projection_legacy_alignment_and_opaque_read(tmp_path):
    install(tmp_path, "real-columns", [(1, "Pathogenic", ONE, 1, "2020-01-01")])
    p = project(genes=[], variants=["11-5227002-T-A"], sample_derived=["variants"])
    cur = frozen(tmp_path, p)
    path = next(k for k in cur.manifest["evidence"] if k.startswith("variant/"))
    record = json.loads(cur.read(path)[1])
    row, = record["clinvar_variants"]["rows"]
    assert row["variation_id"] == 1 and row["genes"] == ["HBB"]
    assert row["vrs_id"] == record["results"][0]["vrs_id"]
    opaque = "sha256:" + cur.files[path]["sha256"]
    assert cur.read(opaque) == cur.read(path)
    legacy = Snapshot(next((Path(__file__).resolve().parents[1] / "sample").glob("[a-f0-9]" * 64)))
    report = compare(legacy, cur)
    assert not any(i["side"] == "current" and i["entity"]["type"] == "variant" for i in report["unmatched"])


def test_shared_batch_work_and_policy_exit(tmp_path):
    one = capture(tmp_path, project(genes=["HBB"]), lambda *args: mock_gene("HBB", "ENST1.1", 1, "v1"))
    capture(tmp_path, project(name="overlap", genes=["HBB", "MYH7"]),
            lambda kind, key, assembly: mock_gene(key, "ENST1.1", 1, "v1"))
    with patch("biomount.snapshots.acquire", wraps=snapshots.acquire) as acquire:
        assert main(["recheck", "--store", str(tmp_path / "store"), "--against", "current",
                     "--out", str(tmp_path / "overlap")]) == 1
        assert [call.args[1] for call in acquire.call_args_list].count("HBB") == 1
    from biomount.fetch import Request
    denied = policy.PolicyDenied(Request(URL, "NCBI ClinVar"), "freeze")
    with patch("biomount.recheck.freeze", side_effect=denied):
        assert main(["recheck", str(one.root), "--against", "current", "--out", str(tmp_path / "denied")]) == 77


def test_duplicate_clinvar_rows_and_local_source_race(tmp_path):
    rows = [(1, "Pathogenic", ONE, 1, "2020-01-01"), (1, "Benign", ONE, 1, "2020-01-01")]
    install(tmp_path, "repeated", rows)
    record = json.loads(frozen(tmp_path).read("gene/HBB/record.json")[1])
    duplicate, = record["clinvar_variants"]["rows"]
    assert duplicate["clnsig_class"] == "conflicting"
    assert {r["clnsig_raw"] for r in duplicate["source_rows"]} == {"Pathogenic", "Benign"}
    assert duplicate["vrs_id"]
    from biomount.fetch import parallel
    from biomount.local_knowledge import observe
    import time
    def capture(sha, body):
        time.sleep(.015)
    ctx = start_call(None, capture=capture)
    def record_local():
        observe("HGNC", URL, "same local record", {"hgnc_id": "HGNC:1"})
    assert parallel(record_local, record_local, record_local) == [None, None, None]
    assert len(ctx.sources) == 1


def test_cross_gene_variation_id_and_merge_by_vrs(tmp_path):
    def packet(vid, classification, vrs="ga4gh:VA.unique"):
        return {"variation_id": vid, "clnsig_class": classification, "vrs_id": vrs,
                "stars": 1, "submitters": 1, "last_evaluated": "2024-01-01"}
    def capture_rows(old, new):
        def make(kind, key, assembly):
            result = mock_gene(key, "ENST001.1", 0, "v1")
            result["gene"]["hgnc_id"] = {"HBB": "HGNC:1", "MYH7": "HGNC:2"}[key]
            result["clinvar_variants"] = {"format": clinvar_variants.FORMAT, "assembly": assembly,
                                         "rows": old if key == "HBB" else new, "complete_release": False}
            return result
        return capture(tmp_path, project(genes=["HBB", "MYH7"]), make)
    a = capture_rows([packet(1, "VUS")], [])
    b = capture_rows([], [packet(1, "LP")])
    c = capture_rows([packet(100, "P")], [])
    moved = compare(a, b)
    change, = items(moved, "clinvar.classification")
    assert change["direction"] == "up" and change["current_ref"]["record"] == "gene/MYH7/record.json"
    assert not items(moved, "clinvar.membership")
    merged = compare(a, c)
    item, = items(merged, "clinvar.variation_id")
    assert (item["status"], item["from"], item["to"]) == ("IDENTITY_CHANGED", 1, 100)
    assert not items(merged, "clinvar.membership")


def test_gnomad_strata_vep_and_stale_layer_zero(tmp_path, monkeypatch):
    p = project(genes=[], variants=["11-5227002-T-A"])
    def make(tag, severe, sift):
        from biomount.fetch import current
        current().data_versions["ensembl_release"] = tag
        from biomount.variants import identify, parse_edit
        from biomount.reference import Sequence
        edit = parse_edit("11-5227002-T-A", "GRCh38")
        identity = identify(edit, Sequence(edit.contig, online=False))
        r = variant(consequence=severe, refget=edit.contig.refget)
        r["results"][0]["vrs_id"] = identity["vrs_id"]
        r["population_frequency"]["coverage"].update(genome="not_local", joint="not_local")
        r["results"][0]["transcripts"][0].update(sift=sift, polyphen="benign(0.1)")
        return r
    a = capture(tmp_path, p, lambda *args: make(110, "missense_variant", "tolerated(0.8)"))
    b = capture(tmp_path, p, lambda *args: make(111, "stop_gained", "deleterious(0.01)"))
    report = compare(a, b)
    assert len(items(report, "gnomad.af")) == 1 and not items(report, "gnomad.af")[0]["material"]
    assert items(report, "vep.release")[0]["status"] == "VERSION_ONLY" and items(report, "vep.consequence")[0]["material"]
    assert not items(report, "vep.sift")[0]["material"]
    monkeypatch.setattr(CONFIG, "l0_snapshot", str(a.root))
    monkeypatch.setattr(CONFIG, "l0_snapshot_id", a.id)
    out = tmp_path / "fresh"
    assert main(["recheck", str(a.root), "--against", "current", "--out", str(out)]) == 1
    fresh = json.loads((out / "drift.json").read_bytes())
    assert items(fresh, "vep.annotation")[0]["status"] == "NOT_COMPARABLE"


def test_redacted_input_and_distinct_snapshot_output(tmp_path):
    p = project(genes=[], variants=["11-5227002-T-A"], sample_derived=["variants"])
    redacted = Snapshot(snapshots.freeze(tmp_path / "store", project=p, redact_sample=True)["directory"])
    assert redacted.compare_content(redacted)["scientific_content_equal"] is None
    assert redacted.identifiers()["execution_digest"] is None and redacted.identifiers()["evidence_digest"] is None
    out = tmp_path / "drift"
    assert main(["recheck", str(redacted.root), "--against", "current", "--out", str(out)]) == 2
    assert main(["recheck", str(redacted.root), "--against", str(redacted.root), "--out", str(out)]) == 1
    assert not any("11-5227002" in p.read_text() for p in [out / "DRIFT.md", out / "drift.json"])


def test_scientific_comparison_separates_bytes_from_measurements(tmp_path, capsys):
    p = project(genes=[], proteins=["P68871"])
    a = capture(tmp_path, p, lambda *_: ">protein\nMGL\n")
    b = capture(tmp_path, project(name="other", genes=[], proteins=["P68871"]), lambda *_: ">relabelled\nMG\nL\n")
    c = capture(tmp_path, p, lambda *_: ">protein\nMGI\n")
    assert main(["verify", str(a.root), "--compare", str(b.root)]) == 0
    comparison = json.loads(capsys.readouterr().out)
    assert not comparison["archive_equal"] and comparison["scientific_content_equal"]
    assert not b.compare_content(c)["scientific_content_equal"]
    assert a.identifiers()["scientific_content_sha256"] == a.manifest["scientific_content_sha256"]
    options = project(genes=[], proteins=["P68871"], constraint_thresholds={"default": {"LOEUF": .35}})
    different_rule = capture(tmp_path, options, lambda *_: ">protein\nMGL\n")
    changed = a.compare_content(different_rule)
    assert changed["evidence_equal"] and not changed["execution_equal"] and not changed["scientific_content_equal"]
    assert a.manifest["execution"]["release_lock_sha256"] == a.manifest["release_lock_sha256"]
    (a.root / "protein/P68871/sequence.fasta").write_text(">different header\nMGL\n")
    assert main(["verify", str(a.root), "--compare", str(b.root)]) == 1


def test_execution_identity_legacy_and_descriptor_mismatch(tmp_path):
    from biomount import execution
    from biomount.projects import json_bytes
    snap = capture(tmp_path, project(genes=[], proteins=["P68871"]), lambda *_: ">protein\nMGL\n")
    copy = tmp_path / "copy"
    shutil.copytree(snap.root, copy)
    manifest = snap.manifest.copy()
    def reseal():
        manifest.pop("snapshot_id", None)
        manifest["snapshot_id"] = snapshots.digest(json_bytes(manifest))
        (copy / "manifest.json").write_bytes(json_bytes(manifest))
    manifest["execution"] = {**manifest["execution"], "release_lock_sha256": "a" * 64}
    manifest["execution_digest"] = execution.digest(manifest["execution"])
    reseal()
    with pytest.raises(ValueError, match="execution descriptor"):
        Snapshot(copy).verify()
    for field in ("execution", "execution_digest", "evidence_digest", "evidence_format"):
        del manifest[field]
    manifest["release_lock"] = {k: v for k, v in manifest["release_lock"].items() if k != "analysis_rules"}
    manifest["release_lock_sha256"] = snapshots.digest(json_bytes(manifest["release_lock"]))
    reseal()
    previous = Snapshot(copy)
    assert previous.verify() == previous.id
    check = previous.compare_content(snap)
    assert check["evidence_equal"] and check["execution_equal"] is None and not check["archive_equal"]


def test_project_rejects_mixed_observed_provider_releases(tmp_path):
    def factory(kind, key, assembly):
        return mock_gene(key, "ENST123.1", 1, "v1" if key == "HBB" else "v2")
    with pytest.raises(ValueError, match="release lock"):
        capture(tmp_path, project(genes=["HBB", "MYH7"]), factory)
    assert not list((tmp_path / "store").glob("*/manifest.json"))


def test_inherited_versions_are_record_scoped(tmp_path):
    from biomount.fetch import current
    p = project()
    def acquire(version):
        data = mock_gene("HBB", "ENST123.1", 1, version)
        live = current().data_versions
        nested = live.pop("datasets")
        live["layer0_record_versions"] = {"archived": {"datasets": nested}}
        return data
    a = capture(tmp_path, p, lambda *_: acquire("v1"))
    b = capture(tmp_path, p, lambda *_: acquire("v2"))
    item = items(compare(a, b), "constraint.LOEUF")[0]
    assert item["status"] == "VERSION_ONLY" and item["versions"] == {"from": "v1", "to": "v2"}


def test_vep_worker_selection_is_pinned_per_batch(monkeypatch):
    from biomount.local import vep
    active = {"GRCh38": None}
    monkeypatch.setattr(vep, "_worker_selection", lambda assembly: active[assembly])
    with vep.pin_workers(["GRCh38"]):
        active["GRCh38"] = {"assembly": "GRCh37"}
        assert vep.configured("GRCh38") is None
    with pytest.raises(ValueError, match="wrong assembly"):
        vep.configured("GRCh38")


def test_hgvs_transcript_versions_and_reference_switch(tmp_path):
    p = project(genes=[], variants=["11-5227002-T-A"])
    def make(ref, hgvs):
        def value(*_):
            r = variant()
            r["results"][0]["transcripts"][0].update(mane_select=ref, hgvsc=hgvs)
            return r
        return capture(tmp_path, p, value)
    a = make("NM_1.1", "NM_1.1:c.1T>A")
    b = make("NM_1.2", "NM_1.2:c.1T>A")
    c = make("NM_2.1", "NM_2.1:c.2T>A")
    assert not items(compare(a, b), "vep.hgvsc")[0]["material"]
    report = compare(a, c)
    assert items(report, "vep.mane.transcript")[0]["status"] == "IDENTITY_CHANGED"
    assert items(report, "vep.hgvs")[0]["status"] == "NOT_COMPARABLE"
