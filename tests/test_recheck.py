import csv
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


def review_workspace(tmp, a, b):
    from biomount.workspace import Workspace, build
    path = tmp / "workspace"
    build(a.root, b.root, path)
    return Workspace(path)


def test_cited_stars_only_select_the_matching_public_braf_row(tmp_path):
    from benchmarks import recheck_vcv
    from biomount import workflow
    from biomount.readset import ReadSet
    from biomount.projects import json_bytes
    from biomount.snapshots import digest

    pairs = Path(recheck_vcv.__file__).parent / "results/recheck-vcv-pairs.json"
    replay = tmp_path / "vcv"
    ids = recheck_vcv.validate(pairs, replay)
    assert not ids["discrepancies"]
    a = Snapshot(replay / "frozen" / ids["baseline"])
    b = Snapshot(replay / "drift/snapshots" / ids["current"])
    view = review_workspace(tmp_path, a, b)
    report = view.verify(replay=True)
    assert report["summary"]["material"] == 18
    assert report["summary"]["coverage"] == {"missing_both": 81, "lost": 0, "gained": 0}
    record = "gene/BRAF/record.json"
    reads = ReadSet(a, tmp_path / "reads.json")
    spec = {"format": workflow.DEPENDENCIES, "steps": []}
    for i, claim in enumerate(("first", "second")):
        ptr = f"/clinvar_variants/rows/{i}/stars"
        reads.deliver(record, len, pointer=ptr)
        reads.cite(record, ptr, claim)
        spec["steps"].append({"id": claim, "depends": [{"claim": claim, "field": "clinvar.review_status"}]})
    spec["steps"].append({"id": "wrong", "depends": [{"claim": "second", "field": "clinvar.classification"}]})
    plan = workflow.plan(view, spec, reads.path)
    assert {k: v["action"] for k, v in plan["steps"].items()} == {
        "first": "reuse", "second": "rerun", "wrong": "review"}
    for step, vid in (("first", 587514), ("second", 598618)):
        index, = plan["steps"][step]["evidence"][0]["items"]
        assert report["items"][index]["variation_id"] == vid
    obs, = workflow.extract(view, plan, "second")["observations"]
    assert obs["pointer"] == obs["ref"]["pointer"] + "/stars" == "/clinvar_variants/rows/1/stars"
    assert obs["value"] == 2
    # A recomputed plan hash must not legitimize a different row's pointer.
    plan["steps"]["second"]["evidence"][0]["pointer"] = "/clinvar_variants/rows/0/stars"
    plan.pop("plan_id")
    plan["plan_id"] = digest(json_bytes(plan))
    with pytest.raises(ValueError, match="referenced row"):
        workflow.extract(view, plan, "second")


def test_clinvar_selection_tracks_identity_after_insert(tmp_path):
    from biomount import workflow
    one = (1, "Pathogenic", ONE, 1, "2020-01-01")
    two = (2, "Benign", ONE, 1, "2020-01-01")
    install(tmp_path, "a", [two])
    a = frozen(tmp_path)
    install(tmp_path, "b", [one, (2, "Benign", TWO, 2, "2020-01-01")])
    b = frozen(tmp_path)
    view = review_workspace(tmp_path, a, b)
    dep = {"record": "gene/HBB/record.json", "field": "clinvar.review_status",
           "pointer": "/clinvar_variants/rows/0/stars"}
    spec = {"format": workflow.DEPENDENCIES, "steps": [{"id": "selected", "depends": [dep]}]}
    plan = workflow.plan(view, spec)
    item, = workflow.extract(view, plan, "selected")["observations"]
    assert item["pointer"] == "/clinvar_variants/rows/1/stars" and item["value"] == 2
    install(tmp_path, "c", [one])
    other = review_workspace(tmp_path / "lost", a, frozen(tmp_path))
    assert workflow.plan(other, spec)["steps"]["selected"]["action"] == "review"


def test_persistent_missing_does_not_mask_new_coverage_loss(tmp_path):
    from biomount import workflow
    install(tmp_path, "a", [(1, "Pathogenic", ONE, 1, "2020-01-01")], complete=False)
    a = frozen(tmp_path)
    out = tmp_path / "drift"
    cmd = ["recheck", str(a.root), "--out", str(out), "--against"]
    assert main([*cmd, str(a.root)]) == 0
    report = json.loads((out / "drift.json").read_bytes())
    assert report["summary"]["material"] == 0
    assert report["summary"]["coverage"]["missing_both"] == 2
    unknown, = items(report, "mane.select")
    assert unknown["status"] == "NOT_COMPARABLE" and not unknown["material"]
    dep = {"record": "gene/HBB/record.json", "field": "mane.select"}
    spec = {"format": workflow.DEPENDENCIES, "steps": [{"id": "test", "depends": [dep]}]}
    assert workflow.plan(review_workspace(tmp_path / "same", a, a), spec)["steps"]["test"]["action"] == "review"

    # The newer file has records, but none within the baseline gene selection.
    source = tmp_path / "clinvar-variantsa.tsv"
    source.write_text(source.read_text().replace("HBB", "BRAF"))
    local._install("clinvar-variants", "b", source, URL, None, False, False)
    b = frozen(tmp_path)
    record = json.loads(b.read(dep["record"])[1])
    assert record["clinvar_counts"]["pathogenic"] == 0
    assert record["components"]["clinvar_counts"]["status"] == "partial"
    assert b"only the supplied ClinVar selection" in b.read("gene/HBB/summary.md")[1]
    assert main([*cmd, str(b.root), "--fail-on", "coverage_lost"]) == 1
    assert main([*cmd, str(b.root), "--fail-on", "contradicted"]) == 0
    report = json.loads((out / "drift.json").read_bytes())
    counts, = items(report, "clinvar.gene_counts")
    assert counts["status"] == "NOT_COMPARABLE" and counts["coverage_lost"]
    view = review_workspace(tmp_path, a, b)
    assert b"clinvar.gene_counts" in view.read("diff/coverage_lost.tsv")[1]
    dep["field"] = "clinvar.gene_counts"
    assert workflow.plan(view, spec)["steps"]["test"]["action"] == "review"
    empty = compare(b, b)
    assert empty["summary"]["material"] == 0
    for name in ("clinvar.gene_counts", "clinvar.records"):
        assert items(empty, name)[0]["coverage"] == "missing_both"


def test_annotation_and_population_coverage_direction(tmp_path):
    p = project(genes=[], variants=["11-5227002-T-A"])
    a = capture(tmp_path, p, lambda *_: variant())
    missing = variant()
    missing.pop("population_frequency")
    missing["results"][0]["annotation_status"] = "local_miss"
    b = capture(tmp_path, p, lambda *_: missing)
    for baseline, current, coverage in ((a, b, "lost"), (b, a, "gained"), (b, b, "missing_both")):
        report = compare(baseline, current)
        for name in ("gnomad.af", "vep.annotation"):
            row, = items(report, name)
            assert row["status"] == "NOT_COMPARABLE" and row["coverage"] == coverage
            assert row["material"] == (coverage != "missing_both")
            assert bool(row.get("coverage_lost")) == (coverage == "lost")


@pytest.mark.parametrize("kind", ["variant", "literature"])
def test_cited_transcript_and_paper_reordering_or_ambiguity(tmp_path, kind):
    from biomount import workflow

    def snapshot(order):
        if kind == "variant":
            value = variant()
            value["results"][0]["transcripts"] = [
                {"transcript_id": f"ENST{i}", "sift": "tolerated" if order == [1, 2] or i == 2 else "deleterious"}
                for i in order]
            p = project(genes=[], variants=["11-5227002-T-A"])
        else:
            rows = [{"pmid": str(i), "is_retracted": order != [1, 2] and i == 1} for i in order]
            value = {"record": {"papers": rows}, "ris": "", "bibtex": ""}
            p = project(genes=[], literature=["network"])
        return capture(tmp_path, p, lambda *_: value)

    a, b, c = snapshot([1, 2]), snapshot([2, 1]), snapshot([1, 1, 2])
    path = next(p for p in a.manifest["evidence"] if p.startswith(kind + "/"))
    field, base, column, expected = (("vep.sift", "/results/0/transcripts", "sift", "deleterious")
                                    if kind == "variant" else ("literature.retraction", "/papers", "is_retracted", True))
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": name, "depends": [{"record": path, "field": field, "pointer": f"{base}/{i}/{column}"}]}
        for i, name in enumerate(("changed", "unchanged"))]}
    view = review_workspace(tmp_path, a, b)
    plan = workflow.plan(view, spec)
    assert plan["steps"]["unchanged"]["action"] == "reuse"
    obs, = workflow.extract(view, plan, "changed")["observations"]
    assert obs["pointer"] == f"{base}/1/{column}" and obs["value"] == expected
    ambiguous = review_workspace(tmp_path / "ambiguous", a, c)
    assert workflow.plan(ambiguous, spec)["steps"]["changed"]["action"] == "review"


@pytest.mark.parametrize("change", ["filter", "counts", "rule", "missing", "stratum", "faf", "same"])
def test_frequency_decision_guards_and_raw_opt_in(tmp_path, change):
    from biomount import workflow

    def take(current):
        value = variant(af=.01)
        freq = value["population_frequency"]
        freq["exome"].update(ac=1, an=100, filters=[], faf95={"popmax": .008, "popmax_population": "a"})
        freq["genome"] = dict(freq["exome"])
        freq["coverage"]["genome"] = "observed"
        if current:
            if change == "filter":
                freq["exome"]["filters"] = ["RF"]
            elif change == "counts":
                freq["exome"].update(ac=1000, an=100000)
            elif change == "missing":
                freq["exome"].pop("filters")
            elif change == "stratum":
                freq["genome"]["filters"] = ["RF"]
            elif change == "faf":
                freq["exome"]["faf95"]["popmax_population"] = "b"
        rules = {"default": {"BS1": .005 if (current and change == "rule") else .02}}
        p = project(genes=[], variants=["11-5227002-T-A"], frequency_thresholds=rules)
        return capture(tmp_path, p, lambda *_: value)

    a, b = take(False), take(True)
    view = review_workspace(tmp_path, a, b)
    record = next(p for p in a.manifest["evidence"] if p.startswith("variant/"))
    dep = {"record": record, "field": "gnomad.af", "stratum": "exome"}
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "decision", "depends": [dep]},
        {"id": "threshold", "depends": [{**dep, "material_only": True}]},
        {"id": "downstream", "after": ["threshold"]},
        {"id": "raw", "depends": [{**dep, "value_only": True}]}]}
    plan = workflow.plan(view, spec)
    expected = "reuse" if change in ("same", "stratum") else "review" if change == "missing" else "rerun"
    assert {k: v["action"] for k, v in plan["steps"].items()} == {
        "raw": "reuse", "decision": expected, "threshold": expected, "downstream": expected}
    if change == "rule":
        assert a.compare_content(b)["evidence_equal"]
        context = next(i for i in compare(a, b)["items"] if i["evidence"] == "gnomad.af.context" and i["stratum"] == "exome")
        assert context["from"]["rules_sha256"] != context["to"]["rules_sha256"]
        evaluations = context["threshold_evaluations"]
        assert evaluations["baseline"] == evaluations["current_under_baseline_rules"] == {"HBB": {"BS1": False}}
        assert evaluations["current"] == {"HBB": {"BS1": True}}
    dep["pointer"] = "/population_frequency/genome/af"
    with pytest.raises(ValueError, match="stratum"):
        workflow.plan(view, spec)


def test_private_read_set_plan_and_extraction_are_opaque(tmp_path):
    from biomount import workflow
    from biomount.readset import ReadSet
    p = project(genes=[], variants=["11-5227002-T-A"], sample_derived=["variants"])

    def snap(ac):
        data = variant(af=ac/100)
        data["population_frequency"]["exome"].update(ac=ac, an=100, filters=[])
        return capture(tmp_path, p, lambda *_: data)

    a, b = snap(1), snap(3)
    view = review_workspace(tmp_path, a, b)
    record = next(p for p in a.manifest["evidence"] if p.startswith("variant/"))
    ptr = "/population_frequency/exome/af"
    reads = ReadSet(a, tmp_path / "reads.json")
    reads.deliver(record, len, pointer=ptr)
    reads.cite(record, ptr, "selected")
    spec = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "af", "depends": [{"claim": "selected", "field": "gnomad.af"}]},
        {"id": "other", "depends": [{"record": "variant/11-5227002-T-A/missing", "field": "gnomad.af"}]}]}
    plan = workflow.plan(view, spec, reads.path)
    output = workflow.extract(view, plan, "af")
    assert output["observations"][0]["value"] == .03
    reason = plan["steps"]["af"]["evidence"][0]
    assert reason["baseline_record"].startswith("sha256:") and reason["current_record"].startswith("sha256:")
    for value in (reads.verified(), plan, output):
        assert value["contains_sample_data"] is True
        for secret in ("11-5227002-T-A", "ga4gh:VA.fixture", "NC_000011.10:"):
            assert secret not in json.dumps(value)
    legacy = reads.verified()
    legacy.pop("contains_sample_data")
    with pytest.raises(ValueError, match="privacy marker"):
        reads.verified(json.dumps(legacy))


@pytest.mark.parametrize("private", [False, True])
def test_review_claim_dependencies_coverage_and_protected_labels(tmp_path, private):

    alias = "gene/HBB/clinvar.json"
    claims = [{"id": "patient-secret", "text": "case-555\tsecond line\nthird line",
               "axis": "pathogenicity", "supports": "up", "evidence": [alias]},
              {"id": "stars", "axis": "stars", "supports": "up", "evidence": ["gene/HBB/record.json"]},
              {"id": "unknown", "axis": "stars", "supports": "up", "evidence": ["gene/UNKNOWN/record.json"]}]
    p = project(name="study-123", sample_derived=["genes"] if private else [], claims=claims)
    install(tmp_path, "first-tag", [(1, "Uncertain significance", ONE, 1, "2024-01-01"),
                                   (2, "Pathogenic", ONE, 2, "2024-01-01")], complete=False)
    a = frozen(tmp_path, p)
    install(tmp_path, "second-tag", [(1, "Likely pathogenic", TWO, 1, "2024-01-01"),
                                    (2, CONFLICT, ONE, 2, "2024-01-01")], complete=False)
    b = frozen(tmp_path, p)
    view = review_workspace(tmp_path, a, b)
    view.verify(replay=True)
    def rows(view, name):
        return list(csv.DictReader(view.read("review/" + name + ".tsv")[1].decode().splitlines(), delimiter="\t"))
    actions = rows(view, "affected-claims")
    assert len(actions) == 4
    claim = "claim-1" if private else "patient-secret"
    assert any(r["claim"] == claim and r["effect"] == "STRENGTHENED" and r["action"] == "reassess" for r in actions)
    assert any(r["claim"] == claim and r["status"] == "CONTRADICTED" and r["action"] == "review" for r in actions)
    assert any(r["status"] == "UNRESOLVED" and not r["item"] for r in actions)
    assert all(r["contains_sample_data"] == str(private).lower() for r in actions)
    assert claim in next(r for r in rows(view, "queue") if r["status"] == "CONTRADICTED")["claims"]
    if private:
        contents = "\n".join(path + "\n" + view.read(path)[1].decode() for path in view.views if path.startswith("review/"))
        for forbidden in ("study-123", "HBB", "HGNC", "patient-secret", "case-555", "UNKNOWN", "first-tag", "second-tag",
                          "5227002", "Pathogenic", "Likely pathogenic"):
            assert forbidden not in contents
        assert all(r["baseline_record"].startswith("sha256:") and r["before"] == "withheld"
                   for r in rows(view, "queue"))
    else:
        assert any(r["text"] == r"case-555\tsecond line\nthird line" and r["dependency"] == alias for r in actions)

    install(tmp_path, "third-tag", [(1, "Uncertain significance", ONE, 1, "2024-01-01")], complete=False)
    missing = review_workspace(tmp_path / "loss", a, frozen(tmp_path, p))
    lost = next(r for r in rows(missing, "coverage") if r["evidence"] == "clinvar.membership")
    assert lost["coverage"] == "lost" and claim in json.loads(lost["claims"])
    assert any(r["item"] == lost["item"] and r["action"] == "review" for r in rows(missing, "affected-claims"))


def test_review_exposes_legacy_extract_as_source_not_inline_column(tmp_path):
    before, after = evidence_pairs()
    install(tmp_path, "legacy", before, dataset="clinvar")
    old = frozen(tmp_path)
    install(tmp_path, "modern", after, complete=False)
    view = review_workspace(tmp_path, old, frozen(tmp_path))
    queue = list(csv.DictReader(view.read("review/queue.tsv")[1].decode().splitlines(), delimiter="\t"))
    item = next(r for r in queue if r["evidence"] == "clinvar.classification")
    assert item["baseline_scope"] == "source" and item["baseline_pointer"].startswith("/variation_ids/")
    assert "sources/" + item["baseline_source_sha256"] + ".bin" in old.files
    assert item["current_scope"] == "field"
    assert main(["evidence", "read", "--workspace", str(view.root), "--side", "baseline", "--item", item["item"],
                 "--read-set", str(tmp_path / "legacy-reads.json")]) != 0
    assert not (tmp_path / "legacy-reads.json").exists()


def test_advisory_identity_uses_stable_aliases_and_local_drift_rules(tmp_path):
    from biomount import advisory, workflow
    from biomount.advisory_audit import Index

    def snapshot(symbol, tx, version):
        def acquire(*_):
            data = mock_gene(symbol, tx, 1, version)
            data["gene"]["ensembl_gene_id"] = "ENSG00000000001.3"
            return data
        return capture(tmp_path, project(), acquire)

    a, b = snapshot("OLD", "ENST123.1", "v1"), snapshot("NEW", "ENST456.2", "v2")
    feed = advisory.build(a, b, "identity", "2026-12-01", public=True)
    assert len(feed["advisories"]) == 2
    for item in feed["advisories"]:
        assert {p["package"]["name"] for p in item["affected"]} == {"HGNC:1", "ENSG00000000001"}
        assert item["database_specific"]["severity"] == "REVIEW"
    graph = {"format": workflow.DEPENDENCIES, "steps": [{"id": "transcript", "depends": [
        {"entity": {"hgnc_id": "HGNC:1"}, "field": "mane.select", "material_only": True}]}]}
    results = Index(feed).scan(a, graph, labels=True)
    assert {f["field"]: f["steps"] for f in results["findings"]} == {
        "gene.symbol": [], "mane.select": ["transcript"]}
    assert not Index(feed).scan(b, graph)["findings"]


def test_advisory_gnomad_context_and_private_thresholds(tmp_path):
    from biomount import advisory, workflow
    from biomount.advisory_audit import Index

    vrs = "ga4gh:VA." + "a"*32

    def snapshot(release, ac, an, *, private=False, dataset="gnomad_r4"):
        data = variant(af=ac/an, dataset=dataset)
        data["results"][0]["vrs_id"] = vrs
        data["population_frequency"]["exome"].update(ac=ac, an=an, filters=[])
        data["population_frequency"]["gnomad_sites_release"] = release
        opts = {"sample_derived": ["variants"], "frequency_thresholds": {"default": {"BA1": .015}}} if private else {}
        p = project(genes=[], variants=["11-5227002-T-A"], **opts)
        return capture(tmp_path, p, lambda *_: data)

    a = snapshot("v1", 10, 1000)
    private = snapshot("v1", 10, 1000, private=True)
    dep = {"entity": {"vrs_id": vrs}, "field": "gnomad.af", "stratum": "exome"}
    graph = {"format": workflow.DEPENDENCIES, "steps": [
        {"id": "context", "depends": [dep]},
        {"id": "raw", "depends": [{**dep, "value_only": True}]},
        {"id": "genome", "depends": [{**dep, "stratum": "genome"}]}]}
    feed = advisory.build(a, snapshot("v2", 20, 2000), "pop", "2026-12-01", public=True)
    item, = feed["advisories"]
    assert item["database_specific"]["after"]["an"] == 2000
    finding, = Index(feed).scan(private, graph, labels=True)["findings"]
    assert finding["field"] == "gnomad.af.context" and finding["steps"] == ["context"]
    assert not Index(feed).scan(snapshot("v1", 10, 1000, dataset="gnomad_r4_non_ukb"))["findings"]
    feed = advisory.build(a, snapshot("v3", 20, 1000), "pop", "2026-12-02", public=True)
    result = Index(feed).scan(private, graph, labels=True)
    raw, = [f for f in result["findings"] if f["field"] == "gnomad.af"]
    assert raw["material"] and set(raw["steps"]) == {"context", "raw"}
    assert ".015" not in json.dumps(feed)
