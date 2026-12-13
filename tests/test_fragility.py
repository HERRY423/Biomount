"""End-to-end rolling risk estimates, including administrative censoring and late arrivals."""

import csv
import json
from pathlib import Path
import tarfile
from unittest.mock import patch

import pytest

from biomount import claims, fragility, policy, snapshots, temporal, workflow
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.projects import Project, json_bytes
from biomount.reference import chromosome
from examples.fragility import demo


@pytest.fixture
def panel(tmp_path, monkeypatch):
    for key, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                       "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                       "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, key, value)
    with policy.mount("offline"), patch("biomount.fetch._http", side_effect=AssertionError("network")):
        yield ["claim", "fragility", *demo.panel(tmp_path)]


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def validation(path):
    return json.loads((path / "validation.json").read_bytes())


def test_rolling_cohort_and_loss_queue(tmp_path, panel):
    versions = [demo.add(tmp_path, m) for m in range(1, 7)]
    out = tmp_path / "review"
    assert main([*panel, "--out", str(out)]) == 0
    report = validation(out)
    metric = report["claim"]
    assert [f["claim"]["scored"] for f in report["folds"]] == [0, 0, 20, 20, 20]
    assert metric["observed"] == 100 and metric["flips"] == 20 and metric["scored"] == 60
    assert metric["pairs"] == 192 and metric["c_index_1m"] == pytest.approx(0.6875)
    assert metric["brier_1m"] == pytest.approx(8 / 55)
    assert metric == report["evidence"] and report["synthetic"]
    queue = table(out / "fragility.tsv")
    assert all(r["action"] == "review_now" and r["risk_1m"] == "" for r in queue[:4])
    # Diamond-shaped dependency counts its final report once. The lower-risk rule now ranks first.
    first, second = queue[4:6]
    assert (first["claim"], first["steps"], first["outputs"]) == ("synthetic-1", "4", "4")
    assert float(first["risk_1m"]) == pytest.approx(1 / 11)
    assert float(second["risk_1m"]) == pytest.approx(1 / 3)
    assert float(first["expected_loss"]) == pytest.approx(8 / 11)
    assert sum(int(r["observed"]) for r in table(out / "clinvar-atlas.tsv")) == 100
    prefix = tmp_path / "cutoff"
    assert main([*panel, "--known-at", versions[1].known, "--out", str(prefix)]) == 0
    limited = validation(prefix)
    assert limited["folds"] == report["folds"][:1]  # future versions do not change this fold
    assert limited["claim"]["c_index_1m"] is None and limited["claim"]["scored"] == 0
    assert all(not r["risk_1m"] for r in table(prefix / "fragility.tsv"))
    identity = json.loads((prefix / "manifest.json").read_bytes())["analysis_id"]
    args = [*panel, "--known-at", versions[1].known, "--verify", str(prefix), "--expect", identity]
    assert main(args) == 0
    (prefix / "evidence.tsv").write_bytes(b"changed")
    assert main(args) == 2
    assert main([*panel, "--out", str(out)]) == 2


def test_gaps_reuse_and_missing_outcome_are_not_stability(tmp_path, panel):
    v = demo.add(tmp_path, 1)
    temporal.ingest(tmp_path / "history", "snapshot", v.path, "2025-02-01", until="2025-03-01")
    demo.add(tmp_path, 4)
    demo.add(tmp_path, 5, omit=[2])
    out = tmp_path / "review"
    assert main([*panel, "--out", str(out)]) == 0
    data = validation(out)["claim"]
    assert data["observed"] == 19 and data["censored"] == 41
    assert data["censor_reasons"] == dict(gap=20, unchanged_release=20, missing_field=1)
    row = next(r for r in table(out / "fragility.tsv") if r["claim"] == "synthetic-2")
    assert row["state"] == "undetermined" and row["action"] == "review_now" and not row["risk_1m"]
    assert main([*panel, "--out", str(tmp_path / "history" / "overwrite")]) == 2


def test_late_history_never_trains_a_prior_fold(tmp_path, panel):
    for month in (1, 2, 4, 5, 3, 6):
        demo.add(tmp_path, month)
    out = tmp_path / "review"
    assert main([*panel, "--out", str(out)]) == 0
    data = validation(out)
    assert [r["blocked"] for r in data["folds"]] == ["", "", "late_or_revised", "late_or_revised", "late_or_revised"]
    assert data["claim"]["scored"] == 0
    assert data["claim"]["censor_reasons"] == {"late_or_revised": 60}


def test_monthly_forecasts_are_frozen_before_new_labels_and_replay_survives_appends(tmp_path, panel):
    for month in (1, 2, 3):
        demo.add(tmp_path, month)
    old = tmp_path / "old"
    assert main([*panel, "--out", str(old)]) == 0
    prior = {r["claim"]: float(r["risk_1m"]) for r in table(old / "fragility.tsv") if r["risk_1m"]}
    # Month 4 deliberately differs from the fitted proportions and loses an at-risk observation.
    demo.add(tmp_path, 4, omit=[4])
    assert main([*panel, "--verify", str(old)]) == 0
    out = tmp_path / "review"
    assert main([*panel, "--out", str(out)]) == 0
    fold = validation(out)["folds"][-1]["claim"]
    assert fold["by_score"] == [
        dict(risk_1m=prior["synthetic-1"], flips=0, stable=10),
        dict(risk_1m=prior["synthetic-13"], flips=3, stable=6)]
    assert fold["censor_reasons"] == {"missing_field": 1}
    identity = json.loads((old / "manifest.json").read_bytes())["analysis_id"]
    assert main([*panel, "--verify", str(out), "--expect", identity]) == 2


def test_private_conjunction_aliases_and_record_dependencies(tmp_path, panel):
    demo.add(tmp_path, 1, private=True)
    demo.add(tmp_path, 2, private=True)
    term = json.loads((tmp_path / "rules.json").read_bytes())["claims"][1]["all"][0]
    stars = {**term, "field": "clinvar.review_status", "op": ">=", "value": 2}
    rules = [{"id": "missing", "all": [{**term, "record": "gene/XYZ/record.json"}, stars]},
             {"id": "private-alias", "all": [term, stars]}, {"id": "secret", "all": [stars, term]}]
    (tmp_path / "rules.json").write_bytes(json_bytes(dict(format=claims.FORMAT, claims=rules)))
    graph = [{"id": "first", "depends": [{"record": term["record"], "field": term["field"]}]},
             {"id": "second", "depends": [{"entity": {"hgnc_id": "HGNC:4827"}, "field": term["field"]}]},
             {"id": "report", "after": ["first", "second"], "outputs": ["secret.txt"]}]
    (tmp_path / "dag.json").write_bytes(json_bytes(dict(format=workflow.DEPENDENCIES, steps=graph)))
    out = tmp_path / "review"
    assert main([*panel, "--out", str(out)]) == 0
    data = validation(out)
    assert data["claim"]["duplicates"] == 1 and data["claim"]["observed"] == data["claim"]["flips"] == 1
    assert data["evidence"]["observed"] == 2 and data["evidence"]["flips"] == 1
    assert data["claim"]["unobserved"] == 1
    assert [r["impact"] for r in table(out / "fragility.tsv")] == ["4", "4", "0"]
    assert all(r["stars"] == r["submitters"] == r["target"] == "" for r in table(out / "clinvar-atlas.tsv"))
    raw = b"".join(f.read_bytes() for f in out.iterdir())
    assert not any(s in raw for s in (b"secret", b"private-alias", b"HBB", b"HGNC:4827"))
    assert json.loads((out / "manifest.json").read_bytes())["redacted"]


def test_archived_app_has_real_dependencies_but_no_follow_up(tmp_path, panel, monkeypatch):
    monkeypatch.setattr(temporal, "_now", lambda: "2026-12-12T00:00:00.000000Z")
    source = Path(__file__).resolve().parents[1] / "examples/hybrid-discovery"
    pinned = (source / "baseline.id").read_text().strip()
    with tarfile.open(source / "baseline.tar.gz") as archive:
        for entry in archive:
            if entry.isfile():
                path = snapshots.safe_path(tmp_path, entry.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(entry).read())
    temporal.ingest(tmp_path / "history", "snapshot", tmp_path / pinned, "2026-12-07", sha256=pinned)
    out = tmp_path / "review"
    assert main(["claim", "fragility", "--history", str(tmp_path / "history"),
                 "--rules", str(source / "claims.json"), "--dependencies", str(source / "dependencies.json"),
                 "--out", str(out)]) == 0
    rule, = table(out / "fragility.tsv")
    assert rule["state"] == "holds" and rule["steps"] == "3"
    assert rule["reason"] == "insufficient_history" and rule["risk_1m"] == ""
    assert validation(out)["claim"]["status"] == "insufficient_follow_up"


def test_frequency_cohort_and_release_guards(tmp_path, panel):
    project = Project.parse({"format": "biomount.project.v1", "name": "test", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"]})
    term = dict(record="variant/GRCh38/11-5227002-T-A/annotation.json", field="gnomad.af",
                stratum="exome", op="<", value=0.001)
    (tmp_path / "rules.json").write_bytes(json_bytes(dict(format=claims.FORMAT, claims=[dict(id="af", all=[term])])))

    def add(month, ancestry, dataset="gnomad_r4", *, an=10000):
        value = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                              "refget": chromosome("GRCh38", "11").refget, "vrs_id": "ga4gh:VA.fixture",
                              "spdi": "NC_000011.10:5227001:T:A"}],
                 "population_frequency": {"reference_assembly": "GRCh38", "dataset": dataset,
                                          "gnomad_sites_release": f"version-{month}", "coverage": {"exome": "observed"},
                                          "exome": {"af": 0.0001, "an": an, "ac": 1, "ancestry": ancestry, "filters": []}}}
        with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else value):
            snapshot = snapshots.freeze(tmp_path / "store", project=project)
        temporal.ingest(tmp_path / "history", "snapshot", snapshot["directory"], f"2025-0{month}-01",
                        until=f"2025-0{month + 1}-01")

    add(1, "a")
    add(2, "b")
    add(3, "b", "gnomad_r3")
    add(4, "b", "gnomad_r3")
    add(5, "b", "gnomad_r3", an=None)
    out = tmp_path / "review"
    assert main([*panel, "--out", str(out)]) == 0
    metric = validation(out)["claim"]
    assert metric["observed"] == 1 and metric["censor_reasons"] == dict(
        incompatible_context=2, missing_or_invalid_counts=1)
    assert not table(out / "clinvar-atlas.tsv")


def test_equal_risk_half_credit_and_constant_outcome():
    equal = fragility._metrics([(0.2, 1), (0.2, 0)])
    assert equal["pairs"] == 1 and equal["concordant"] == 0.5
    negative = fragility._metrics([(0.1, 0), (0.3, 0)])
    counts = fragility._aggregate([{"claim": negative}], "claim")
    assert counts["status"] == "no_comparable_pairs"
    assert counts["c_index_1m"] is None and counts["brier_1m"] == pytest.approx(0.05)
