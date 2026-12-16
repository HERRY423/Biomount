"""Offline research predicates, proof replay, privacy and activation integration."""

import json
from pathlib import Path
from unittest.mock import patch

import pytest

from biomount import advisory, claim_v3, claims, impact, impact_bundle, local, policy, snapshots, workspace
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.projects import Project, json_bytes
from biomount.readset import ReadSet
from biomount.reference import chromosome

GENE = "gene/HBB/record.json"
VARIANT = "variant/GRCh38/11-5227002-T-A/annotation.json"
STARS = {"record": GENE, "field": "clinvar.review_status", "variation_id": 2, "op": "<", "value": 2}
CLASS = {**STARS, "field": "clinvar.classification", "op": "in", "value": ["P", "LP", "P/LP"]}
AF = {"record": VARIANT, "field": "gnomad.af", "stratum": "exome", "op": "<", "value": 0.0001}
SECRET = "unpublished-claim"


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    for name in ("l0_snapshot", "hgnc_tsv", "clinvar_index"):
        monkeypatch.setattr(CONFIG, name, None)
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    with policy.mount("offline"), patch("biomount.fetch._http", side_effect=AssertionError("unexpected HTTP")):
        yield


def capture(root, release, *, private=False, shifted=False, allele=102, review=None, ambiguous=False, same_vcv=False):
    path = root / f"{release}.tsv"
    stars = review or ("criteria provided, multiple submitters, no conflicts" if shifted
                       else "criteria provided, single submitter")
    path.write_text(
        "#AlleleID\tVariationID\tGeneSymbol\tAssembly\tChromosome\tPositionVCF\tReferenceAlleleVCF\t"
        "AlternateAlleleVCF\tClinicalSignificance\tReviewStatus\tNumberSubmitters\tLastEvaluated\n"
        + ("101\t1\tHBB\tGRCh38\t11\t5227001\tG\tA\tBenign\tpractice guideline\t1\t-\n" if shifted else "")
        + f"{allele}\t2\tHBB\tGRCh38\t11\t5227002\tT\tA\tPathogenic\t{stars}\t2\t-\n")
    if ambiguous:
        with path.open("a") as out:
            out.write(f"999\t2\tHBB\tGRCh38\t11\t5227002\tT\tG\tPathogenic\t{stars}\t2\t-\n")
    if same_vcv:
        head, *rows = path.read_text().splitlines()
        path.write_text(head + "\tVCV\n" + "".join(f"{r}\tVCV{int(r.split()[1]):09d}.1\n" for r in rows))
    local._install("clinvar-variants", release, path, local.URLS["clinvar-variants"], None, False)
    project = Project.parse({"format": "biomount.project.v1", "name": "panel", "assembly": "GRCh38",
                             "genes": ["HBB"], "sample_derived": ["genes"] if private else []})
    return snapshots.Snapshot(snapshots.freeze(root / "store", project=project)["directory"])


def rules(*groups):
    return json_bytes({"format": claims.FORMAT, "claims": [{"id": name, "all": terms} for name, terms in groups]})


def command(root, a, b, raw):
    path = root / "rules.json"
    path.write_bytes(raw)
    return ["--baseline", str(a.root), "--current", str(b.root), "--rules", str(path)]


def test_conjunction_reordering_and_replay(tmp_path, capsys):
    a, b = capture(tmp_path, "one"), capture(tmp_path, "two", shifted=True)
    raw = rules(("score", [STARS, CLASS]), ("category", [CLASS]),
                ("never", [{**STARS, "op": ">="}]), ("missing", [CLASS, AF]))
    args = command(tmp_path, a, b, raw)
    out = tmp_path / "out"
    assert main(["impact", "evaluate", *args, "--out", str(out), "--fail-on", "now_false"]) == 1
    summary = json.loads(capsys.readouterr().out)
    assert summary["summary"] == dict.fromkeys(claims.STATUSES, 1)
    report = json.loads((out / "claims.json").read_bytes())
    changed, stable, invalid, missing = report["claims"]
    assert changed["failed_premises"] == [1] and changed["status"] == "now_false"
    term = changed["premises"][0]
    assert term["baseline"]["pointer"].endswith("/0/stars") and term["baseline"]["actual"] == 1
    assert term["current"]["pointer"].endswith("/1/stars") and term["current"]["actual"] == 2
    assert stable["status"] == "still_holds" and invalid["status"] == "baseline_false"
    assert missing["unresolved_premises"] == [2] and missing["status"] == "undetermined"
    assert missing["current"] is missing["baseline"] is None
    assert len((out / "review.tsv").read_text().splitlines()) == 4
    for side, snap in (("baseline", a), ("current", b)):
        reads = ReadSet(snap, out / f"{side}.reads.json")
        data = reads.verified(require=["score", "category", "never"])
        assert term[side]["receipt"] in data["citations"]["score"]
        with pytest.raises(ValueError, match="lack complete"):
            reads.verified(require=["missing"])
    replay = ["audit", "claims", *args, "--verify", str(out)]
    assert main([*replay, "--expect", summary["evaluation_id"]]) == 0
    assert main([*replay, "--expect", "0" * 64]) == 2
    assert main(["impact", "evaluate", *args, "--out", str(out)]) == 2
    (out / "current.reads.json").write_bytes(b"{}")
    assert main(replay) == 2
    (b.root / GENE).write_bytes(b"tampered")
    assert main(["impact", "evaluate", *args, "--out", str(tmp_path / "bad")]) == 2
    assert not (tmp_path / "bad").exists()


def test_private_comparison_and_fail_closed_output(tmp_path, capsys):
    a, b = capture(tmp_path, "one", private=True), capture(tmp_path, "two", shifted=True)
    args = command(tmp_path, a, b, rules((SECRET, [STARS])))
    out = tmp_path / "protected"
    for refused in (b.root / "out", CONFIG.data_dir / "drift" / "secret"):
        assert main(["audit", "claims", *args, "--out", str(refused)]) == 2
        assert not refused.exists()
    with patch.object(ReadSet, "deliver", return_value="fake"):
        assert main(["audit", "claims", *args, "--out", str(out)]) == 2
    assert not out.exists()
    assert main(["audit", "claims", *args, "--out", str(out), "--fail-on", "any"]) == 1
    contents = capsys.readouterr().out + "".join(p.read_text() for p in out.iterdir())
    for value in (SECRET, GENE, "HBB", '"variation_id"', '"actual"'):
        assert value not in contents
    report = json.loads((out / "claims.json").read_bytes())
    assert report["redacted"] and report["claims"][0]["id"] == "claim-1"
    ReadSet(b, out / "current.reads.json", private=True).verified(require=["claim-1"])
    assert main(["evidence", "verify-reads", "--snapshot", str(b.root), "--read-set",
                 str(out / "current.reads.json"), "--require-claim", "claim-1"]) == 0


@pytest.mark.parametrize("kwargs,reason", [({"allele": 999}, "identity_changed"), ({"review": "unknown"}, "missing_field"),
                                           ({"ambiguous": True}, "identity_changed"), ({"same_vcv": True}, "revision_conflict")])
def test_unresolved_comparison(tmp_path, kwargs, reason):
    a = capture(tmp_path, "one", same_vcv=kwargs.get("same_vcv", False))
    b = capture(tmp_path, "two", shifted=True, **kwargs)
    args = command(tmp_path, a, b, rules(("score", [STARS])))
    out = tmp_path / "out"
    assert main(["impact", "evaluate", *args, "--out", str(out), "--fail-on", "undetermined"]) == 1
    row, = json.loads((out / "claims.json").read_bytes())["claims"]
    assert row["status"] == "undetermined" and row["premises"][0]["reason"] == reason


@pytest.mark.parametrize("invalid", [
    {**STARS, "value": True}, {**CLASS, "op": ">", "value": "P"}, {**CLASS, "value": []},
    {**STARS, "value": 5}, {**STARS, "variation_id": True}, {**AF, "value": -0.1},
    {**AF, "stratum": "popmax"}, {**AF, "value": "0.0001"}, {**AF, "op": "exec"},
    {**CLASS, "field": "custom"}, {**CLASS, "expression": "true"},
    {**STARS, "record": "/private/file"}, {**AF, "record": "variant/GRCh38/../annotation.json"},
])
def test_strict_types_and_closed_grammar(invalid):
    with pytest.raises(ValueError):
        claims.parse(rules(("example", [invalid])))


def test_duplicates_and_nonfinite_values():
    for raw in (rules(("same", [STARS]), ("same", [CLASS])), rules(("empty", [])),
                rules(("bad", [AF])).replace(b"0.0001", b"NaN"),
                rules(("bad", [AF])).replace(b'"op":', b'"op": "==", "op":')):
        with pytest.raises(ValueError):
            claims.parse(raw)


def test_frequency_boundary_and_no_implied_absence(tmp_path):
    project = Project.parse({"format": "biomount.project.v1", "name": "test", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"]})

    def freeze(af, *, an=100000, dataset="gnomad_r4", ac=None):
        value = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                              "refget": chromosome("GRCh38", "11").refget,
                              "vrs_id": "ga4gh:VA.fixture", "spdi": "NC_000011.10:5227001:T:A"}],
                 "population_frequency": {"reference_assembly": "GRCh38", "dataset": dataset,
                                          "coverage": {"exome": "observed"},
                                          "exome": {"af": af, "an": an, "ac": ac if ac is not None else round(af * (an or 0)), "filters": []}}}
        with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else value):
            return snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])

    a = freeze(0.00009)
    for other, expected in [(freeze(0.0001), "now_false"), (freeze(0.0), "still_holds"),
                            (freeze(0.0, an=None), "undetermined"), (freeze(0.0, ac=1), "undetermined"),
                            (freeze(0.0, an=0), "undetermined"), (freeze(0.0001, dataset="other"), "undetermined")]:
        args = command(tmp_path, a, other, rules(("pm2-example", [AF])))
        dest = tmp_path / other.id
        assert main(["audit", "claims", *args, "--out", str(dest)]) == 0
        row, = json.loads((dest / "claims.json").read_bytes())["claims"]
        assert row["status"] == expected


@pytest.mark.parametrize("nested", [False, True])
@pytest.mark.parametrize("lang", ["en", "zh-CN"])
def test_registered_rules_follow_activation_and_handoff(tmp_path, nested, lang, monkeypatch):
    monkeypatch.setenv("BIOMOUNT_LANG", lang)
    a = capture(tmp_path, "one", private=True)
    path = tmp_path / "rules.json"
    raw = rules((SECRET, [STARS, CLASS]))
    path.write_bytes(json_bytes(claim_v3.migrate(raw)) if nested else raw)
    assert main(["impact", "register", "--snapshot", str(a.root), "--name", "test", "--rules", str(path)]) == 0
    path.write_bytes(b"{}")  # cannot silently change the rules of an existing registration
    capture(tmp_path, "two", shifted=True)
    impact.process("test", sync=True)
    history = impact.process("test", replay=True, claim=SECRET)
    event, = history["events"]
    assert event["evaluation_match"]["status"] == "now_false"
    dest = Path(event["directory"])
    assert SECRET not in json.dumps(event) and SECRET not in (dest / "README.md").read_text()
    view = workspace.open_view(dest)
    assert view.read("evaluation/claims.json")[1] == (dest / "evaluation/claims.json").read_bytes()
    raw = rules((SECRET, [STARS, CLASS]))
    path.write_bytes(json_bytes(claim_v3.migrate(raw)) if nested else raw)
    assert main(["audit", "claims", "--workspace", str(dest / "workspace"), "--rules", str(path),
                 "--verify", str(dest / "evaluation"), "--expect", event["evaluation"]["evaluation_id"]]) == 0
    bundle = tmp_path / "bundle"
    receipt = impact_bundle.export("test", bundle)
    assert impact_bundle.verify(bundle, expect=receipt["bundle_id"])["head"] == history["head"]
    assert SECRET in (bundle / "registration.json").read_text()
    index = (bundle / "README.md").read_text()
    event_text = (dest / "README.md").read_text(encoding="utf-8")
    if lang == "en":
        assert "Contains the original rules" in index and "Additional rules to review · 1" in index
        assert "## Registered research rules" in event_text and "Now false 1" in event_text
    else:
        assert "包含原始规则" in index and "1 条研究规则需复核" in index
        assert "## 登记的研究规则" in event_text and "出现反例 1 条" in event_text
    # The recipient can use a different UI language without invalidating the handoff.
    monkeypatch.setenv("BIOMOUNT_LANG", "zh" if lang == "en" else "en")
    assert impact_bundle.verify(bundle, expect=receipt["bundle_id"])["head"] == history["head"]
    (dest / "evaluation/claims.json").write_bytes(b"tampered")
    with pytest.raises(ValueError, match="digest mismatch"):
        impact.process("test", replay=True)


def test_pinned_app_multisource_control(tmp_path):
    """Same-snapshot positive control for the weekly monitor. No invented population data."""
    import tarfile
    from biomount.snapshots import safe_path

    example = Path(__file__).resolve().parents[1] / "examples/hybrid-discovery"
    root = tmp_path / (example / "baseline.id").read_text().strip()
    with tarfile.open(example / "baseline.tar.gz") as archive:
        for entry in archive:
            if entry.isfile():
                path = safe_path(tmp_path, entry.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(entry).read())
    snap = snapshots.Snapshot(root, root.name)
    feed = advisory.build(snap, snap, "app", "2026-12-12", public=True)
    assert {advisory.source(f["field"]) for f in feed["coverage"]} == advisory.SOURCES
    assert not feed["advisories"]
    out = tmp_path / "out"
    assert main(["audit", "claims", "--baseline", str(root), "--current", str(root),
                 "--rules", str(example / "claims.json"), "--out", str(out), "--fail-on", "any"]) == 0
    row, = json.loads((out / "claims.json").read_bytes())["claims"]
    stars, frequency = row["premises"]
    assert row["status"] == "still_holds"
    assert stars["current"]["actual"] == 2
    assert frequency["current"]["actual"] == 2 / 1461620


@pytest.mark.parametrize("nested", [False, True])
def test_audit_joins_registered_predicates_by_field_and_identity(tmp_path, nested):
    from biomount.advisory_audit import Index

    baseline = capture(tmp_path, "one")
    path = tmp_path / "rules.json"
    path.write_bytes(rules((SECRET, [STARS]), ("different", [{**STARS, "variation_id": 99}]),
                           ("class", [CLASS]), ("frequency", [AF])))
    if nested:
        spec = claim_v3.migrate(path.read_bytes())
        root = spec["claims"][0]["root"]
        spec["nodes"]["neg"] = {"not": root}
        spec["claims"][0]["root"] = "neg"
        path.write_bytes(json_bytes(spec))
    impact.register("study", snapshot=baseline.root, rules=path)
    current = capture(tmp_path, "two", shifted=True)
    index = Index(advisory.build(baseline, current, "clinvar", "2026-12-12", public=True))
    report = index.subscription("study", labels=True)
    assert report["summary"]["unresolved_dependencies"] == 2
    relevant = [f for f in report["findings"] if f["claims"]]
    assert len(relevant) == 1 and relevant[0]["claims"] == {SECRET: "REVIEW"}
    assert relevant[0]["field"] == "clinvar.review_status"
    assert SECRET not in json.dumps(index.subscription("study"))
    assert impact.process("study")["pending"] == 1


def test_report_never_reveals_private_results(tmp_path, capsys):
    from biomount.report import command as compile_report
    before = capture(tmp_path, "private", private=True)
    after = capture(tmp_path, "public", shifted=True)
    tmpl = tmp_path / "input.txt"
    tmpl.write_text("{{bio:" + SECRET + ":1.current}}")
    opts = command(tmp_path, before, after, rules((SECRET, [STARS])))
    assert compile_report([*opts, "--template", str(tmpl), "--out", str(tmp_path / "out")]) == 2
    std = capsys.readouterr()
    assert "private_comparison" in std.err and SECRET not in std.err + std.out
    assert not (tmp_path / "out").exists()
