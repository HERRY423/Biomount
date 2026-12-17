"""Restricted text grammar, graph proof paths, and guarded measurements from frozen evidence."""

import json
from pathlib import Path
import shutil
import tarfile
from unittest.mock import patch

import pytest

from biomount import claim_dsl, claim_v3, claims, drift, incremental, policy, snapshots
from biomount.brief_cli import main
from biomount.config import CONFIG
from biomount.local import rna
from biomount.projects import Project
from biomount.readset import ReadSet
from biomount.reference import chromosome

ROOT = Path(__file__).resolve().parents[1]
RECORD = "variant/GRCh38/11-5227002-T-A/annotation.json"
RNA = "rna.differential(study=cells-demo, gene=f01, cell_type=Alpha, engine=permutation)"


@pytest.fixture(autouse=True)
def local_only(tmp_path, monkeypatch):
    for name, value in {"data_dir": tmp_path / "data", "cache_dir": tmp_path / "cache",
                        "ledger_path": str(tmp_path / "ledger"), "l0_snapshot": None,
                        "hgnc_tsv": None, "clinvar_index": None}.items():
        monkeypatch.setattr(CONFIG, name, value)
    with policy.mount("offline"), patch("biomount.fetch._http", side_effect=AssertionError("unexpected HTTP")):
        yield


def evaluate(spec, a, b):
    snaps = {"baseline": a, "current": b}
    _, files = claims.evaluate(snaps, drift.compare(**snaps), spec)
    assert spec["format"] == claim_v3.FORMAT
    assert set(files) == set(claims.GRAPH_FILES)
    doc = json.loads(files["claims.json"])
    if not doc["redacted"]:
        claim_v3.verify(doc, files)
    return doc, files


def legacy_fixture(spec):
    """Exercise the historical flat Rust preview and slot renderer on the same conjunctions."""
    assert not any("any" in node or "not" in node for node in spec["nodes"].values())
    return {"format": claims.FORMAT,
            "claims": [{"id": k, "all": terms} for k, terms in claims.predicates(spec).items()]}


def test_compile_cli_and_verified_identifier_lookup(tmp_path, capsys):
    example = ROOT / "examples/hybrid-discovery"
    root = tmp_path / (example / "baseline.id").read_text().strip()
    with tarfile.open(example / "baseline.tar.gz") as archive:
        for entry in archive:
            if entry.isfile():
                path = snapshots.safe_path(tmp_path, entry.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(entry).read())
    vrs = "ga4gh:VA.luB18IWQEbhi_3Uuqg_-efEW3TJ4c_i9"
    source = tmp_path / "rules.claim"
    source.write_text(f"""# Select the same archived record by two stable identifiers.
claim app:
  clinvar.review_stars(VCV000018088, gene=APP) >= 2,
  gnomad.af(VRS:{vrs}, exome) < 1e-4.
claim insufficient: gnomad.af({vrs}, popmax) < 1e-4.
claim observed: PM2({vrs}, exome, dataset=gnomad_r4, min_an=1000, threshold=1e-4).
""")
    out = tmp_path / "rules.json"
    cmd = ["claim", "compile", "--input", str(source), "--out", str(out)]
    assert main(cmd) == 2
    assert not out.exists()
    # This study's VCV occurs in both the gene and the variant record.
    with pytest.raises(ValueError, match="one matching"):
        claim_dsl.compile_rules(source.read_text().replace(", gene=APP", ""), root)
    assert main([*cmd, "--baseline", str(root)]) == 0
    assert "VCV" not in capsys.readouterr().out
    assert main([*cmd, "--baseline", str(root)]) == 2
    snap = snapshots.Snapshot(root)
    report, _ = evaluate(claim_v3.parse(out.read_bytes()), snap, snap)
    first, second, third = claim_v3.presentation(report)
    assert first["status"] == "still_holds" and first["premises"][1]["vrs_id"] == vrs
    assert second["premises"][0]["reason"] == "missing_population_maximum"
    assert third["premises"][0]["reason"] == "missing_or_failed_filters"
    assert main(["claim", "compile", "--input", str(source), "--baseline", str(root),
                 "--out", str(root / "forbidden.json")]) == 2


def test_category_and_scientific_notation():
    spec = claim_dsl.compile_rules("""
claim marker:
  clinvar.classification(VCV000598618, gene=BRAF) in {Pathogenic, Likely_pathogenic, P/LP},
  clinvar.submitters(VCV000598618, gene=BRAF) >= 3.
claim down:
  rna.differential(study=airway, gene=feature1, engine=edgeR).log2fc < -1.25e+0.
""")
    first, second = claims.predicates(spec).values()
    assert first[0]["value"] == ["P", "LP", "P/LP"]
    assert first[0]["record"] == "gene/BRAF/record.json"
    assert second[0]["cell_type"] == "bulk" and second[0]["value"] == -1.25


@pytest.mark.parametrize("condition", [
    "clinvar.classification(VCV000598618, gene=BRAF) in {}.",
    "clinvar.review_stars(VCV000598618, gene=BRAF, gene=ALK) < 2.",
    "clinvar.review_stars(VCV000598618, gene=BRAF) < 2",
    "clinvar.review_stars(VCV000598618.1, gene=BRAF) >= 2.",
    "clinvar.review_stars(VCV000598618, gene=BRAF) < 2. trailing",
    "clinvar.review_stars(VCV000598618, gene=BRAF) < __import__('os').",
    "clinvar.review_stars(VCV000598618, gene=../x) < 2.",
    f"PM2(record={RECORD}, dataset=gnomad_r4, stratum=exome, threshold=1e-4).",
    f"BA1(record={RECORD}, dataset=gnomad_r4, stratum=exome, min_an=1000).",
    f"PS4(record={RECORD}, value=1).",
    RNA + ".q < NaN.",
    RNA + ".q < 1e-9999.",
    RNA + ".log2fc < -1e9999.",
    RNA + ".q < 0.05 or anything.",
    RNA + ".q < 1.5.",
    RNA + ".q <= 0.1. claim example: " + RNA + ".q < 1.",
])
def test_reject_invalid_source(condition):
    with pytest.raises(ValueError):
        claim_dsl.compile_rules("claim example: " + condition)


def test_frequency_templates_and_counterexample_receipts(tmp_path):
    project = Project.parse({"format": "biomount.project.v1", "name": "test", "assembly": "GRCh38",
                             "variants": ["11-5227002-T-A"]})

    def freeze(ac):
        raw = {"results": [{"assembly": "GRCh38", "normalization_status": "normalized",
                            "refget": chromosome("GRCh38", "11").refget,
                            "vrs_id": "ga4gh:VA.fixture", "spdi": "NC_000011.10:5227001:T:A"}],
               "population_frequency": {"reference_assembly": "GRCh38", "dataset": "gnomad_r4",
                                         "coverage": {"exome": "observed"},
                                         "exome": {"af": ac / 10000, "an": 10000, "ac": ac, "filters": []}}}
        with patch("biomount.snapshots.acquire", side_effect=lambda kind, *_: {} if kind == "releases" else raw):
            return snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])

    a, b = freeze(1), freeze(2)
    args = f"record={RECORD}, stratum=exome, dataset=gnomad_r4, min_an=1000, threshold=2e-4"
    spec = claim_dsl.compile_rules(f"""
claim below: PM2({args}).
claim above: BA1({args}), BS1({args}).
claim limited: PM2({args.replace("min_an=1000", "min_an=20000")}).
claim unsupported: PS4(record={RECORD}), PP3(record={RECORD}).
""")
    result, files = evaluate(spec, a, b)
    below, above, limited, unsupported = claim_v3.presentation(result)
    assert below["status"] == "now_false" and above["status"] == "baseline_false" and above["logical"]["current"] is True
    assert limited["premises"][0]["reason"] == "insufficient_allele_number"
    assert unsupported["status"] == "undetermined" and unsupported["unresolved_premises"] == [1, 2]
    leaf, = result["proof_tree"][below["root"]]["children"]
    assert [leaf] == below["witness"]["current"]
    premise = result["proof_tree"][leaf]
    assert premise["logical"] == {"baseline": True, "current": False}
    assert [premise[k]["actual"] for k in ("baseline", "current")] == [0.0001, 0.0002]
    for side, snap in (("baseline", a), ("current", b)):
        reads = ReadSet(snap, None).verified(files[side + ".reads.json"], require=["below", "above"])
        assert set(reads["citations"]) == {"below", "above"}
        assert set(reads["citations"]["below"]) == claims.receipt_keys(premise[side])
        assert reads["reads"][premise[side]["context_receipt"]]["selection"]["pointer"] == "/population_frequency"
    selectors, _ = incremental._compile(legacy_fixture(spec))
    assert len(selectors) == 6  # do not combine observation guards with different coverage requirements


@pytest.mark.parametrize("private", [False, True])
def test_rna_table_identity_privacy_and_missing_values(tmp_path, private):
    folder = shutil.copytree(ROOT / "examples/rna", tmp_path / "input")
    project = Project.parse({"format": "biomount.project.v1", "name": "demo", "assembly": "GRCh38",
                             "transcriptomes": ["cells-demo"], "sample_derived": ["transcriptomes"] if private else []})

    def freeze(release):
        rna.install([folder / "cells.json"], release, "https://example.org/synthetic-rna")
        return snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=project)["directory"])

    a = freeze("old")
    counts = folder / "cells-counts.tsv"
    lines = counts.read_text().splitlines()
    lines[1] = "\t".join([*lines[1].split("\t")[:2], *lines[5].split("\t")[2:]])
    lines[2] = "\t".join("0" if name.endswith("c") else x
                         for name, x in zip(lines[0].split("\t"), lines[2].split("\t")))
    counts.write_text("\n".join(lines) + "\n")
    b = freeze("new")
    spec = claim_dsl.compile_rules(f"""
claim responds: {RNA}.q < 0.05, {RNA}.delta_log2_cpm > 1.
claim wrong: {RNA.replace("permutation", "DESeq2")}.q < 0.05.
claim absent: {RNA.replace("f01", "missing")}.q < 0.05.
claim noFallback: {RNA}.log2fc > 1.
claim untested: {RNA.replace("Alpha", "Beta").replace("f01", "f02")}.q < 0.05.
""")
    result, files = evaluate(spec, a, b)
    active, wrong, absent, fallback, untested = claim_v3.presentation(result)
    assert active["status"] == "now_false" and not active["premises"][1]["current"]["pass"]
    assert [c["premises"][0]["reason"] for c in (wrong, absent, fallback, untested)] == [
        "engine_mismatch", "missing_row", "unsupported_effect", "untested_or_undefined"]
    if private:
        for fragment in (b"responds", b"cells-demo", b"Alpha", b'"feature_id"', b'"actual"'):
            assert fragment not in b"".join(files.values())
    else:
        assert active["premises"][1]["current"]["actual"] < 0
        from biomount.report import ReportCompiler
        rules = tmp_path / "typed-rules.json"
        rules.write_text(json.dumps(legacy_fixture(spec)))
        engine = ReportCompiler(rules, baseline=a.root, current=b.root)
        template = "{{bio:responds:1.entity}} q={{bio:responds:1.current|sci2}}"
        info, archive = engine.render(template, anchored=False)
        assert archive["report.txt"].decode().startswith("f01 q=")
        assert b"family_size" in archive["report.html"]
        assert info["bindings"][1]["receipts"]["current"] == [active["premises"][0]["current"]["receipt"]]
        with patch("biomount.row_evidence._check_adjustment", side_effect=ValueError("BH mismatch")):
            with pytest.raises(ValueError, match="BH mismatch"):
                engine.render(template, anchored=False)
    for side, snap in (("baseline", a), ("current", b)):
        reads = ReadSet(snap, None).verified(files[side + ".reads.json"], require=[active["id"]])
        assert list(reads["citations"]) == [active["id"]]
        for term in active["premises"]:
            d = reads["reads"][term[side]["receipt"]]["selection"]
            assert d["selector"]["column"] == term[side]["column"] and d["family_size"] == 12
    selectors, _ = incremental._compile(legacy_fixture(spec))
    snaps = {"baseline": a, "current": b}
    observed, redacted = incremental._observe(snaps, drift.compare(**snaps), selectors)
    assert observed[1].startswith("r-") and redacted == private
    assert observed[2:] == ["?"] * 4


@pytest.mark.parametrize("engine", ["DESeq2", "edgeR"])
def test_native_effect_uses_only_frozen_model_column(tmp_path, engine):
    """Synthetic adapter contract, not a native model comparison."""
    root = shutil.copytree(ROOT / "examples/rna", tmp_path / "input")
    path = root / "bulk.json"
    spec = json.loads(path.read_bytes())
    spec["contrast"]["engine"] = engine
    path.write_text(json.dumps(spec))
    spec = Project.parse({"format": "biomount.project.v1", "name": "demo", "assembly": "GRCh38",
                          "transcriptomes": ["bulk-demo"], "sample_derived": []})

    def fixture(directory, mode, operation, *_):
        assert mode == engine
        if operation == "fit":
            n = len((directory / "design.tsv").read_text().splitlines()) - 1
            size = len((directory / "counts.tsv").read_text().splitlines())
            (directory / "fit.txt").write_text("demo\nsynthetic\n" + "1\n" * n)
            (directory / "results.tsv").write_text("p_value\tq_value\tstatistic\tlog2_fold_change\n"
                                                  + "0.01\t0.01\t1\t-1.25\n" * size)
        return {"packages": {engine: "synthetic"}, "script_sha256": "0" * 64}

    with patch("biomount.rna_native.run", fixture):
        rna.install([path], "fixture", "https://example.org/synthetic-rna")
        snap = snapshots.Snapshot(snapshots.freeze(tmp_path / "store", project=spec)["directory"])
    predicate = f"rna.differential(study=bulk-demo, gene=f01, engine={engine})"
    rules = claim_dsl.compile_rules(f"claim decrease: {predicate}.log2fc < -1, {predicate}.q < 0.05.")
    with patch("biomount.rna_native.run", side_effect=AssertionError("must only read frozen results")):
        report, _ = evaluate(rules, snap, snap)
    (row,) = claim_v3.presentation(report)
    effect = row["premises"][0]["current"]
    assert row["status"] == "still_holds"
    assert effect["column"] == "log2_fold_change" and effect["actual"] == -1.25


def test_nested_claim_language_preserves_operator_truth_and_shared_leaves(tmp_path):
    from biomount import claim_v3, execution
    from benchmarks.report_adversarial import hybrid

    base = hybrid(tmp_path)
    vrs = "ga4gh:VA.luB18IWQEbhi_3Uuqg_-efEW3TJ4c_i9"
    a = "clinvar.review_stars(VCV000018088, gene=APP) >= 3"
    b = f"gnomad.af({vrs}, exome) < 1e-4"
    text = f"claim positive: any({a}, {b}).\nclaim negative: not(any({a}, {b}))."
    graph = claim_dsl.compile_rules(text, base)
    assert graph["format"] == claim_v3.FORMAT and len(graph["nodes"]) == 4
    assert len(claims.predicates(graph)["negative"]) == 2
    snaps = {s: snapshots.Snapshot(base) for s in ("baseline", "current")}
    result, files = claims.evaluate(snaps, drift.compare(**snaps), graph)
    doc = json.loads(files["claims.json"])
    assert doc["semantics"] == execution.CLAIM_SEMANTICS
    assert doc["software_sha256"] == execution.claim_kernel().software_sha256
    rows = claim_v3.presentation(doc)
    assert [r["status"] for r in rows] == ["still_holds", "baseline_false"]
    assert [r["logical"]["current"] for r in rows] == [True, False]
    assert [p["current"]["pass"] for p in rows[0]["premises"]] == [False, True]
    assert result["rules_sha256"] == execution.digest(graph)
    for bad in (f"not({a}, {b})", "all()", f"any({b}, {b})", "not("*70 + a + ")"*70):
        with pytest.raises(ValueError):
            claim_dsl.compile_rules("claim x: " + bad + ".", base)


def test_replay_kernel_distinguishes_decisions_from_ui(tmp_path, monkeypatch):
    from biomount import execution
    from benchmarks.report_adversarial import hybrid, RULES

    snap = snapshots.Snapshot(hybrid(tmp_path))
    snaps = {"baseline": snap, "current": snap}
    spec = claims.parse(RULES.read_bytes())
    sources = execution._installed()

    def fresh():
        execution.implementation.cache_clear()
        execution.claim_kernel.cache_clear()
        return claims.evaluate(snaps, drift.compare(**snaps), spec)[1]

    monkeypatch.setattr(execution, "_installed", lambda: sources)
    try:
        initial = fresh()
        full = execution.implementation()
        sources["report_browser.py"] = "0" * 64
        assert initial == fresh()
        assert full != execution.implementation()
        sources["claims.py"] = "1" * 64
        assert initial != fresh()
        sources["claims.py"] = "2" * 64
        changed = fresh()
        monkeypatch.setattr(execution, "CLAIM_SEMANTICS", "next")
        assert changed != fresh()
    finally:
        execution.implementation.cache_clear()
        execution.claim_kernel.cache_clear()


def test_graph_language_covers_validated_field_catalog(tmp_path):
    from benchmarks.report_adversarial import hybrid
    from biomount import claim_fields, claim_v3, report
    checks = {
        "clinvar.classification(VCV000018088, gene=APP) == Pathogenic",
        "clinvar.submitters(VCV000018088, gene=APP) >= 1",
        "clinvar.review_stars(VCV000018088, gene=APP) == 2",
        f"gnomad.af(record={RECORD}, stratum=exome) <= 0.01",
        f"gnomad.popmax(record={RECORD}) < 0.01",
        f"gnomad.an(record={RECORD}, stratum=exome) >= 10000",
        f"gnomad.ac(record={RECORD}, stratum=genome) < 10",
        f"gnomad.faf95_popmax(record={RECORD}, stratum=exome) < 1e-4",
        "gene.symbol(gene=CDK4) == CDK4", "mane.select(gene=APP) == ENST00000346798.8",
        "constraint.LOEUF(gene=APP) < 1", "constraint.pLI(gene=APP) > 0.8",
        "constraint.mis_z(gene=APP, transform=abs) >= 1.1",
        "literature.retraction(pmid=1671712) == false", f"vep.consequence(record={RECORD}) == missense_variant",
        f"{RNA}.q < 0.1", f"{RNA}.delta_log2_cpm > 1", f"{RNA}.log2fc < -2",
        f"PP3(record={RECORD})", f"PS4(record={RECORD})",
    }
    checks.update(f'{name}(ENST00000346798, record={RECORD}) == "frozen text"' for name in claim_fields.TX)
    for field, (_, _, keys) in claim_fields.TABLES.items():
        column = {"rna.sensitivity": "tested", "spatial.expression": "moran_i",
                  "spatial.regional_expression": "gene_umi", "spatial.registration": "registered_x"}.get(field, "q_value")
        args = ", ".join(k + "=key" for k in keys)
        checks.add(f"{field}(study=cells, {args}, column={column}) > 0")
    graph = claim_dsl.compile_rules("claim catalog: " + ", ".join(sorted(checks)) + ".")
    assert graph["format"] == claim_v3.FORMAT
    terms = claims.predicates(graph)["catalog"]
    required = (claims.VALID.keys() | claims.UNAVAILABLE.keys() | claim_fields.TABLES.keys()
                | claim_fields.FREQUENCY_FIELDS | claim_fields.DIRECT)
    assert {term["field"] for term in terms} == required == report.FIELD_LABELS.keys()
    assert len(set(report._field_label(t) for t in terms)) == len(required)
    assert all(t.get("predicate", {}).get("op") == "gt" for t in terms if t["field"] in claim_fields.TABLES)
    base = hybrid(tmp_path)
    rules = tmp_path / "catalog.json"
    rules.write_text(json.dumps(graph))
    compiler = report.ReportCompiler(rules, baseline=base, current=base)
    draft = compiler.call({}, name="report_template")["structuredContent"]
    assert len(draft["template"].splitlines()) == len(required)
    assert all(report._field_label(term) in draft["template"] for term in terms)
    # The presence of a template cannot make unavailable fields reportable.
    assert compiler.call({"template": draft["template"]})["isError"]


@pytest.mark.parametrize("source", [
    "literature.retraction(1671712) == 0",
    'literature.retraction(1671712) == "false"',
    "literature.retraction(1671712, pmid=1) == true",
    "literature.retraction(1, record=paper/2/record.json) == false",
    f"gnomad.an(record={RECORD}, stratum=exome) > 1.5",
    f"gnomad.ac(record={RECORD}, stratum=popmax) > 1",
    f"gnomad.faf95_popmax(record={RECORD}, stratum=joint) > 0",
    f"vep.hgvsp(record={RECORD}) == x",
    f"vep.sift(ENST00000346798.8, record={RECORD}) == x",
    "gene.symbol(gene=APP) >= APP",
    "constraint.LOEUF(gene=APP, transform=abs) < 0.2",
    "rna.differential(study=cells, column=q_value, feature_id=f01) < 0.05",
    "rna.gsea(study=cells, column=pathway, pathway=abc, cell_type=Alpha) == abc",
    "spatial.expression(study=cells, column=moran_i, feature_id=f01, unknown=x) > 0",
])
def test_graph_language_rejects_incoherent_selectors(source):
    with pytest.raises(ValueError):
        claim_dsl.compile_rules("claim rejected: " + source + ".")


def test_graph_dsl_to_mcp_to_report_on_public_archive(tmp_path):
    from benchmarks.report_adversarial import hybrid
    from biomount import report

    base = hybrid(tmp_path)
    rules = tmp_path / "public.claim"
    variant = "variant/GRCh38/21-25891784-C-T/annotation.json"
    rules.write_text(f"""
claim review: any(mane.select(gene=APP) == ENST00000346798.8,
                  literature.retraction(1671712) == false).
claim transcript: vep.sift(transcript=ENST00000346798, record={variant}) == "tolerated(0.05)".
claim counted: gnomad.an(record={variant}, stratum=exome) >= 1000,
               gnomad.ac(record={variant}, stratum=exome) >= 1.
""")
    compiler = report.ReportCompiler(rules, baseline=base, current=base)
    draft = compiler.call({}, name="report_template")["structuredContent"]
    proof, files = compiler.render(draft["template"])
    text = files["report.txt"].decode()
    assert "APP MANE Select transcript ENST00000346798.8" in text
    assert "PMID:1671712 archived retraction flag False" in text
    assert "SIFT prediction for ENST00000346798 tolerated(0.05)" in text
    assert proof["rules_sha256"] == draft["rules_sha256"]
    assert all(len(b["receipts"]["baseline"]) == 3 for b in proof["bindings"] if b["claim"] == "counted")
    for fake in ("ENST00000346799", "ENST00000346798.8", "another transcript"):
        with pytest.raises(report.Refusal):
            compiler.render(draft["template"].replace("for ENST00000346798", "for " + fake))


def test_single_ir_across_source_migration_replay_and_reports(tmp_path, capsys):
    from benchmarks.report_adversarial import hybrid
    from biomount import evaluate_claims, report
    from biomount.projects import json_bytes

    base = hybrid(tmp_path)
    source = tmp_path / "review.claim"
    term = "clinvar.review_stars(VCV000018088, gene=APP) >= 2"
    source.write_text(f"claim score: {term}. claim identical: {term}, {term}.")
    leaf = {"record": "gene/APP/record.json", "field": "clinvar.review_status",
            "op": ">=", "variation_id": 18088, "value": 2}
    legacy = tmp_path / "legacy.json"
    raw = json_bytes({"format": claims.FORMAT, "claims": [
        {"id": "score", "all": [leaf]}, {"id": "identical", "all": [leaf, leaf]}]})
    legacy.write_bytes(raw)

    graph = claim_v3.migrate(raw)
    assert graph == claim_dsl.compile_rules(source.read_text(), v3=False)
    assert graph == claims.load_rules(source, base) == claims.load_rules(legacy, base)
    assert len(graph["nodes"]) == 2
    migrated, compiled = tmp_path / "new.json", tmp_path / "compiled.json"
    assert main(["claim", "migrate", str(legacy), "--out", str(migrated)]) == 0
    assert main(["claim", "compile", "--input", str(source), "--out", str(compiled)]) == 0
    assert migrated.read_bytes() == compiled.read_bytes() == json_bytes(graph)
    assert main(["claim", "migrate", str(legacy), "--out", str(migrated)]) == 2
    assert legacy.read_bytes() == raw
    capsys.readouterr()
    directory = tmp_path / "proof"
    inputs = ["claim", "--baseline", str(base), "--current", str(base)]
    assert main([*inputs, "--rules", str(legacy), "--out", str(directory)]) == 0
    digest = json.loads(capsys.readouterr().out)["evaluation_id"]
    assert {p.name for p in directory.iterdir()} == set(claims.GRAPH_FILES)
    for path in (source, legacy, migrated, compiled):
        assert main([*inputs, "--rules", str(path), "--verify", str(directory), "--expect", digest]) == 0
        doc = evaluate_claims(path, baseline=base, current=base, verify=directory)
        assert doc["evaluation_id"] == digest
        compiler = report.ReportCompiler(path, baseline=base, current=base)
        proof, files = compiler.render(compiler.anchored_table())
        assert proof["evaluation_id"] == digest
        assert all(files[name] == (directory / name).read_bytes() for name in claims.GRAPH_FILES)
    assert len(compiler.rules["identical"]["all"]) == 1
    assert len(json.loads(raw)["claims"][1]["all"]) == 2


def test_graph_limits_are_binding_for_source_and_legacy_import(tmp_path, monkeypatch):
    from biomount.projects import json_bytes

    one = "clinvar.review_stars(VCV000018088, gene=APP) >= 2"
    source = f"claim score: {one}."
    legacy = tmp_path / "legacy.json"
    legacy.write_bytes(json_bytes(legacy_fixture(claim_dsl.compile_rules(source))))
    monkeypatch.setattr(claim_v3, "MAX_NODES", 2)
    shared = claim_dsl.compile_rules(source + f" claim repeated: {one}.")
    assert len(shared["nodes"]) == 2
    monkeypatch.setattr(claim_v3, "MAX_NODES", 1)
    for parse in (lambda: claims.load_rules(legacy, None), lambda: claim_v3.migrate(legacy.read_bytes()),
                  lambda: claim_dsl.compile_rules(source)):
        with pytest.raises(ValueError, match="graph size"):
            parse()
    assert claims.load_rules(legacy, None, legacy=True)["format"] == claims.FORMAT
