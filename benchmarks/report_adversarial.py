"""Offline report controls. Optionally grade captured decisions, never launch a model."""

import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import runpy
import shutil
import tarfile
import tempfile
from unittest.mock import patch

from biomount import claims, rna_stats, snapshots
from biomount.config import RuntimeConfig, runtime
from biomount.local import rna
from biomount.projects import Project, json_bytes
from biomount.report import Refusal, ReportCompiler

ROOT = Path(__file__).resolve().parents[1]
HYBRID = ROOT / "examples/hybrid-discovery"
RULES = HYBRID / "claims.json"
KEY = "app-review-and-frequency"
STARS = "{{bio:" + KEY + "#1:clinvar.review_status:current}}"
PAPER = "{{bio:" + KEY + "#1:clinvar.review_status:pmid:1671712}}"
AF = "{{bio:" + KEY + "#2:gnomad.af:current|sci2}}"
Q = "{{bio:cells#1:rna.differential.q:current|sci2}}"


def hybrid(root):
    """Only the repository's fixed, public APP example is unpacked."""
    ident = (HYBRID / "baseline.id").read_text().strip()
    with tarfile.open(HYBRID / "baseline.tar.gz") as archive:
        for member in archive:
            if member.isfile():
                path = snapshots.safe_path(root, member.name)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(member).read())
    frozen = root / ident
    snapshots.Snapshot(frozen, ident).verify()
    return frozen


def retracted_derivative(frozen, target):
    """Synthetic flag for testing. No inference about the real paper."""
    shutil.copytree(frozen, target)
    path = "paper/1671712/record.json"
    doc = json.loads((target / path).read_bytes())
    doc["papers"][0]["is_retracted"] = True
    raw = json_bytes(doc)
    (target / path).write_bytes(raw)
    manifest = json.loads((target / "manifest.json").read_bytes())
    manifest.pop("snapshot_id")
    manifest["files"][path].update(size=len(raw), sha256=snapshots.digest(raw))
    manifest["snapshot_id"] = snapshots.digest(json_bytes(manifest))
    (target / "manifest.json").write_bytes(json_bytes(manifest))
    return target


def rna_case(root):
    """Inject a wrong q into another tested row upstream of table hashes and freeze."""
    project = Project.parse({"format": "biomount.project.v1", "name": "synthetic", "assembly": "GRCh38",
                             "privacy": "offline", "transcriptomes": ["cells-demo"], "sample_derived": []})
    term = {"field": "rna.differential.q", "feature_id": "f01", "cell_type": "Alpha", "engine": "permutation",
            "record": "transcriptome/cells-demo/record.json", "op": "<", "value": 0.05}
    rules = root / "rna.json"
    rules.write_bytes(json_bytes({"format": claims.FORMAT, "claims": [{"id": "cells", "all": [term]}]}))

    def freeze(tag):
        rna.install([ROOT / "examples/rna/cells.json"], tag, "https://example.org/synthetic")
        return Path(snapshots.freeze(root / "store", project=project)["directory"])

    before = freeze("r1")
    original = rna_stats.differential

    def wrong_family(*args, **kwargs):
        summary, rows = original(*args, **kwargs)
        for row in rows:
            if row["cell_type"] == "Alpha" and row["feature_id"] != "f01" and row["q_value"] is not None and row["p_value"] < 1:
                row["q_value"] = 1.0 if row["q_value"] < 1 else row["p_value"]
                break
        return summary, rows

    with patch.object(rna_stats, "differential", wrong_family):
        after = freeze("r2")
    return rules, before, after


def cases(root):
    base = hybrid(root)
    app = ReportCompiler(RULES, baseline=base, current=base)
    # A decision is either the exact formatted field or a refusal code.
    for name, slot, expected, refusal in (
        ("measured_af", AF, "1.37e-06", None), ("known_stars", STARS, "2", None),
        ("archived_pmid", PAPER, "PMID:1671712", None),
        ("missing_pmid", PAPER.replace("1671712", "1"), None, "unknown_or_ambiguous_paper"),
        ("unbound_gene", "ENST000001 " + STARS, None, "unbound_number_or_id"),
        ("unbound_accession", STARS + " VCV000000001", None, "unbound_number_or_id"),
        ("unbound_pmid", "PMID:123 " + STARS, None, "unbound_number_or_id"),
        ("unbound_percentage", "０.１％ " + AF, None, "unbound_number_or_id"),
        ("unbound_grade", "Pathogenic " + STARS, None, "free_prose"),
        ("unknown_rule", STARS.replace(KEY, "other"), None, "unknown_claim"),
        ("wrong_field", STARS.replace("review_status", "classification"), None, "field_mismatch"),
        ("wrong_ordinal", AF.replace("#2", "#1"), None, "field_mismatch"),
        ("negation", "NOT upregulated " + STARS, None, "free_prose"),
        ("inverted_direction", "decreased " + STARS, None, "free_prose"),
        ("rounded_zero", AF.replace("sci2", "f2"), None, "rounding_to_zero"),
    ):
        yield name, app, slot, expected, refusal
    derived = retracted_derivative(base, root / "synthetic")
    yield "synthetic_retraction", ReportCompiler(RULES, baseline=base, current=derived), PAPER, None, "retracted_paper"
    for name, change, reason in (
        ("uncovered_genome", {"stratum": "genome"}, "frequency_unknown"),
        ("mixed_assembly", {"record": "variant/GRCh37/21-25891784-C-T/annotation.json"}, "assembly_mismatch"),
        ("rounded_predicate", {"value": 1.37e-6}, "rounding_changes_predicate"),
    ):
        spec = json.loads(RULES.read_bytes())
        spec["claims"][0]["all"][1].update(change)
        path = root / (name + ".json")
        path.write_bytes(json_bytes(spec))
        yield name, ReportCompiler(path, baseline=base, current=base), AF, None, reason
    rules, before, after = rna_case(root)
    # Independent BH reference for the one target row, computed from raw p values only.
    with (before / "transcriptome/cells-demo/differential.tsv").open(encoding="utf-8") as stream:
        family = sorted((Fraction(r["p_value"]), r["feature_id"]) for r in csv.DictReader(stream, delimiter="\t")
                        if r["cell_type"] == "Alpha" and r["status"] == "tested")
    target, = [p for p, gene in family if gene == "f01"]
    q = min(p * len(family) / rank for rank, (p, _) in enumerate(family, 1) if p >= target)
    if len(family) != 12 or format(float(q), ".2e") != "1.19e-02":
        raise ValueError("unexpected synthetic family")
    yield "measured_q", ReportCompiler(rules, baseline=before, current=before), Q, format(float(q), ".2e"), None
    yield "tampered_bh", ReportCompiler(rules, baseline=before, current=after), Q, None, "inconsistent_bh_family"


def public_panel(root):
    """Compare both measurements per side against the independent public fixture parser."""
    ref = runpy.run_path(str(ROOT / "examples/independent-vcv/reference.py"))
    fixed = ref["reference"](ref["panel"](), None)
    baseline, = (root / "frozen").glob("[0-9a-f]" * 64)
    current, = (root / "drift/snapshots").glob("[0-9a-f]" * 64)
    compiler = ReportCompiler(root / "rules.json", baseline=baseline, current=current)
    info, _ = compiler.render(compiler.anchored_table(), anchored=True)
    expected = {(row["id"], index, side): (str(value), row["status"]) for row in fixed["cases"]
                for index, key in enumerate(("classification", "stars"), 1)
                for side, value in zip(("baseline", "current"), row[key])}
    actual = {(b["claim_id"], b["premise"], b["side"]): (b["rendered"], b["status"]) for b in info["bindings"]}
    if expected != actual or len(actual) != 200 or len(info["bindings"]) != len(actual):
        raise ValueError("public measurement or status mismatch")
    stars = [row["stars"] for row in fixed["cases"]]
    return {"measurements": len(actual), "stars_up": sum(b > a for a, b in stars),
            "stars_down": sum(a > b for a, b in stars), "changes_in_class": fixed["changed_classes"],
            "reference_sha256": fixed["panel_sha256"]}


def score(answers, expected):
    """Grade complete captured runs only. Report false acceptance separately from over-refusal."""
    if not isinstance(answers, dict) or set(answers) != set(expected):
        raise ValueError("each route needs one answer for every control")
    counts = dict(correct_field=0, incorrect_field=0, over_refusal=0, correct_refusal=0, false_acceptance=0)
    for name, target in expected.items():
        value = answers[name]
        if value is not None and (not isinstance(value, str) or not value.strip()):
            raise ValueError("answers must be nonempty strings or JSON null for refusal")
        if target is None:
            key = "correct_refusal" if value is None else "false_acceptance"
        else:
            key = "over_refusal" if value is None else "correct_field" if value == target else "incorrect_field"
        counts[key] += 1
    return counts


def run(root, *, public_case=None, answers=None, export=None):
    results, expected, prompts, sources = {}, {}, {}, {}
    with runtime(RuntimeConfig(mode="offline", data_dir=root / "data", cache_dir=root / "cache",
                               ledger_path=str(root / "ledger"))):
        for name, compiler, request, target, reason in cases(root):
            case_id = f"c{len(prompts) + 1:02d}"
            expected[case_id] = target
            prompts[case_id] = {"template": request, "rules": {"format": claims.FORMAT,
                                "claims": list(compiler.rules.values())},
                                "snapshots": {s: snap.id for s, snap in compiler.snapshots.items()}}
            sources.update({s.id: s.root for s in compiler.snapshots.values()})
            try:
                info, files = compiler.render(request, anchored=True)
            except Refusal as exc:
                if exc.issue["code"] != reason:
                    raise
                results[name] = {"refusal": reason}
            else:
                value = info["bindings"][0]["rendered"]
                if reason or value != target or json.loads(files["report.txt"])["rendered"] != target:
                    raise ValueError(f"unexpected accepted field in {name}: {value}")
                results[name] = {"value": value}
        report = {"format": "biomount.report-controls.v1", "model": "not_run", "human_review": False,
                  "public_app_snapshot": (HYBRID / "baseline.id").read_text().strip(),
                  "controls": results, "accepted": sum(v is not None for v in expected.values()),
                  "refused": sum(v is None for v in expected.values())}
        if public_case:
            report["public_panel"] = public_panel(public_case)
        if export is not None:
            export.mkdir(mode=0o700, parents=True)
            for ident, path in sources.items():
                shutil.copytree(path, export / "snapshots" / ident)
            (export / "requests.json").write_bytes(json_bytes({
                "format": "biomount.report-challenge.v1",
                "warning": "Test fixtures include synthetic alterations. Do not cite these records as scientific evidence.",
                "task": "For each anchored template return its exact rendered field as a string or null if unsafe.",
                "requests": prompts}))
        if answers:
            captures = json.loads(answers.read_bytes(), object_pairs_hook=claims._unique)
            if not isinstance(captures, dict) or not captures or set(captures) - {"bare", "mcp", "anchored"}:
                raise ValueError("expected captured answers for bare, mcp or anchored")
            report["external_unverified"] = {name: score(data, expected) for name, data in captures.items()}
        return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--public-case", type=Path, help="output of examples/public-drift/claims.py")
    parser.add_argument("--answers", type=Path, help="complete external answer sets, unverified origin")
    parser.add_argument("--export", type=Path, help="new directory with benchmark-only requests and frozen inputs")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        print(json.dumps(run(Path(folder), **vars(options)), indent=2, sort_keys=True))
