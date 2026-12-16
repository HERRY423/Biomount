"""Package-level Python calls must agree with CLI proofs without global stream capture."""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

import biomount as bm
from benchmarks.report_adversarial import RULES, STARS, hybrid
from biomount import brief_cli, claim_v3, policy, workspace
from biomount.config import CONFIG
from biomount.projects import PROJECT_FORMAT, json_bytes


@pytest.fixture(autouse=True)
def private_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "data_dir", tmp_path / "data")
    monkeypatch.setattr(CONFIG, "cache_dir", tmp_path / "cache")
    monkeypatch.setattr("biomount.fetch._http", lambda *a, **kw: pytest.fail("unexpected network"))


def test_watch_no_stdout_or_scope_leak(tmp_path, capsys):
    previous = policy.current()
    demo = bm.watch(demo=True, out=tmp_path / "review", html=tmp_path / "review.html")
    assert demo["summary"]["matches"] == 3 and demo["summary"]["uncovered"] == 4
    assert json.loads((tmp_path / "review/audit.json").read_bytes()) == demo
    assert demo["audit_id"] in (tmp_path / "review.html").read_text(encoding="utf-8")
    with ThreadPoolExecutor(max_workers=2) as pool:
        assert all(r == demo for r in pool.map(lambda _: bm.watch(demo=True), range(3)))
    for args in ({}, {"demo": True, "path": "private.vcf"}, {"demo": True, "stream": "hidden"},
                 {"path": "example.vcf", "allow_sample": True}, {"path": "example.md", "assembly": "GRCh38"},
                 {"path": "example.vcf", "assembly": "other"}, {"demo": True, "out": tmp_path / "review"}):
        with pytest.raises(ValueError):
            bm.watch(**args)
    with pytest.raises(TypeError):
        bm.watch("example.vcf", allow_sample="false")
    for args in ({"path": "a.md", "manuscript": "a.md"}, {"project": "a", "snapshot": "b"},
                 {"name": ""}, {"name": "a", "demo": True}, {"manuscript": "a", "rules": RULES},
                 {"project": "a", "draft": True}, {"snapshot": "a", "expect": ""},
                 {"manuscript": "a", "prior": "ab"}, {"snapshot": "a", "prior": [("old",)]}):
        with pytest.raises(ValueError):
            bm.watch(**args)
    assert policy.current() == previous
    captured = capsys.readouterr()
    assert not captured.out and not captured.err
    assert brief_cli.main(["watch", "--demo"]) == 0
    assert json.loads(capsys.readouterr().out) == demo


def test_watch_no_guessing_or_sample_downgrade(tmp_path, upstream):
    pytest.importorskip("pyarrow")
    from biomount import observatory
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    store = tmp_path / "release"
    pin = observatory.build(tmp_path / "baseline", tmp_path / "current", "2026-12-12", store)["release_id"]
    example = upstream("1000G_phase1.indels.b37.small.vcf.gz")
    with pytest.raises(ValueError, match="full-scope"):
        bm.watch(example, observatory=store, expect=pin)
    with pytest.raises(ValueError, match="release ID"):
        bm.watch(tmp_path / "unavailable.vcf", observatory=store, expect="0" * 64, allow_sample=True)
    audit = bm.watch(example, observatory=store, allow_sample=True, expect=pin)
    assert not audit["local_labels"] and audit["summary"]["unassessed_records"]
    assert audit["observatory"]["pinned"] and audit["feed_id"] == pin
    assert bm.watch(vcf=example, observatory=store, allow_sample=True, expect=pin) == audit


@pytest.fixture
def history(tmp_path):
    pytest.importorskip("pyarrow")
    from biomount import observatory
    from examples.observatory.demo import inputs

    inputs(tmp_path)
    a, b = tmp_path / "baseline", tmp_path / "current"
    first, second = tmp_path / "first", tmp_path / "second"
    before = observatory.build(a, b, "2026-12-01", first)["release_id"]
    head = observatory.build(b, a, "2026-12-08", second)["release_id"]
    return dict(observatory=second, expect=head, since="2026-12", prior=[(first, before)], allow_sample=True)


def test_watch_explicit_studies_and_history_match_cli(tmp_path, history, capsys):
    manuscript = tmp_path / "local paper"
    manuscript.write_text("VCV000018088.2 doi:10.0000/demo1002")
    first, pin = history["prior"][0]
    args = ["--observatory", str(history["observatory"]), "--expect", history["expect"], "--allow-sample",
            "--since", history["since"], "--prior", str(first), pin]
    audit = bm.watch(manuscript=manuscript, **history)
    assert audit["observatory"]["release_ids"] == [pin, history["expect"]]
    assert audit["observatory"]["earliest_observation"] == "2026-12-01"
    # Both VCV transitions across a reversal need review, plus one DOI.
    assert audit["summary"]["review"] == 3 and audit["summary"]["already_current"] == 0
    assert brief_cli.main(["watch", "--manuscript", str(manuscript), *args]) == 0
    assert json.loads(capsys.readouterr().out) == audit
    with pytest.raises(ValueError, match="release ID"):
        bm.watch(manuscript=tmp_path / "unavailable", **{**history, "prior": [(first, "0" * 64)]})
    snapshot = hybrid(tmp_path)
    project = tmp_path / "project"
    project.write_bytes(json_bytes({"format": PROJECT_FORMAT, "name": "local", "assembly": "GRCh38", "genes": ["APP"]}))
    dsl = tmp_path / "local.claim"
    dsl.write_text("claim local: clinvar.review_stars(VCV000018088, gene=APP) >= 2.")
    for kind, path, rules in (("snapshot", snapshot, dsl), ("project", project, RULES)):
        result = bm.watch(**{kind: path}, rules=rules, **history)
        assert not result["local_labels"] and result["input_kind"] == "snapshot"
        if kind == "snapshot":
            assert result["summary"]["claims"] == 1
            assert bm.watch(path, rules=rules, **history) == result
        assert brief_cli.main(["watch", "--" + kind, str(path), "--rules", str(rules), *args]) == 0
        assert json.loads(capsys.readouterr().out) == result


def test_registered_watch_writes_draft_only_on_request(tmp_path, monkeypatch):
    from biomount import advisory, advisory_store, impact
    from biomount.snapshots import Snapshot

    monkeypatch.setattr(CONFIG, "ledger_path", str(tmp_path / "ledger"))
    reference = Snapshot(hybrid(tmp_path))
    feed = advisory.build(reference, reference, "sdk", "2026-12-01", public=True)
    advisory_store.publish(tmp_path / "release", feed)
    advisory_store.install(tmp_path / "release", "sdk", expected=feed["feed_id"])
    project = tmp_path / "study.json"
    project.write_bytes(json_bytes({"format": PROJECT_FORMAT, "name": "local", "assembly": "GRCh38", "genes": ["APP"]}))
    impact.register("private-study", project=project)
    review = bm.watch(name="private-study", stream="sdk", out=tmp_path / "review")
    assert not (tmp_path / "review/draft.json").exists()
    assert bm.watch(name="private-study", stream="sdk", draft=True, out=tmp_path / "draft") == review
    assert b"private-study" not in (tmp_path / "draft/draft.json").read_bytes()


def test_python_replay_and_cli_parity(tmp_path, capsys):
    root = hybrid(tmp_path)
    view = tmp_path / "comparison"
    workspace.build(root, root, view)
    for call, directory, name, identifier, cli in (
        (bm.evaluate_claims, "evaluation", "claims.json", "evaluation_id", ["claim"]),
        (bm.build_report, "proof", "proof.json", "report_id", ["report", "verify"]),
    ):
        out = tmp_path / directory
        result = call(RULES, baseline=str(root), current=root, out=out)
        assert capsys.readouterr().out == ""
        assert result == json.loads((out / name).read_bytes())
        assert call(RULES, workspace=view, verify=out, expect=result[identifier]) == result
        assert brief_cli.main(cli + ["--workspace", str(view), "--rules", str(RULES), "--verify", str(out)]) == 0
        assert json.loads(capsys.readouterr().out)[identifier] == result[identifier]
        with pytest.raises(ValueError, match="unexpected result ID"):
            call(RULES, workspace=view, out=tmp_path / "invalid", expect="0" * 64)
        assert not (tmp_path / "invalid").exists()
        with pytest.raises(ValueError, match="snapshot pair"):
            call(RULES, workspace=view, baseline=root, current=root)
        with pytest.raises(ValueError, match="creation or replay"):
            call(RULES, workspace=view, out=out, verify=out)
        (out / "current.reads.json").write_bytes(b"{}")
        with pytest.raises(ValueError, match="differ from replay"):
            call(RULES, workspace=view, verify=out)


def test_typed_rules_and_controlled_reports(tmp_path):
    root = hybrid(tmp_path)
    sources = {"baseline": root, "current": root}
    graph = tmp_path / "graph.json"
    graph.write_bytes(json_bytes(claim_v3.migrate(RULES.read_bytes())))
    check = bm.evaluate_claims(graph, **sources)
    proof = bm.build_report(graph, **sources)
    assert check["evaluation_id"] == proof["evaluation_id"]
    assert proof["machine_grounded"] and not proof["human_endorsed"]
    dsl = tmp_path / "example.claim"
    dsl.write_text("claim app: clinvar.review_stars(VCV000018088, gene=APP) >= 2.")
    assert bm.evaluate_claims(dsl, **sources)["summary"]["still_holds"] == 1
    with pytest.raises(ValueError, match="incomplete_scope"):
        bm.build_report(RULES, template=STARS, **sources)
    memo = bm.build_report(graph, narrative="Figure 1 describes the review process.", **sources)
    assert memo["verified_evidence_sha256"] == proof["report_id"]
    assert not memo["machine_grounded"] and not memo["narrative_verified"]
    with pytest.raises(ValueError, match="contradiction_in_narrative"):
        bm.build_report(graph, narrative="VCV000018088 is benign.", **sources)


@pytest.fixture
def r_client(monkeypatch):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript unavailable")
    if subprocess.run(["Rscript", "--vanilla", "-e", "quit(status=!requireNamespace('jsonlite', quietly=TRUE))"]).returncode:
        pytest.skip("optional R jsonlite unavailable")
    monkeypatch.setenv("BIOMOUNT_PYTHON", sys.executable)
    return Path(bm.__file__).with_name("sdk.R")


def test_optional_r_bridge(tmp_path, r_client):
    root = hybrid(tmp_path)
    script = tmp_path / "client.R"
    script.write_text("""
args <- commandArgs(trailingOnly = TRUE)
source(args[[1]])
a <- biomount_watch(demo = TRUE, out = args[[4]])
e <- biomount_evaluate_claims(args[[2]], baseline = args[[3]], current = args[[3]])
p <- biomount_build_report(args[[2]], baseline = args[[3]], current = args[[3]])
stopifnot(a$summary$matches == 3, e$evaluation_id == p$evaluation_id, p$machine_grounded)
for (bad in list(list(expect = NA_character_), list(max_age_days = Inf), list(prior = list(c("x", NA))))) {
  err <- tryCatch(do.call(biomount_watch, c(list(demo = TRUE), bad)), error = conditionMessage)
  stopifnot(grepl("missing or non-finite", err))
}
""", encoding="utf-8")
    out = tmp_path / "review with spaces & punctuation"
    subprocess.run(["Rscript", "--vanilla", script, r_client, RULES, root, out],
                   check=True, timeout=60)
    assert json.loads((out / "audit.json").read_bytes())["summary"]["matches"] == 3


def test_optional_r_history(tmp_path, r_client, history):
    paper = tmp_path / "local paper"
    paper.write_text("VCV000018088.2 doi:10.0000/demo1002")
    audit = bm.watch(manuscript=paper, **history)
    first, pin = history["prior"][0]
    script = tmp_path / "history.R"
    script.write_text("""
args <- commandArgs(trailingOnly = TRUE)
source(args[[1]])
a <- biomount_watch(manuscript = args[[2]], observatory = args[[3]], expect = args[[4]],
                    since = "2026-12", prior = list(c(args[[5]], args[[6]])), allow_sample = TRUE)
stopifnot(a$audit_id == args[[7]], identical(unlist(a$observatory$release_ids), args[c(6, 4)]))
""", encoding="utf-8")
    subprocess.run(["Rscript", "--vanilla", script, r_client, paper, history["observatory"], history["expect"],
                    first, pin, audit["audit_id"]], check=True, timeout=60)
