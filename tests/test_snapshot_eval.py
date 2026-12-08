import copy
import json
import shutil

import pytest

from benchmarks import routes
from benchmarks.snapshot_eval import submission
from biomount import evaluation
from biomount.__main__ import main
from biomount.config import CONFIG
from biomount.projects import Project
from biomount.snapshots import Snapshot, freeze


@pytest.fixture
def snapshot(tmp_path, monkeypatch):
    monkeypatch.setattr(CONFIG, "private", True)
    project = Project.load(routes.ROOT / "examples/variant-audit.project.json")
    return Snapshot(freeze(tmp_path / "store", project=project)["directory"])


def test_rank_values_and_citations_against_frozen_contract(snapshot, tmp_path):
    snap = snapshot
    contract = evaluation.describe(snap)
    mime, data = snap.read_uri("skill://variant-annotation/references/submission.schema.json")
    assert mime == "application/schema+json" and json.loads(data) == contract["schema"]
    report = submission(routes.Directory(snap.root))
    assert len(report["variants"]) == 3
    complete = evaluation.grade(snap, report)
    assert complete["pass"] and complete["correct"] == complete["total"] == 18
    for key, value, reason in [("path", "../other/record.json", "unrecognized_citation"),
                               ("sha256", "0"*64, "wrong_evidence_digest"), ("spdi", "unrelated", "wrong_value")]:
        wrong = copy.deepcopy(report)
        wrong["variants"][0][key] = value
        graded = evaluation.grade(snap, wrong)
        assert not graded["pass"] and reason in {e["reason"] for e in graded["errors"]}
    assert evaluation.grade(snap, {**report, "snapshot_id": "another"})["errors"] == [{"reason": "wrong_snapshot"}]
    duplicate = {**report, "variants": report["variants"]+[report["variants"][0]]}
    assert evaluation.grade(snap, duplicate)["errors"][0]["reason"] == "duplicate"
    wrong = copy.deepcopy(report)
    wrong["variants"][0]["existing_ids"] = "one"
    assert evaluation.grade(snap, wrong)["schema_errors"]
    answer = tmp_path/"answer.json"
    answer.write_text(json.dumps(wrong))
    assert main(["eval", "--snapshot", str(snap.root), "--submission", str(answer)]) == 1
    assert main(["eval", "--expect", "0"*64, "--snapshot", str(snap.root), "--describe"]) == 2
    answer.write_text(json.dumps(report))
    assert main(["eval", "--snapshot", str(snap.root), "--submission", str(answer)]) == 0
    with pytest.raises(ValueError, match="duplicate JSON"):
        evaluation.parse_submission('{"variants":[],"variants":[]}')


def test_detached_tamper_and_older_snapshot(snapshot, tmp_path):
    report = submission(routes.Directory(snapshot.root))
    detached = tmp_path/"detached"
    shutil.copytree(snapshot.root, detached)
    path = detached / evaluation.PREFIX / "rubric.json"
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="file digest mismatch"):
        evaluation.grade(Snapshot(detached, snapshot.id), report)
    old = Snapshot(next(p for p in (routes.ROOT/"sample").iterdir() if p.is_dir() and len(p.name) == 64))
    old.verify()
    with pytest.raises(ValueError, match="predates"):
        evaluation.describe(old)
