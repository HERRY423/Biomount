from unittest.mock import patch

from benchmarks import fixture, model_trial, routes, task
from benchmarks.compare import Traced, tree_hash
from biomount.snapshots import Snapshot


def test_trial_grade_and_binary_stdio(tmp_path):
    capture = fixture.build(tmp_path / "store", tmp_path / "fixture.sqlite")
    snap = Snapshot(capture["directory"])
    local = Traced(routes.Directory(snap.root))
    report = task.extract(local)
    assert task.grade(report, local.observed)["pass"]
    assert len(local.operations) == 7
    with_citation_error = task.grade(report, {task.GENE})
    assert "fasta_length" in with_citation_error["unsupported_citations"]
    wrong = {**report, "mismatch_ids": {"value": ["fixture_other_alt"], "path": task.REJECTED}}
    del wrong["constraint_status"]
    grade = task.grade(wrong, local.observed)
    assert grade["wrong_values"] == ["mismatch_ids"] and grade["missing_fields"] == ["constraint_status"]
    mcp = routes.MCP(snap)
    try:
        assert tree_hash(mcp) == tree_hash(local.backend)
    finally:
        mcp.close()


def test_model_adapter_does_not_credit_unread_citations(tmp_path):
    import json
    capture = fixture.build(tmp_path / "store", tmp_path / "fixture.sqlite")
    snap = Snapshot(capture["directory"])
    for route in ("cli", "mcp", "directory"):
        if route == "cli":
            request = {"argv": ["read", task.GENE]}
        elif route == "mcp":
            request = {"method": "resources/read", "uris": [snap.prefix + task.GENE]}
        else:
            request = {"cat": [task.GENE]}
        answers = [(json.dumps(request), {}, "fixture-model"), (json.dumps({"report": {
            "gene_symbol": {"value": "HBB", "path": task.GENE},
            "fasta_length": {"value": 8, "path": task.FASTA}}}), {}, "fixture-model")]
        reader = Traced(routes.Directory(snap.root))
        with patch.object(model_trial, "complete", side_effect=answers):
            row = model_trial.trial(reader, route, snap, "fixture-model", "fixture-endpoint")
        assert row["stop"] == "submitted"
        assert row["grade"]["unsupported_citations"] == ["fasta_length"]
        assert row["grade"]["missing_fields"] and not row["grade"]["pass"]
