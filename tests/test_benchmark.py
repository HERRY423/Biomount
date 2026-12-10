from unittest.mock import patch
from types import SimpleNamespace
import json

from benchmarks import fixture, model_trial, routes, task
from benchmarks.compare import Traced, compare_peer, tree_hash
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


def test_model_only_gets_citation_credit_for_delivered_pages():
    paths = {task.GENE: "A" * 17000, task.FASTA: "B" * 17000}
    snapshot = SimpleNamespace(files=paths)
    def run(commands, bodies):
        reader = Traced(SimpleNamespace(read=lambda p: bodies[p].encode()))
        report = {"report": {"fasta_length": {"value": 8, "path": task.FASTA}}}
        moves = [(json.dumps(cmd), {}, "model") for cmd in [*commands, report]]
        with patch.object(model_trial, "complete", side_effect=moves):
            return model_trial.trial(reader, "directory", snapshot, "model", "test")
    hidden = run([{"cat": list(paths)}], paths)
    assert len(hidden["operations"]) == 2 and task.FASTA not in json.loads(hidden["turns"][0]["response"])
    assert hidden["grade"]["unsupported_citations"] == ["fasta_length"]
    error = run([{"cat": list(paths)}], {task.GENE: paths[task.GENE]})
    assert "error" in json.loads(error["turns"][0]["response"]) and not error["turns"][0]["displayed_ranges"]
    bigger = {task.FASTA: "x" * 22000}
    incomplete = run([{"cat": [task.FASTA]}], bigger)
    assert incomplete["grade"]["unsupported_citations"] == ["fasta_length"]
    end = json.loads(incomplete["turns"][0]["response"])[task.FASTA]["next_offset"]
    complete = run([{"cat": [task.FASTA]}, {"cat": [task.FASTA], "offset": end}], bigger)
    assert not complete["grade"]["unsupported_citations"]


def test_peer_comparison_keeps_integrity_and_scientific_identity_distinct():
    local = {"format": "report", "host": {"label": "a"}, "snapshot_id": "a1", "tree_sha256": "t1",
             "scientific_format": "s1", "scientific_content_sha256": "same"}
    peer = {**local, "host": {"label": "b"}, "snapshot_id": "a2", "tree_sha256": "t2"}
    comparison = compare_peer(local, peer)
    assert comparison["status"] == "matched_reported_hosts" and not comparison["archive_equal"]
    assert compare_peer(local, {**peer, "tree_sha256": "t1"})["status"] == "mismatch"
    assert not compare_peer(local, {**peer, "scientific_content_sha256": "different"})["scientific_content_equal"]
    del peer["scientific_content_sha256"]
    assert compare_peer(local, peer)["scientific_content_equal"] is None
