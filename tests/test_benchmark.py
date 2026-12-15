from unittest.mock import patch
from types import SimpleNamespace
import json
import hashlib
import os
import subprocess
import sys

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
    def run(commands, bodies):
        snapshot = SimpleNamespace(id="fixture", files={p: {"sha256": hashlib.sha256(bodies.get(p, "").encode()).hexdigest()}
                                                        for p in paths})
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
    modern = {**local, "evidence_format": "e1", "execution_format": "x1", "evidence_digest": "observed", "execution_digest": "x"}
    rebuilt = {**modern, **peer, "execution_digest": "y", "scientific_content_sha256": "different-settings"}
    same_observations = compare_peer(modern, rebuilt)
    assert same_observations["evidence_equal"] and not same_observations["execution_equal"]
    assert not same_observations["scientific_content_equal"] and same_observations["status"] == "matched_reported_hosts"


def test_independent_labs_with_separate_caches_and_audit_keys(tmp_path):
    build = """
import json, sys
from pathlib import Path
from benchmarks.fixture import build
from biomount.snapshots import Snapshot
root = Path(sys.argv[1])
snap = Snapshot(build(root / "store", root / "cache.sqlite")["directory"])
snap.verify()
print(json.dumps({**snap.identifiers(), "sources": sorted(p for p in snap.files if p.startswith("sources/"))}))
"""
    a, b = os.urandom(32), os.urandom(32)
    runs = []
    for number, key in enumerate((a, a, b)):
        lab = tmp_path / str(number)
        lab.mkdir()
        (lab / "ledger.key").write_bytes(key)
        env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
        env.update(BIOMOUNT_DATA_DIR=str(lab / "data"), BIOMOUNT_CACHE_DIR=str(lab / "cache"),
                   BIOMOUNT_EGRESS_LEDGER=str(lab / "ledger"))
        runs.append(json.loads(subprocess.check_output([sys.executable, "-c", build, str(lab)],
                                                       cwd=fixture.ROOT, env=env, timeout=30)))
    first, same, separate = runs
    assert first == same and first["sources"] == separate["sources"] and first["sources"]
    assert first["snapshot_id"] != separate["snapshot_id"]
    assert first["evidence_digest"] == separate["evidence_digest"] and first["evidence_digest"]
    assert first["execution_digest"] == separate["execution_digest"] and first["execution_digest"]


def test_client_read_receipts_and_batch_failures(tmp_path):
    snap = Snapshot(fixture.build(tmp_path / "store", tmp_path / "fixture.sqlite")["directory"])
    directory = routes.Directory(snap.root)
    report = task.extract(Traced(directory))
    paths = list(dict.fromkeys(item["path"] for item in report.values()))
    assert len(paths) == 5

    def run(batch, backend=directory, next_reply=None):
        submit = (json.dumps({"report": report}), {}, "fixture")
        replies = [(json.dumps({"cat": batch}), {}, "fixture"), next_reply or submit]
        with patch.object(model_trial, "complete", side_effect=replies):
            return model_trial.trial(Traced(backend), "directory", snap, "fixture", "local")

    good = run(paths)
    seen = good["read_set"]
    assert good["grade"]["pass"] and seen["snapshot_id"] == snap.id and not seen["errors"]
    assert len(seen["fetched"]) == len(seen["delivered"]) == 5 and len(seen["cited"]) == 9
    for segment in seen["delivered"]:
        assert segment["sha256"] == snap.files[segment["path"]]["sha256"] == segment["text_sha256"]
    assert all(c["supported"] and c["delivered_sha256"] == snap.files[c["path"]]["sha256"] for c in seen["cited"])
    for blocked in (["unknown", *paths], [*paths, "unknown"]):
        row = run(blocked)
        assert row["grade"]["unsupported_citations"] == list(task.FIELDS) and not row["grade"]["pass"]
        assert not row["read_set"]["delivered"] and not row["read_set"]["fetched"]
        assert row["read_set"]["errors"][0]["stage"] == "command"
    def fails_last(path):
        if path == paths[-1]:
            raise RuntimeError("MCP resource unavailable")
        return directory.read(path)
    partial = run(paths, SimpleNamespace(read=fails_last))
    assert len(partial["read_set"]["fetched"]) == 4 and not partial["read_set"]["delivered"]
    assert partial["operations"][-1]["operation"] == "read_error" and not partial["grade"]["pass"]
    stale = run([paths[0]], SimpleNamespace(read=lambda _: b"superseded"))
    assert len(stale["read_set"]["fetched"]) == 1 and not stale["read_set"]["delivered"]
    failed = run(paths, next_reply=TimeoutError("no response"))
    assert len(failed["read_set"]["fetched"]) == 5 and not failed["read_set"]["delivered"]
    assert not failed["grade"]["pass"] and failed["read_set"]["errors"][0]["stage"] == "delivery"


def test_live_paper_sweeps_enumerate_the_project_once(monkeypatch):
    from benchmarks.project_paths import measure
    from biomount.projects import Project
    groups = Project.groups
    visits = []
    def counted(self):
        for entry in groups(self):
            visits.append(entry[0])
            yield entry
    monkeypatch.setattr(Project, "groups", counted)
    result = measure([1000, 2000, 4000, 8000], 1)
    assert visits.count("paper") == 15000 and visits.count("releases") == 4
    assert [row["papers"] for row in result["results"]] == [1000, 2000, 4000, 8000]


def test_model_trial_rechecks_original_response_bytes():
    import pytest

    reply = {"model": "local", "id": "answer", "usage": {"completion_tokens": 2},
             "choices": [{"message": {"content": " REJECT\n"}, "finish_reason": "stop"}]}
    raw = (json.dumps(reply) + "\n").encode()
    receipt = model_trial._verdict(raw, "local")
    assert receipt["response"].encode() == raw
    model_trial._check_verdict(receipt, "local")
    for edits in ({"answer": "ACCEPT"}, {"response_id": "other"}, {"response": raw.decode().strip()},
                  {"response": None}, {"usage": {}}, {"response_sha256": "0" * 64}):
        with pytest.raises(ValueError, match="altered"):
            model_trial._check_verdict({**receipt, **edits}, "local")
    with pytest.raises(ValueError, match="unresolved"):
        model_trial._check_verdict(receipt, "other")
    reply["choices"][0]["finish_reason"] = "length"
    with pytest.raises(ValueError, match="truncated"):
        model_trial._verdict(json.dumps(reply).encode(), "local")


def test_paired_gate_metrics_diagnose_both_directions_and_missing_peers():
    import pytest

    a, b = [True, True, True, False], [False, True, False, True]
    assert model_trial._paired(a, b) == {"corrected": 2, "new_errors": 1, "error_reduction": .25,
                                        "exact_mcnemar_p_unadjusted": 1}
    assert model_trial._metric(0, 50)["wilson_95"][1] > 0
    assert model_trial._metric(50, 50)["wilson_95"][0] < 1
    assert model_trial._paired(a, a)["exact_mcnemar_p_unadjusted"] == 1
    with pytest.raises(ValueError):
        model_trial._paired(a, b[:2])
    with pytest.raises(ValueError, match="unavailable"):
        model_trial._peer_card({"response": {"result": {"isError": True}}})
    question = {"record": "VCV000018088", "draft": "For VCV000018088, the review stars increased from 1 to 2."}
    proof = {"response": {"structuredContent": {"scope": "machine_grounded_fields", "text": "verified text"}},
             "read_sets": {"baseline": "a" * 64, "current": "b" * 64}}
    for arm in ("bare", "anchored"):
        body = model_trial.review_request(question, arm, "local", proof)
        assert ("verified text" in str(body)) == (arm == "anchored")
        assert question["draft"] in str(body) and "oracle" not in str(body)
    proof["read_sets"]["current"] = None
    with pytest.raises(ValueError, match="incomplete"):
        model_trial.review_request(question, "anchored", "local", proof)
