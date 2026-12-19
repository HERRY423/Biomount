"""Exercise archived study judges. No external I/O, SDKs, or model weights are needed."""

import json
from pathlib import Path
import subprocess

import pytest

from benchmarks.bioclaimbench import agent_studies, measurements


def test_archived_scorecard_is_exactly_the_readers_table():
    rows = measurements.overview()
    sizes = {"Methods": 1400, "Transfer": 400, "SDK": 80, "BioMCP": 320, "BioMCP reversed": 320, "Biomni": 192, "MANE": 648}
    assert len(rows) == len({(r["study"], r["model"], r["arm"]) for r in rows}) == 30
    assert {s: sum(r["attempts"] for r in rows if r["study"] == s) for s in sizes} == sizes
    page = Path(__file__).resolve().parents[1] / "docs/bioclaimbench-results.md"
    assert "\n".join(measurements.render(rows)) in page.read_text(encoding="utf-8")
    for row in rows:
        assert row["input_tokens"] > 0 and row["output_tokens"] > 0 and row["wall_ns"] > 0
        if row["study"] == "Biomni":
            audit = row["post_hoc"]
            assert audit["expected_position_to_answer"] == {"1": {"1": 48}, "2": {"1": 48}}
            assert audit["expected_action_to_answer"]["hold"]["block"] == (
                32 if row["arm"] == "radar" else 28
            )


def test_data_export_is_new_and_its_pinned_archive_is_checked(tmp_path, monkeypatch):
    with pytest.raises(FileExistsError):
        agent_studies.export(tmp_path)
    archive = tmp_path / "copy.zip"
    archive.write_bytes(agent_studies.ARCHIVE.read_bytes() + b"x")
    monkeypatch.setattr(agent_studies, "ARCHIVE", archive)
    with pytest.raises(ValueError, match="changed agent data archive"):
        agent_studies.export(tmp_path / "out")
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("study,arm,field", [("agent", "select", "wall_ns"), ("link-agent", "article", "packet")])
def test_recorded_trial_requires_original_usage_and_prompt(tmp_path, study, arm, field):
    root = tmp_path / "out"
    agent_studies.export(root)
    trace = root / study / "traces" / (arm + "-0.jsonl")
    data = trace.read_bytes().splitlines()
    row = json.loads(data[1])
    assert field in row
    row[field] = -1 if field == "wall_ns" else "0" * 64
    data[1] = json.dumps(row).encode()
    trace.write_bytes(b"\n".join(data) + b"\n")
    with pytest.raises(subprocess.CalledProcessError):
        agent_studies.grade(root)


def test_edited_summary_rejected_even_if_traces_unchanged(tmp_path):
    root = tmp_path / "out"
    agent_studies.export(root)
    (root / "agent/score.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="different agent scores"):
        agent_studies.grade(root)
