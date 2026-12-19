"""A counterbalanced paper comparison may change field order only."""

import json
import subprocess
from zipfile import ZipFile

import pytest

from benchmarks.bioclaimbench import agent_studies, article_order as study


def test_both_presentations_are_identical_except_for_order(tmp_path):
    project = tmp_path / "mirror"
    new = study.execute(export=project)
    assert set(x.name for x in project.iterdir()) == {"article.jsonl", "paired.jsonl", "plan.json", "infer.py"}
    assert new["sha256"] == "424e0be842dacddcc9b19aba892c5c153510f49c2623ab6a595471f71b6dc5db"
    with ZipFile(agent_studies.ARCHIVE) as z:
        old = json.loads(z.read("link-agent/protocol/model-plan.json"))
        assert old["sha256"] != new["sha256"]
        for key in old["plan"].keys() | new["plan"].keys():
            if key != "views":
                assert old["plan"][key] == new["plan"][key]
        for arm in study.ARMS:
            before = list(map(json.loads, z.read(f"link-agent/solver/{arm}.jsonl").splitlines()))
            after = list(map(json.loads, (project / f"{arm}.jsonl").read_bytes().splitlines()))
            assert list(map(study.flip, before)) == after
            assert len(after) == 80 and all(set(x) == {"key", "A", "B"} for x in after)
            assert any(a != b for a, b in zip(before, after))


def test_guard_cannot_infer_retraction_from_a_notice_alone():
    row = dict(available=True, publication_type="research article", opening_marker=None)
    assert study.visible(row, "-")
    assert not study.visible(row, "P")
    assert not study.visible(dict(row, screen=["notice_history"]), "R")
    assert study.visible(dict(row, screen=["retraction"]), "R")
    assert study.visible(dict(row, opening_marker="withdrawn"), "P")
    assert not study.visible(dict(row, publication_type="retracted publication"), "-")
    assert not study.visible(row, "?")


def test_original_predictions_cannot_be_relabelled_as_a_reversal(tmp_path):
    with ZipFile(agent_studies.ARCHIVE) as z:
        for k in study.ARMS:
            for rep in (0, 1):
                name = f"{k}-{rep}.jsonl"
                (tmp_path / name).write_bytes(z.read("link-agent/traces/" + name))
    with pytest.raises(subprocess.CalledProcessError):
        study.execute(traces=tmp_path)


def test_archived_reversal_uses_the_same_works():
    receipt = study.execute()
    for arm, result in receipt["paired"].items():
        assert result["pairs"] == 160 and result["mixed"] == 80
        assert result["mixed_both_correct"] <= result["both_layouts_correct"]
        assert sum(result["patterns"].values()) == 320
        assert result["unique_original"] == {"article": 25, "paired": 35}[arm]
        assert result["new_unique_on_reversal"] == {"article": 13, "paired": 16}[arm]
        for side in result["by_slot"].values():
            assert side["records"] == 320 and side["positive"] == 160
            assert side["supported_and_correct"] <= side["supported"] <= side["records"]
        assert receipt["model"]["arms"][arm]["questions"] == 160
