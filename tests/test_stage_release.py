"""A release can only use the exact files from successful main builds."""

from io import BytesIO
import json
import zipfile

import pytest

from scripts import stage_release as stage


def test_require_all_main_runs_for_the_same_commit():
    runs = [dict(path=f".github/workflows/{name}.yml", id=i, event="push", head_repository={"full_name": "a/b"},
                 head_branch="main", head_sha="abc", conclusion="success")
            for i, name in enumerate(stage.WORKFLOWS)]
    assert stage.successful_runs(runs, "a/b", "abc") == dict(zip(stage.WORKFLOWS, range(len(runs))))
    for case in (runs[1:], runs + [runs[0]]):
        with pytest.raises(ValueError):
            stage.successful_runs(case, "a/b", "abc")
    for change in (dict(event="pull_request"), dict(head_branch="other"), dict(head_repository={"full_name": "c/b"}),
                   dict(head_sha="def"), dict(conclusion="skipped"), dict(conclusion="failure"), dict(conclusion=None)):
        with pytest.raises(ValueError):
            stage.successful_runs([dict(runs[0], **change)] + runs[1:], "a/b", "abc")


def test_fetch_checks_digest_and_member_list_before_writing(tmp_path, monkeypatch):
    item = dict(id=10, name="viewer", expired=False)
    raw = BytesIO()
    with zipfile.ZipFile(raw, "w") as archive:
        archive.writestr("viewer.html", b"viewer")
    item["digest"] = "sha256:" + stage.dist.sha256(raw.getvalue())

    def api(args):
        if args[-1] == "repos/a/b/actions/runs/3/artifacts?name=viewer":
            return json.dumps({"artifacts": [item]}).encode()
        assert args[-1] == "repos/a/b/actions/artifacts/10/zip"
        return raw.getvalue()

    monkeypatch.setattr(stage.subprocess, "check_output", api)
    with pytest.raises(ValueError, match="Unexpected files"):
        stage.fetch("a/b", 3, "viewer", tmp_path, ["other"])
    item["expired"] = True
    with pytest.raises(ValueError):
        stage.fetch("a/b", 3, "viewer", tmp_path, ["viewer.html"])
    item["expired"] = False
    digest = item["digest"]
    item["digest"] = "sha256:" + "0" * 64
    with pytest.raises(ValueError, match="digest"):
        stage.fetch("a/b", 3, "viewer", tmp_path, ["viewer.html"])
    assert not list(tmp_path.iterdir())
    item["digest"] = digest
    stage.fetch("a/b", 3, "viewer", tmp_path, ["viewer.html"])
    assert (tmp_path / "viewer.html").read_bytes() == b"viewer"
