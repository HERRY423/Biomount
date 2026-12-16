"""Exercise the English first run, localized review material and offline replay."""

import json
import re
import sys

import pytest

from biomount import brief_cli, review, workspace
from examples.rna.release_demo import TERM, dependencies
from test_contribution import SECRET, case
from test_rna import freeze, inputs


HAN = re.compile(r"[\u3400-\u9fff]")


def test_help_starts_with_a_runnable_offline_example(capsys):
    assert brief_cli.main([]) == 0
    assert "bm watch --demo --text" in "\n".join(capsys.readouterr().out.splitlines()[:10])
    with pytest.raises(SystemExit) as help_exit:
        brief_cli.main(["watch", "--help"])
    assert help_exit.value.code == 0
    help_text = capsys.readouterr().out
    first = "\n".join(help_text.splitlines()[:10])
    assert "bm watch --demo --text" in first and "--html review.html" in first
    assert "--json" in help_text and not HAN.search(help_text)


def test_watch_terminal_summary_and_pipe_contract(monkeypatch, capsys, tmp_path):
    monkeypatch.delenv("BIOMOUNT_LANG", raising=False)
    monkeypatch.setattr(sys.stdout, "isatty", lambda: True)
    args = ["watch", "--demo"]
    html, folder = tmp_path / "secret.html", tmp_path / "secret"
    assert brief_cli.main([*args, "--html", str(html), "--out", str(folder)]) == 0
    summary = capsys.readouterr().out
    assert "3 matches" in summary and "4 uncovered" in summary and "no publisher signature" in summary
    assert "HTML" in summary and "README.md" in summary and "secret" not in summary
    assert not HAN.search(summary)
    for file in (html, *folder.iterdir()):
        assert not HAN.search(file.read_text(encoding="utf-8")), file.name
    assert brief_cli.main([*args, "--json"]) == 0
    terminal_json = json.loads(capsys.readouterr().out)
    assert terminal_json == json.loads((folder / "audit.json").read_bytes())
    monkeypatch.setattr(sys.stdout, "isatty", lambda: False)
    assert brief_cli.main(args) == 0
    assert json.loads(capsys.readouterr().out) == terminal_json
    monkeypatch.setenv("BIOMOUNT_LANG", "zh-CN")
    assert brief_cli.main([*args, "--text", "--fail-on", "incomplete"]) == 1
    assert "3 项匹配" in capsys.readouterr().out
    assert brief_cli.main(args) == 0
    assert json.loads(capsys.readouterr().out) == terminal_json
    with pytest.raises(SystemExit) as conflict:
        brief_cli.main([*args, "--json", "--text"])
    assert conflict.value.code == 2


def test_review_draft_localizes_prompts_without_changing_evidence(case, monkeypatch, tmp_path, capsys):
    _, snapshot, reads = case
    args = ["watch", "--snapshot", str(snapshot.root), "--read-set", str(reads), "--draft", "--text"]
    drafts = []
    for lang in ("en", "zh_CN"):
        monkeypatch.setenv("BIOMOUNT_LANG", lang)
        folder = tmp_path / lang
        assert brief_cli.main([*args, "--out", str(folder)]) == 0
        summary = capsys.readouterr().out
        draft = json.loads((folder / "draft.json").read_bytes())
        assert SECRET not in summary + json.dumps(draft, ensure_ascii=False)
        entry, = draft["entries"]
        for text in (summary, (folder / "README.md").read_text(encoding="utf-8"),
                     draft.pop("privacy_warning"), *draft.pop("review"), entry.pop("question")):
            assert bool(HAN.search(text)) == (lang == "zh_CN")
        drafts.append(draft)
    assert drafts[0] == drafts[1]
    assert (tmp_path / "en/audit.json").read_bytes() == (tmp_path / "zh_CN/audit.json").read_bytes()


def test_handoff_example_localizes_only_the_two_sample_claims(monkeypatch):
    monkeypatch.delenv("BIOMOUNT_LANG", raising=False)
    english = dependencies()
    monkeypatch.setenv("BIOMOUNT_LANG", "zh")
    chinese = dependencies()
    for graph, localized in ((english, False), (chinese, True)):
        claims = {k: v for step in graph["steps"] for k, v in step.pop("claim_text", {}).items()}
        assert set(claims) == {"figure-2a", "exploratory"}
        for key, cutoff in (("figure-2a", "0.01"), ("exploratory", "0.05")):
            text = claims[key]
            assert TERM in text and f"q ≤ {cutoff}" in text and bool(HAN.search(text)) == localized
    assert english == chinese


def test_review_links_to_tables_first_and_replays_old_link_labels(inputs, monkeypatch):
    monkeypatch.delenv("BIOMOUNT_LANG", raising=False)
    source = freeze(inputs)
    for legacy in (True, False):
        root = inputs.parent / ("old" if legacy else "new")
        with monkeypatch.context() as patch:
            if legacy:
                current = review._page
                patch.setattr(review, "_page", lambda *a: current(*a, legacy_links=True))
            identity = workspace.build(source.root, source.root, root)
        view = workspace.Workspace(root, identity)
        pages = [view.read(p)[1].decode() for p in view.views if p.startswith("review/by-entity/") and p.endswith(".md")]
        assert pages
        for page in pages:
            assert not HAN.search(page)
            if legacy:
                assert "[Study]" in page
            else:
                assert page.index("[Sample QC]") < page.index("[Original study summary (Chinese)]")
                assert "/samples.tsv)" in page and "/libraries.tsv)" in page
        with monkeypatch.context() as patch:
            patch.setenv("BIOMOUNT_LANG", "zh")
            view.verify(replay=True)
