"""Public, trusted manuscript templates rendered by the same isolated script as CI."""

import json
import os
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

import pytest

from benchmarks.report_adversarial import hybrid, retracted_derivative
from scripts import living_paper


def test_replay_action_fails_after_writing_counts_and_receipts(tmp_path):
    baseline = hybrid(tmp_path)
    current = retracted_derivative(baseline, tmp_path / "artificial")
    rules = tmp_path / "paper.claim"
    rules.write_text("claim old: literature.retraction(pmid=1671712) == false.\n"
                     "claim control: literature.retraction(pmid=1671712) == true.\n")
    template = tmp_path / "paper.qmd"
    template.write_text("Synthetic flag {bm-cite} old#1@baseline to {bm-cite} old.")
    dest, outputs = tmp_path / "review", tmp_path / "outputs"
    action = [sys.executable, "-I", "-S", str(Path(living_paper.__file__).resolve()), "--baseline", baseline,
              "--current", current, "--template", template, "--rules", rules, "--action"]
    (tmp_path / "biomount.py").write_text("raise AssertionError('cwd import')")
    env = dict(os.environ, GITHUB_OUTPUT=str(outputs), PYTHONPATH=str(tmp_path))
    result = subprocess.run([*action, "--out", dest], capture_output=True, cwd=tmp_path, env=env)
    assert result.returncode == 1 and b"control" not in result.stdout
    counts = dict(row.split("=") for row in outputs.read_text().splitlines())
    assert counts["now_false"] == counts["baseline_false"] == "1"
    assert "1 failed at baseline" in ET.parse(dest / "claims.svg").getroot().attrib["aria-label"]
    cites = json.loads((dest / "citations.json").read_bytes())
    assert not cites["prose_verified"]
    assert [c["actual"] for c in cites["citations"]] == [False, True]
    text = (dest / template.name).read_text()
    assert text.count("data-receipt=") == 2 and all(c["receipt"] in text for c in cites["citations"])
    bad = tmp_path / "bad"
    assert subprocess.run([*action, "--out", bad, "--expect", "0" * 64],
                          capture_output=True, cwd=tmp_path, env=env).returncode == 2
    assert not bad.exists()


def test_inert_values_and_ambiguous_references():
    evidence = {"actual": "[x](url) <img>", "receipt": "r"}
    row = {"id": "x", "status": "still_holds", "premises": [{"field": "test", "current": evidence}] * 2}
    doc = {"claims": [row], "snapshots": {"current": "snapshot"}}
    text, _ = living_paper.render(doc, "{bm-cite} x#2")
    assert "<img>" not in text and "[x]" not in text
    for text in ("{bm-cite} x", "{bm-cite} x#0", "{bm-cite} x#3", "{bm-cite} torn", "{bm-cite} x#1@bad"):
        with pytest.raises(ValueError):
            living_paper.render(doc, text)
    row["status"] = "undetermined"
    with pytest.raises(ValueError):
        living_paper.render(doc, "{bm-cite} x#2")
