"""The structured example must never turn missing, stale or ambiguous evidence into a reader answer."""

import runpy
from pathlib import Path

import pytest

import biomount

MODULE = runpy.run_path(str(Path(__file__).resolve().parents[1] / "examples/report-review/structured_feedback.py"))
feedback = MODULE["feedback"]
FIRST = "gene:Demo [condition=late] was downregulated (FDR >= 0.05)."
DATA = "gene,condition,log2FoldChange,FDR\nDemo,early,2,.02\nDemo,late,-1,.05\n"


def collect(root, text=FIRST, *, table=DATA, line=3, share=True):
    report, source = root / "paper.md", root / "values.csv"
    report.write_bytes(text.encode())
    source.write_bytes(table.encode())
    view, pin = biomount.review_report(report, [source], out=root / "review")
    agent = biomount.open_review(root / "review", expect=pin, share_excerpts=share)
    answers, receipts = [], []
    for claim in view["statements"]:
        key = claim["id"]
        answer = {
            "verdict": "supported",
            "span_sha256": claim["span_sha256"],
            "citation": {
                "source_sha256": view["sources"]["s1"]["current"]["sha256"],
                "line": line,
                "fields": ["log2FoldChange", "FDR"],
            },
        }
        answers.append(dict(answer, claim_id=key))
        result = agent.verify_claim(key, answer=dict(answer, review_sha256=pin))
        receipts.append({"claim_id": key, "response": result})
    return agent, {"review_sha256": pin, "answers": answers}, receipts


def test_offline_feedback_example_handles_reversed_replies_and_two_different_conflicts(capsys):
    MODULE["example"]()
    assert capsys.readouterr().out.splitlines()[-2:] == [
        "1. row=01 direction=down FDR=not_below",
        "2. row=02 direction=up FDR=below",
    ]


def test_one_wrong_field_rewrites_only_the_conflict_without_reapproving_the_claim(tmp_path):
    first = FIRST.replace(">=", "<")
    second = FIRST.replace("=late]", "=early]").replace("downregulated", "upregulated").replace(">=", "<")
    agent, payload, records = collect(tmp_path, first + "\n" + second)
    before = (tmp_path / "review/review.lock").read_bytes()
    result = feedback(agent, payload, records)
    assert "1. row=02 FDR falsified, direction supported (statement falsified)" in result
    assert "2. row=01 FDR supported, direction supported (statement supported)" in result
    assert result.splitlines()[-2:] == ["1. row=02 direction=down FDR=not_below", "2. row=01 direction=up FDR=below"]
    assert records[1]["response"]["statement"]["proposal"] is None
    assert (tmp_path / "review/review.lock").read_bytes() == before
    assert not any(c["admissible"] for c in agent.review_report()["statements"])


def test_no_fabricated_replacements_or_partial_delivery(tmp_path):
    agent, payload, records = collect(tmp_path)
    assert "Proposed replacements" not in feedback(agent, payload, records)
    with pytest.raises(ValueError, match="retry"):
        feedback(agent, payload, [])
    with pytest.raises(ValueError, match="retry"):
        feedback(agent, dict(payload, answers=[]), [])
    records[0]["response"]["statement"]["state"] = "falsified"
    with pytest.raises(ValueError, match="retry"):
        feedback(agent, payload, records)


@pytest.mark.parametrize(
    "text,options",
    [
        (FIRST, {"share": False}),
        (FIRST, {"table": DATA.replace("late,-1", "late,0")}),
        (FIRST, {"table": DATA.replace("late,-1", "late,NA")}),
        (FIRST, {"table": DATA + "Demo,late,-1,.05\n"}),
        (FIRST.replace("0.05", "0.01"), {}),
        (FIRST.replace("=late]", "=other]"), {}),
        (FIRST.replace("downregulated", "not upregulated"), {}),
        (FIRST.replace("[condition=late] ", ""), {}),
    ],
)
def test_partial_redacted_or_unsupported_formats_require_attention(tmp_path, text, options):
    agent, payload, records = collect(tmp_path, text, **options)
    with pytest.raises(ValueError):
        feedback(agent, payload, records)
