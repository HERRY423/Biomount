"""Replay a synthetic report, audit six answers and select one correction in a fresh folder."""

import argparse
import json
from pathlib import Path

import biomount as bm
from biomount import report_review as rr

PAPER = """# Illustrative contrasts

DemoA [condition=late] [method=DESeq2] [adjustment=BH] 处理组相对对照组上调（padj < 0.05）。

gene:DemoA [condition=early] [method=DESeq2] increased in treated vs controls (padj < .05).

gene:DemoA [condition=late] [method=edgeR] 处理组相对对照组下调。

gene:DemoA [condition=late] increased in treated vs controls.

gene:DemoA [condition=late] [method=DESeq2] increased in controls vs treated.

gene:DemoB [condition=early] [method=DESeq2] in treated vs controls had padj < .05, therefore improving survival.
"""
DATA = """gene,condition,group,reference,method,adjustment,log2FC,padj
DemoA,late,treated,controls,DESeq2,BH,-1.32,0.050
DemoA,early,treated,controls,DESeq2,BH,1.2,0.003
DemoA,late,treated,controls,edgeR,BH,0.8,0.03
DemoB,early,treated,controls,DESeq2,BH,0.8,0.04
"""


def save(path, value):
    path.write_bytes((json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode())


def run(root):
    root.mkdir(parents=True, exist_ok=False)
    report, source = root / "study.md", root / "estimates.csv"
    report.write_bytes(PAPER.encode())
    source.write_bytes(DATA.encode())
    draft, revised = root / "draft", root / "revised"
    view, pin = bm.review_report(report, [source], out=draft, link_symbols=True)
    agent = bm.open_review(draft, expect=pin, share_excerpts=True)
    claims = agent.review_report()["statements"]
    assert [s["verification"] for s in claims] == [
        "falsified",
        "supported",
        "falsified",
        "ambiguous",
        "inapplicable",
        "partial",
    ]
    # A fictional reader endorses every sentence. One citation names the wrong row and omits a field.
    answers = [{"claim_id": s["id"], "span_sha256": s["span_sha256"], "verdict": "supported"} for s in claims]
    answers[1]["citation"] = {
        "source_sha256": view["sources"]["s1"]["current"]["sha256"],
        "line": 2,
        "fields": ["log2FC"],
    }
    payload = {"review_sha256": pin, "answers": answers}
    save(root / "answers.json", payload)
    result = agent.attach_evidence(payload)
    save(root / "traces.json", result)
    assert result["summary"] == {"attached": 1, "disagreement": 2, "unverified": 3}
    # Collect actual Python responses. An MCP host would use the structuredContent for each RPC ID.
    receipts = []
    for item in answers:
        answer = dict(item, review_sha256=pin)
        key = answer.pop("claim_id")
        receipts.append({"claim_id": key, "response": agent.verify_claim(key, answer=answer)})
    # One dropped response must be requested again. Answers and evidence delivery are independent.
    incomplete = agent.audit_delivery(payload, receipts[:-1])
    assert incomplete["answered"] == 6 and incomplete["retry_ids"] == ["S0006"]
    audit = agent.audit_delivery(payload, receipts)
    assert audit["delivery_complete"] and audit["verified"] == 6
    save(root / "delivery.json", audit)
    cited = result["results"][1]
    assert cited["citation_issues"] == ["wrong_row", "missing_fields"]
    assert cited["attachment"]["line"] == 3 and cited["attachment"]["fields"] == ["log2FC", "padj"]
    assert not agent.accept_evidence("S0002", pin, cited["span_sha256"])["accepted"]

    # Only the host applies an edit. No approval decisions are made in this example.
    original = agent.verify_claim("S0001")["statement"]
    assert original["proposal"]["replacement"].endswith("下调（padj >= 0.05）。")
    child, new_pin = rr.update(draft, expect=pin, apply=["S0001"], out=revised)
    assert rr.verify(revised, expect=new_pin, parent=draft) == child
    assert (draft / "report.md").read_bytes() == report.read_bytes()
    assert child["summary"]["accepted"] == 0
    again = bm.open_review(revised, expect=new_pin)
    answer = again.explain_change("S0001")["statement"]
    assert answer["recheck"]["outcome"] == "resolved" and not answer["admissible"]
    assert child["statements"][2]["recheck"]["outcome"] == "remaining"
    save(root / "pins.json", {"draft": pin, "revised": new_pin})
    print("Original", draft / "review.html", pin)
    print("Answer audit", result["summary"])
    print("Verified replies", audit["verified"], "submitted answers", audit["answered"])
    print("Rechecked", revised / "review.html", new_pin)
    print("Compared with original", child["summary"]["recheck"])
    print("No rules were approved.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="a fresh directory")
    run(parser.parse_args().out)
