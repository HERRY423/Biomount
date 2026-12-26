"""Return checked edits in the reader's own answer format. Run with Python for an offline example.

This adapter accepts one specific writing contract: one ordered answer per statement, a CSV
with a single header and one physical line per record, and direction plus FDR < 0.05.
It only copies the exact checked replacement or fixes a row address. It never calculates
a new verdict from a measurement or accepts evidence for publication.
"""

import re
from pathlib import Path
from tempfile import TemporaryDirectory

import biomount


def _readback(text, trace):
    # Require the same subject, condition, threshold and grammar as the requesting host.
    prefix = f"gene:{trace['row']} [condition={trace['scope'].get('condition')}] was "
    match = re.fullmatch(re.escape(prefix) + r"(up|down)regulated \(FDR (<|>=) 0\.05\)\.", text)
    if not match:
        raise ValueError("expected the host's exact direction and FDR sentence")
    return match[1], "below" if match[2] == "<" else "not_below"


def feedback(agent, payload, receipts):
    """Format only actual, locally replayed verify_claim replies. The host supplies request IDs."""
    audit = agent.audit_delivery(payload, receipts)
    if not audit["delivery_complete"]:
        raise ValueError("retry inconsistent replies and resolve omitted answers before revising")
    received = {r["claim_id"]: r["response"] for r in receipts}
    states, values, replacements = [], [], []
    sources = set()
    for i, record in enumerate(audit["results"], 1):
        response = received[record["claim_id"]]
        answer = response["delivery"]
        if (
            response["redacted"]
            or answer["verdict"] != "supported"
            or answer["status"] not in {"attached", "disagreement"}
            or set(answer["citation_issues"]) - {"wrong_row"}
        ):
            raise ValueError("expected a complete, shared review of an asserted draft with a row citation")
        claim = response["statement"]
        trace = answer["attachment"] or answer["comparison"]
        sources.add(trace["source_sha256"])
        checks = {c["column"]: c for c in trace["checks"]}
        if (
            len(sources) != 1
            or trace["key"] != "gene"
            or set(trace["scope"]) != {"condition"}
            or trace["logic"] != {"all": claim["check_ids"]}
            or len(trace["checks"]) != 2
            or set(checks) != {"FDR", "log2FoldChange"}
            or checks["FDR"]["value"] != 0.05
            or trace["line"] < 2
        ):
            raise ValueError("expected one source and a complete direction and FDR pair")
        direction, band = _readback(claim["text"], trace)
        row = f"row={trace['line'] - 1:02d}"
        effect, prob = checks["log2FoldChange"], checks["FDR"]
        states.append(f"{i}. {row} FDR {prob['state']}, direction {effect['state']} (statement {claim['state']})")
        values.append(f"{i}. {row} log2FC={effect['observed']} FDR={prob['observed']}")
        if claim["state"] == "falsified":
            proposal = claim["proposal"]
            if (
                not proposal
                or proposal["trace_sha256"] != trace["trace_sha256"]
                or proposal["rechecked_state"] != "supported"
            ):
                raise ValueError("no rechecked replacement for this conflict")
            direction, band = _readback(proposal["replacement"], trace)
        elif "wrong_row" not in answer["citation_issues"]:
            continue
        replacements.append(f"{i}. {row} direction={direction} FDR={band}")
    lines = [*states, "Values from the verified rows:", *values]
    if replacements:
        lines.extend(["Proposed replacements for conflicts (check before using):", *replacements])
    return "\n".join(lines)


def example():
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        table, paper, folder = root / "values.csv", root / "paper.md", root / "review"
        table.write_bytes(b"gene,condition,log2FoldChange,FDR\nDemo,A,-1,.05\nDemo,B,2,.03\n")
        paper.write_bytes(
            b"gene:Demo [condition=A] was upregulated (FDR < 0.05).\n"
            b"gene:Demo [condition=B] was upregulated (FDR < 0.05).\n"
        )
        view, pin = biomount.review_report(paper, [table], out=folder)
        agent = biomount.open_review(folder, expect=pin, share_excerpts=True)
        source = view["sources"]["s1"]["current"]["sha256"]
        answers, receipts = [], []
        for claim in view["statements"]:
            key = claim["id"]
            # The reader cited data row 1 for both claims. Only the second row address needs repair.
            answer = {
                "span_sha256": claim["span_sha256"],
                "verdict": "supported",
                "citation": {"source_sha256": source, "line": 2, "fields": ["log2FoldChange", "FDR"]},
            }
            reply = agent.verify_claim(key, answer=dict(answer, review_sha256=pin))
            answers.append(dict(answer, claim_id=key))
            receipts.append({"claim_id": key, "response": reply})
        payload = {"review_sha256": pin, "answers": answers}
        text = feedback(agent, payload, receipts[::-1])
        assert text.splitlines()[-2:] == [
            "1. row=01 direction=down FDR=not_below",
            "2. row=02 direction=up FDR=below",
        ]
        print(text)


if __name__ == "__main__":
    example()
