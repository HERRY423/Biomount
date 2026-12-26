"""Trace transport must preserve the reader's actual verdict and respect the review boundary."""

import json
from hashlib import sha256

import pytest

from biomount import open_review
from biomount import report_review as rr
from biomount.brief_cli import main


@pytest.fixture
def review(tmp_path):
    source = tmp_path / "secret-study.csv"
    report = tmp_path / "secret-report.md"
    source.write_bytes(b"gene,condition,log2FC,FDR,pvalue\nPrivateID,A,-2.4,.00731,.0003\nPrivateID,B,1.69,.2,.02\n")
    report.write_bytes(
        b"gene:PrivateID [condition=A] was downregulated (FDR < .05).\n"
        b"gene:PrivateID [condition=B] was upregulated (FDR < .05).\n"
        b"gene:PrivateID [condition=C] was upregulated.\n"
        b"gene:PrivateID [condition=A] FDR < .01 therefore improves survival.\n"
        b"gene:PrivateID [condition=A] padj < .05.\n"
        b"gene:PrivateID [condition=A] was downregulated.\n"
        b"The mechanism remains unclear."
    )
    root = tmp_path / "root"
    v, pin = rr.create(report, [source], out=root)
    return root, pin, v


def answer(v, pin, n=0, verdict="supported", **kwargs):
    return dict(review_sha256=pin, span_sha256=v["statements"][n]["span_sha256"], verdict=verdict, **kwargs)


def batch(v, pin):
    keys = v["statements"]
    return {
        "review_sha256": pin,
        "answers": [
            {
                "claim_id": keys[i]["id"],
                "span_sha256": keys[i]["span_sha256"],
                "verdict": "supported" if i != 5 else "undetermined",
            }
            for i in [2, 3, 1, 0, 4, 5]
        ],
    }


def test_trace_has_every_original_field_and_no_unrelated_cells(review):
    root, pin, v = review
    agent = open_review(root, expect=pin, share_excerpts=True)
    c = agent.verify_claim("S0001", answer=answer(v, pin))["delivery"]
    assert c["status"] == "attached" and c["citation_issues"] == ["missing_citation"]
    trace = c["attachment"]
    assert trace["fields"] == ["FDR", "log2FC"] and trace["scope"] == trace["identity"] == {"condition": "A"}
    assert trace["source_sha256"] == sha256((root.parent / "secret-study.csv").read_bytes()).hexdigest()
    assert trace["review_sha256"] == pin and trace["report_sha256"] == v["report"]["sha256"]
    assert trace["line"] == 2 and trace["row_sha256"] == v["checks"][0]["current"]["row_sha256"]
    assert trace["address"] == {"line": 1, "column": 1, "paragraph": 1} and trace["purpose"] == "review_only"
    assert [(x["column"], x["op"], x["value"], x["raw"], x["observed"]) for x in trace["checks"]] == [
        ("FDR", "<", 0.05, ".00731", 0.00731),
        ("log2FoldChange", "<", 0, "-2.4", -2.4),
    ]
    assert trace["trace_sha256"] == v["statements"][0]["trace_sha256"]
    assert not agent.accept_evidence("S0001", pin, c["span_sha256"])["accepted"]
    trace["checks"].clear()
    assert agent.verify_claim("S0001", answer=answer(v, pin))["delivery"]["attachment"]["checks"]


def test_citation_corrections_conflicts_abstentions_and_omissions(review):
    root, pin, v = review
    agent = open_review(root, expect=pin, share_excerpts=True)
    payload = batch(v, pin)
    wrong = {"source_sha256": "a" * 64, "line": 3, "row_sha256": "b" * 64, "fields": ["log2FC", "pvalue"]}
    payload["answers"][3]["citation"] = wrong
    sent = json.dumps(payload)
    reply = agent.attach_evidence(payload)
    assert json.dumps(payload) == sent
    assert reply["summary"] == {"attached": 1, "disagreement": 1, "unverified": 3, "abstained": 1, "omitted": 1}
    item, conflict, scope, partial, missing, unsure, omitted = reply["results"]
    assert item["submitted_citation"] == wrong and item["attachment"]["line"] == 2
    assert item["citation_issues"] == ["wrong_source", "wrong_row", "missing_fields", "extra_fields"]
    assert conflict["verdict"] == "supported" and conflict["state"] == "falsified" and conflict["attachment"] is None
    assert conflict["comparison"]["fields"] == ["FDR", "log2FC"]
    assert scope["verification"] == "inapplicable" and partial["verification"] == "partial"
    assert missing["verification"] == "missing_evidence" and omitted["claim_id"] == "S0007"
    assert unsure["verdict"] == "undetermined"
    assert all(x["attachment"] is None for x in reply["results"][1:])
    assert v["statements"][-1]["verification"] == "unparsed"


def test_agreed_contradiction_is_available_for_review_only(review, tmp_path):
    root, pin, v = review
    v, pin = rr.update(root, expect=pin, confirm_all=True, out=tmp_path / "active")
    agent = open_review(tmp_path / "active", expect=pin, share_excerpts=True)
    citation = {"source_sha256": v["sources"]["s1"]["current"]["sha256"], "line": 3, "fields": ["log2FC", "FDR"]}
    ans = answer(v, pin, 1, "falsified", citation=citation)
    item = agent.call("verify_claim", {"claim_id": "S0002", "answer": ans})["delivery"]
    assert item["status"] == "attached" and not item["citation_issues"] and item["attachment"]["state"] == "falsified"
    assert not agent.accept_evidence("S0002", pin, item["span_sha256"])["accepted"]
    assert agent.accept_evidence("S0001", pin, v["statements"][0]["span_sha256"])["accepted"]


def test_redaction_and_draft_isolation_cover_every_new_path(review):
    root, pin, v = review
    agent = open_review(root, expect=pin, allow_drafts=True)
    data = batch(v, pin)
    data["answers"][3]["citation"] = {
        "source_sha256": v["sources"]["s1"]["current"]["sha256"],
        "line": 2,
        "fields": ["FDR"],
    }
    reply = agent.attach_evidence(data)
    assert reply["results"][0]["citation_issues"] == ["fields_redacted"]
    assert reply["results"][0]["attachment"]["line"] == 2
    claim = agent.verify_claim("S0002", answer=answer(v, pin, 1))
    assert claim["statement"]["has_proposal"] and "proposal" not in claim["statement"]
    draft = agent.verify_claim(text="gene:PrivateID [condition=A] was upregulated.")
    assert draft["statement"]["has_proposal"] and "proposal" not in draft["statement"]
    for value in (
        "PrivateID",
        "secret-",
        ".00731",
        "-2.4",
        "1.69",
        "log2FC",
        "log2FoldChange",
        "FDR",
        "downregulated",
        "replacement",
    ):
        assert value not in json.dumps([reply, claim, draft])
    with pytest.raises(ValueError):
        agent.verify_claim(text="gene:PrivateID [condition=A] was upregulated.", answer=answer(v, pin))
    with pytest.raises(ValueError):
        agent.call("attach_evidence", {"payload": data})


def test_deferral_blocks_automatic_delivery(review, tmp_path):
    root, pin, _ = review
    decisions = {
        "review_sha256": pin,
        "decisions": [{"id": "R0001", "choice": "defer", "reason": "awaiting validation"}],
    }
    v, t = rr.update(root, decisions=decisions, out=tmp_path / "next")
    d = open_review(tmp_path / "next", expect=t).verify_claim("S0001", answer=answer(v, t))["delivery"]
    assert d["status"] == "pending_review" and d["attachment"] is None


def test_true_disjunction_cannot_hide_a_conflicted_operand(tmp_path):
    report = tmp_path / "paper.md"
    report.write_text("AlleleID 44 is P/LP OR stars >= 2.")
    data = tmp_path / "result.csv"
    data.write_text("AlleleID,ClinicalSignificance,stars\n44,Conflicting classifications of pathogenicity,3\n")
    _, pin = rr.create(report, [data], out=tmp_path / "draft")
    v, pin = rr.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "active")
    (claim,) = v["statements"]
    assert claim["state"] == "supported" and claim["verification"] == "conflicted"
    assert not claim["admissible"] and not claim["trace_sha256"]
    assert v["summary"]["semantic"]["attention"] == 1
    assert v["summary"]["semantic"]["admissible"] == 0
    agent = open_review(tmp_path / "active", expect=pin, share_excerpts=True)
    result = agent.verify_claim(claim["id"], answer=answer(v, pin))["delivery"]
    assert result["status"] == "unverified" and result["attachment"] is None
    receipt = agent.accept_evidence(claim["id"], pin, claim["span_sha256"])
    assert not receipt["accepted"] and "incomplete_trace" in receipt["blocked_by"]


def test_batch_guards_do_not_drop_unrequested_statements_or_silently_rewrite_bad_ids(review):
    root, pin, v = review
    agent = open_review(root, expect=pin)
    data = batch(v, pin)
    first = data["answers"][0]
    assert agent.attach_evidence(dict(data, answers=[]))["summary"] == {"omitted": 7}
    for bad in [
        None,
        {},
        dict(data, review_sha256="0" * 64),
        dict(data, unexpected=1),
        dict(data, answers=[first, first]),
        dict(data, answers=[dict(first, claim_id="X")]),
        dict(data, answers=[dict(first, span_sha256="b" * 64)]),
        dict(data, answers=[dict(first, review_sha256=pin)]),
        dict(data, answers=[dict(first, verdict="ok")]),
        dict(data, answers=[dict(first, citation=None)]),
    ]:
        with pytest.raises(ValueError):
            agent.attach_evidence(bad)
    cite = {"source_sha256": "a" * 64, "line": 3, "fields": ["FDR"]}
    for bad in [
        {"line": True},
        {"line": 0},
        {"row_sha256": "bad"},
        {"fields": []},
        {"fields": ["a", "a"]},
        {"fields": "FDR"},
        {"path": "data.csv"},
    ]:
        with pytest.raises(ValueError):
            agent.verify_claim("S0001", answer=answer(v, pin, citation=dict(cite, **bad)))


def test_cli_and_mcp_attach_the_same_pinned_trace(review, tmp_path, capsys):
    root, pin, v = review
    payload = batch(v, pin)
    source = tmp_path / "answers.json"
    source.write_text(json.dumps(payload))
    command = ["review", "--verify", str(root), "--expect", pin, "--attach", str(source)]
    assert main(command) == 0
    reply = json.loads(capsys.readouterr().out)
    agent = open_review(root, expect=pin, share_excerpts=True)
    requests = {"name": "verify_claim", "arguments": {"claim_id": "S0001", "answer": answer(v, pin)}}
    message = agent.handle_bus("tools/call", requests, ["2025-11-25"])
    assert not message["isError"]
    receipt = message["structuredContent"]["delivery"]
    assert receipt == reply["results"][0] == agent.attach_evidence(payload)["results"][0]
    assert reply == agent.attach_evidence(payload)
    assert main([*command, "--fail-on", "answers"]) == 1
    assert json.loads(capsys.readouterr().out) == reply
    source.write_text(json.dumps(dict(payload, review_sha256="c" * 64)))
    assert main(command) == 2
    with pytest.raises(SystemExit) as stop:
        main(["review", "--demo", "--attach", str(source)])
    assert stop.value.code == 2
    assert not capsys.readouterr().out


def test_answer_gate_keeps_missing_and_incorrect_citations_distinct(tmp_path, capsys):
    report, data = tmp_path / "r.md", tmp_path / "r.csv"
    report.write_text("gene:X log2FC > 1.")
    data.write_text("gene,log2FC\nX,1.7\nY,0\n")
    view, pin = rr.create(report, [data], out=tmp_path / "first")
    item = {"verdict": "supported", "claim_id": "S0001", "span_sha256": view["statements"][0]["span_sha256"]}
    path = tmp_path / "answers.json"
    cmd = ["review", "--verify", str(tmp_path / "first"), "--expect", pin, "--fail-on", "answers"]
    with pytest.raises(SystemExit):
        main(cmd)
    src = view["sources"]["s1"]["current"]["sha256"]
    for answers, code in (
        ([item], 0),
        ([dict(item, citation={"source_sha256": src, "line": 2, "fields": ["log2FC"]})], 0),
        ([dict(item, citation={"source_sha256": src, "line": 3, "fields": ["log2FC"]})], 1),
        ([dict(item, verdict="falsified")], 1),
        ([dict(item, verdict="undetermined")], 1),
        ([], 1),
    ):
        path.write_text(json.dumps({"review_sha256": pin, "answers": answers}))
        assert main([*cmd, "--attach", str(path)]) == code
        entry = json.loads(capsys.readouterr().out)["results"][0]
        if entry.get("attachment"):
            assert entry["attachment"]["line"] == 2 and entry["attachment"]["purpose"] == "review_only"


def test_unchanged_text_with_changed_data_rejects_stale_proofs(review, tmp_path):
    root, pin, v = review
    payload = batch(v, pin)
    data = tmp_path / "new.csv"
    data.write_text((tmp_path / "secret-study.csv").read_text().replace("-2.4", "3.7"))
    after, rev = rr.update(root, [data], expect=pin, out=tmp_path / "new")
    assert after["statements"][0]["span_sha256"] == v["statements"][0]["span_sha256"]
    assert after["statements"][0]["trace_sha256"] != v["statements"][0]["trace_sha256"]
    client = open_review(tmp_path / "new", expect=rev, share_excerpts=True)
    with pytest.raises(ValueError, match="pin"):
        client.attach_evidence(payload)
    with pytest.raises(ValueError, match="pin"):
        client.verify_claim("S0001", answer=answer(v, pin))


def test_unedited_upstream_check_uses_only_requested_fields(tmp_path, upstream):
    table = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    paper = tmp_path / "p.md"
    paper.write_text("ENSMUSG00000023978 was downregulated.\nENSMUSG00000023978 was upregulated (padj < .05).")
    v, pin = rr.create(paper, [table], out=tmp_path / "draft")
    a = open_review(tmp_path / "draft", expect=pin, share_excerpts=True)
    detail = a.verify_claim("S0001", answer=answer(v, pin, 0, "falsified"))
    t = detail["delivery"]["attachment"]
    assert t["line"] == 2 and t["source_sha256"] == sha256(table.read_bytes()).hexdigest()
    assert t["fields"] == ["log2FoldChange"] and t["checks"][0]["raw"] == "5.015358"
    assert detail["statement"]["proposal"]["replacement"] == "ENSMUSG00000023978 was upregulated."
    assert a.verify_claim("S0002", answer=answer(v, pin, 1))["delivery"]["attachment"] is None


def test_host_audit_separates_actual_replies_from_missing_answers_and_wrong_results(review):
    root, pin, v = review
    agent = open_review(root, expect=pin)
    payload = batch(v, pin)
    receipts = [{"claim_id": s["id"], "response": agent.verify_claim(s["id"])} for s in reversed(v["statements"])]
    out = agent.audit_delivery(payload, receipts, prefetched=True)
    assert out["verified"] == out["expected"] == 7 and out["answered"] == 6
    assert not out["delivery_complete"] and out["unanswered_ids"] == ["S0007"] and not out["retry_ids"]
    payload["answers"].append(
        {"claim_id": "S0007", "span_sha256": v["statements"][6]["span_sha256"], "verdict": "undetermined"}
    )
    out = agent.audit_delivery(payload, receipts, prefetched=True)
    assert out["delivery_complete"] and out["results"][1]["answer_status"] == "disagreement"
    assert not agent.audit_delivery(payload, receipts)["verified"]
    # An RPC ID must be bound to the requested statement by the host before calling the verifier.
    receipts[0]["response"] = receipts[1]["response"]
    receipts[2]["response"]["review_sha256"] = "0" * 64
    receipts[3]["response"]["statement"]["evidence"] = [{"raw": "secret-content"}]
    receipts[5]["response"] = None
    out = agent.audit_delivery(payload, receipts[:-1], prefetched=True)
    assert not out["delivery_complete"] and out["verified"] == 2
    assert out["retry_ids"] == ["S0001", "S0002", "S0004", "S0005", "S0007"] and not out["unanswered_ids"]
    assert "secret-content" not in json.dumps(out)
    for wrong in (None, [receipts[0]] * 2, [{"claim_id": "S8888", "response": {}}], [{"claim_id": "S0001"}]):
        with pytest.raises(ValueError):
            agent.audit_delivery(payload, wrong)
    with pytest.raises(ValueError):
        agent.call("audit_delivery", {"payload": payload, "receipts": receipts})


@pytest.mark.parametrize("share", [False, True])
def test_host_audit_binds_the_submitted_answer_even_with_redacted_fields(review, share):
    root, pin, v = review
    agent = open_review(root, expect=pin, share_excerpts=share)
    payload = batch(v, pin)
    first = payload["answers"][0]
    first["citation"] = {"source_sha256": "b" * 64, "line": 2, "fields": ["a"]}
    receipts = []
    for entry in payload["answers"]:
        args = entry.copy()
        key = args.pop("claim_id")
        response = agent.verify_claim(key, answer=dict(args, review_sha256=pin))
        receipts.append({"claim_id": key, "response": response})
    assert agent.audit_delivery(payload, receipts)["verified"] == 6
    first["citation"]["fields"] = ["b"]
    out = agent.audit_delivery(payload, receipts)
    assert out["retry_ids"] == [first["claim_id"], "S0007"] and out["verified"] == 5
    first["citation"]["fields"] = ["a"]
    receipts.append({"claim_id": "S0007", "response": agent.verify_claim("S0007")})
    out = agent.audit_delivery(payload, receipts)
    assert out["verified"] == 7 and not out["delivery_complete"]
    payload["review_sha256"] = "c" * 64
    with pytest.raises(ValueError):
        agent.audit_delivery(payload, receipts)
