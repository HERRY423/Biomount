"""An optional gene marker binds two versions, preserves locations and cannot approve a study."""

import json
from hashlib import sha256

import pytest

import biomount as bm
from biomount import report_review as rr
from biomount.brief_cli import main


def mark(tmp_path, text, table):
    paper = tmp_path / "report.md"
    paper.write_bytes(text if isinstance(text, bytes) else text.encode())
    source = tmp_path / "source.csv"
    source.write_bytes(table.encode())
    return bm.review_report(paper, [source], out=tmp_path / "draft", link_symbols=True)


def test_marker_digests_addresses_and_no_automatic_approval(tmp_path):
    first = "Mink1 was downregulated."
    last = "evm.TU.contig_2141.6 NOT (log2FC < 0)."
    text = b"\xef\xbb\xbf" + ("  " + first + "  " + last + "\r\n").encode()
    source = "gene,log2FC\nMink1,4.2\nevm.TU.contig_2141.6,0.1\n"
    v, pin = mark(tmp_path, text, source)
    original, linked = (tmp_path / "draft/report.md").read_bytes(), (tmp_path / "draft/linked.md").read_bytes()
    assert original == text and linked == original.replace(b"Mink1", b"gene:Mink1").replace(b"evm.", b"gene:evm.")
    assert v["summary"]["symbol_links"] == {"marked": 2, "pending": 2}
    assert [s["state"] for s in v["statements"]] == ["falsified", "supported"]
    a, b = v["statements"]
    assert a["column"] == 3 and b["column"] == len(first) + 5
    for s, raw in zip(v["statements"], [first, last]):
        assert s["span_sha256"] == sha256(raw.encode()).hexdigest()
        assert s["linked_span_sha256"] == sha256(("gene:" + raw).encode()).hexdigest()
        for part in s["parts"] + s["unverified"]:
            assert raw[part["start"] : part["end"]] == part["text"]
    assert a["proposal"]["replacement"] == "Mink1 was upregulated."
    agent = bm.open_review(tmp_path / "draft", expect=pin, share_excerpts=True, allow_drafts=True)
    verdict = {"verdict": "supported", "review_sha256": pin, "span_sha256": b["span_sha256"]}
    r = agent.verify_claim(b["id"], answer=verdict)
    trace = r["delivery"]["attachment"]
    assert trace["report_sha256"] == sha256(original).hexdigest()
    assert trace["linked_report_sha256"] == v["linked_report_sha256"] == sha256(linked).hexdigest()
    assert trace["linked_span_sha256"] == b["linked_span_sha256"]
    assert "revision_review_required" in r["statement"]["blocked_by"]
    assert agent.verify_claim(text=last)["statement"]["linked_span_sha256"] == b["linked_span_sha256"]
    with pytest.raises(ValueError, match="pin"):
        agent.verify_claim(b["id"], answer=dict(verdict, span_sha256=b["linked_span_sha256"]))
    with pytest.raises(ValueError, match="eligible"):
        rr.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "bulk")
    new, rev = rr.update(tmp_path / "draft", expect=pin, apply=["S0001"], out=tmp_path / "changed")
    assert rr.verify(tmp_path / "changed", expect=rev, parent=tmp_path / "draft") == new
    assert (tmp_path / "changed/report.md").read_bytes() == text.replace(b"downregulated", b"upregulated")
    assert (tmp_path / "changed/linked.md").read_bytes() == linked.replace(b"downregulated", b"upregulated")
    assert new["summary"]["symbol_links"] == {"marked": 2, "pending": 2}
    assert all(r["requires_review"] for r in new["checks"])


def test_tampering_with_either_text_fails_and_old_review_pin_cannot_travel(tmp_path):
    original = "Yrdc was downregulated."
    v, pin = mark(tmp_path, original, "gene,log2FC\nYrdc,-1\n")
    root = tmp_path / "draft"
    for path in [root / "report.md", root / "linked.md", next((root / "inputs").iterdir())]:
        raw = path.read_bytes()
        path.write_bytes(raw + b"\n")
        with pytest.raises(ValueError):
            bm.open_review(root, expect=pin)
        path.write_bytes(raw)
    assert rr.verify(root, expect=pin) == v
    decisions = {
        "review_sha256": pin,
        "decisions": [{"id": "R0001", "choice": "accept", "reason": "confirmed symbol"}],
    }
    active, now = rr.update(root, decisions=decisions, out=tmp_path / "active")
    assert active["statements"][0]["admissible"] and active["summary"]["symbol_links"]["pending"] == 0
    report = tmp_path / "updated.md"
    report.write_text("\n" + original)
    nxt, new = rr.update(tmp_path / "active", expect=now, revise=report, out=tmp_path / "next")
    assert nxt["statements"][0]["admissible"]
    assert nxt["linked_report_sha256"] != v["linked_report_sha256"]
    with pytest.raises(ValueError, match="pin"):
        bm.open_review(tmp_path / "next", expect=new).accept_evidence("S0001", now, v["statements"][0]["span_sha256"])


def test_marker_requires_a_unique_exact_name_at_the_start_of_the_span(tmp_path):
    paper = (
        "mink1 was downregulated.\n"
        "Mink1 was downregulated.\n"
        "Mink1 [condition=A] was downregulated.\n"
        "Mink1 [condition=C] was upregulated.\n"
        "Mink1-extra was downregulated.\n"
        "We observed Yrdc was upregulated.\n"
        "May be upregulated.\n"
        "Yrdc was downregulated.\n"
        "gene:Yrdc was downregulated.\n"
        "rs123 was upregulated.\n"
        "AlleleID 44 was downregulated.\n"
    )
    data = "gene,log2FC,condition\nMink1,-1,A\nMink1,2,B\nYrdc,.5,\nMay,1,\nrs123,2,\nAlleleID,-1,\n"
    result, _ = mark(tmp_path, paper, data)
    assert [(m["line"], m["name"]) for m in result["markers"]] == [(3, "Mink1"), (8, "Yrdc")]
    assert (tmp_path / "draft/linked.md").read_text().count("gene:") == 3
    assert result["statements"][2]["state"] == "supported"
    assert all(result["statements"][i]["trace_sha256"] is None for i in [0, 1, 3, 4, 5, 6, 9, 10])


def test_cli_marker_is_opt_in_and_original_prose_is_unchanged(tmp_path, capsys):
    paper, source = tmp_path / "p.md", tmp_path / "d.csv"
    paper.write_text("c82939_g1 was downregulated.")
    source.write_text("gene,log2FC\nc82939_g1,-2\n")
    same, _ = rr.create(paper, [source], out=tmp_path / "standard")
    assert "markers" not in same and not (tmp_path / "standard/linked.md").exists()
    assert same["statements"][0]["coverage"] == "unverified"
    with pytest.raises(ValueError):
        rr.create(paper, [source], out=tmp_path / "wrong", link_symbols=1)
    assert (
        main(["review", str(paper), str(source), "--link-symbols", "--json", "--out", str(tmp_path / "marked")]) == 0
    )
    marked = json.loads(capsys.readouterr().out)
    assert marked["statements"][0]["state"] == "supported" and not marked["statements"][0]["admissible"]
    assert (tmp_path / "marked/report.md").read_bytes() == paper.read_bytes()
