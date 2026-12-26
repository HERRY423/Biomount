"""The source cell, the compositional statement and permission to cite it are distinct."""

import pytest

from biomount import report_review
from biomount.brief_cli import main


def write(path, text):
    path.write_text(text, encoding="utf-8")
    return path


HEADER = "gene,padj,log2FoldChange,contrast,species,tissue,population,condition,baseMean,unit\n"
DATA = HEADER + "TP53,0.03141,1.5,,Homo sapiens,liver,adult,,37,TPM\n"
PAIRED = HEADER + "TP53,0.03141,1.5,cases vs controls,Homo sapiens,liver,adult,,37,TPM\n"


def review(tmp_path, paper, data=DATA):
    return report_review.create(
        write(tmp_path / "paper.md", paper), [write(tmp_path / "results.csv", data)], out=tmp_path / "draft"
    )


def test_reversing_one_character_cannot_pass_on_two_supported_cells(tmp_path):
    pattern = "患者组相对对照组的 TP53 显著{}调（log2FC 大于 1，padj 小于 0.05）。"
    view, pin = review(tmp_path, pattern.format("上") + pattern.format("下"), PAIRED)
    assert view["summary"]["preview"]["states"] == {"supported": 4}
    good, bad = view["statements"]
    assert [good["state"], bad["state"]] == ["supported", "falsified"]
    assert good["coverage"] == bad["coverage"] == "complete"
    assert not good["admissible"] and not bad["admissible"]
    direction = next(p for p in bad["parts"] if p["role"] == "direction")
    assert direction["text"] == "下调" and direction["issue"] == "direction_mismatch"
    assert bad["check_ids"] == ["R0003", "R0004"] and direction["check_ids"] == ["R0003"]
    assert {p["role"] for p in good["parts"]} >= {"direction", "contrast", "significance", "predicate"}
    assert report_review.verify(tmp_path / "draft", expect=pin) == view
    result, confirmed = report_review.update(tmp_path / "draft", expect=pin, out=tmp_path / "active", confirm_all=True)
    assert [s["admissible"] for s in result["statements"]] == [True, False]
    assert result["summary"]["semantic"]["attention"] == 1
    assert main(["review", "--verify", str(tmp_path / "active"), "--expect", confirmed, "--fail-on", "semantic"]) == 1


def test_sign_changes_without_crossing_numeric_threshold(tmp_path):
    _, pin = review(tmp_path, "TP53 is upregulated in cases vs. controls (log2FC > -2).", PAIRED)
    source = write(tmp_path / "refresh.csv", PAIRED.replace("1.5", "-1.0"))
    view, pin = report_review.update(
        tmp_path / "draft", [source], out=tmp_path / "active", expect=pin, confirm_all=True
    )
    assert view["checks"][0]["event"] == "unchanged"
    (claim,) = view["statements"]
    assert claim["baseline_state"] == "supported" and claim["state"] == "falsified"
    assert claim["event"] == "now_false" and claim["changed"]
    assert view["paragraphs"][0]["statement_attention"] == [claim["id"]]
    direction = next(p for p in claim["parts"] if p["role"] == "direction")
    assert direction["baseline_state"] == "supported" and direction["state"] == "falsified"
    assert direction["observed"] == -1 and direction["op"] == ">"
    assert main(["review", "--verify", str(tmp_path / "active"), "--expect", pin, "--fail-on", "change"]) == 1


@pytest.mark.parametrize(
    "text,state,issue,data",
    [
        ("TP53 was up-regulated in cases versus controls.", "supported", None, PAIRED),
        ("TP53 was not upregulated in cases vs controls.", "falsified", "direction_mismatch", PAIRED),
        ("TP53 未下调。", "supported", None, DATA),
        ("TP53 在对照组相对患者组上调。", "undetermined", "contrast_mismatch", PAIRED),
        ("TP53 increased in cases vs healthy.", "undetermined", "contrast_mismatch", PAIRED),
        ("TP53 expression was significantly increased.", "undetermined", "unverified_significance", DATA),
        ("TP53 was not significantly upregulated (padj < .05).", "undetermined", "ambiguous_scope", DATA),
        ("TP53 is downregulated (padj < .05).", "falsified", "direction_mismatch", DATA),
        ("TP53 in mouse liver had padj < 0.05.", "undetermined", "species_mismatch", DATA),
        ("TP53 in human liver had padj < 0.05.", "supported", None, DATA),
        ("TP53 in human lung had padj < 0.05.", "undetermined", "tissue_mismatch", DATA),
        ("小鼠肝脏中 TP53 上调。", "undetermined", "species_mismatch", DATA),
        ("TP53 [population=children] padj < .05.", "undetermined", "population_mismatch", DATA),
        ("TP53 baseMean > 30 TPM.", "supported", None, DATA),
        ("TP53 baseMean > 30 FPKM.", "undetermined", "unit_mismatch", DATA),
    ],
)
def test_direction_scope_and_units(tmp_path, text, state, issue, data):
    view, _ = review(tmp_path, text, data)
    (claim,) = view["statements"]
    assert claim["state"] == state, claim
    if issue:
        assert issue in claim["issues"]


def test_condition_and_population_must_apply_to_the_same_measurement(tmp_path):
    data = HEADER + "TP53,0.03141,1.5,,Homo sapiens,liver,adult,treated,37,TPM\n"
    paper = (
        "TP53 [population=adult] [condition=untreated] padj < .05.\n"
        "TP53 [population=adult] [condition=treated] padj < .05.\n"
        "TP53 [population=adult] padj < .05.\n"
        "TP53 [population=children] [condition=treated] padj < .05."
    )
    view, _ = review(tmp_path, paper, data)
    wrong, exact, missing, other = view["statements"]
    assert exact["state"] == "supported"
    assert all(s["state"] == "undetermined" for s in (wrong, missing, other))
    assert "condition_mismatch" in wrong["issues"]
    assert "unspecified_condition" in missing["issues"]
    assert "population_mismatch" in other["issues"]


def test_partial_statement_has_exact_unicode_ranges_and_no_automatic_admission(tmp_path):
    text = "  **TP53** 在人类肝脏中上调，padj < 0.05，因此能治愈所有患者。"
    view, pin = review(tmp_path, text)
    view, _ = report_review.update(tmp_path / "draft", out=tmp_path / "active", expect=pin, confirm_all=True)
    (claim,) = view["statements"]
    assert claim["coverage"] == "partial" and claim["state"] == "undetermined"
    assert not claim["admissible"]
    assert any("治愈" in g["text"] for g in claim["unverified"])
    assert claim["column"] == 3
    for piece in claim["parts"] + claim["unverified"]:
        assert text.strip()[piece["start"] : piece["end"]] == piece["text"]


@pytest.mark.parametrize(
    "clause,state",
    [
        ("padj < .01 OR log2FC > 1", "supported"),
        ("padj < .01 AND log2FC > 1", "falsified"),
        ("NOT (padj < .01 AND log2FC > 1)", "supported"),
        ("padj < .01 OR (log2FC > 1 AND baseMean > 100)", "falsified"),
        ("padj < .01 或 log2FC > 1", "supported"),
        ("非（padj < .05 且 log2FC > 1）", "falsified"),
        ("padj < .01 AND NOT log2FC > 1", "falsified"),
        ("padj < .05 OR log2FC < 0 AND baseMean > 100", "undetermined"),
        ("padj < .05 OR we saw a benefit", "undetermined"),
    ],
)
def test_boolean_scope(tmp_path, clause, state):
    result, _ = review(tmp_path, "gene:TP53 " + clause + ".")
    (claim,) = result["statements"]
    assert claim["state"] == state, claim


@pytest.mark.parametrize(
    "clause,state",
    [
        ("padj = 0.0314", "supported"),
        ("padj == 0.0314", "falsified"),
        ("padj = 0.03140", "falsified"),
        ("padj < 0.0314", "falsified"),
        ("padj = 3.14%", "supported"),
        ("log2FC = 1.4 ± 0.1", "supported"),
        ("log2FC = 1.4 ± 0.09", "falsified"),
    ],
)
def test_precision_policy(tmp_path, clause, state):
    view, pin = review(tmp_path, "TP53 " + clause)
    assert view["statements"][0]["state"] == view["checks"][0]["current"]["state"] == state
    assert report_review.verify(tmp_path / "draft", expect=pin) == view


def test_all_directions_on_unmodified_nfcore_release(upstream, tmp_path):
    """Two controlled claims per original observation. Derive the reference with Decimal independently."""
    import csv
    from decimal import Decimal

    table = upstream("treatment_mCherry_hND6_.deseq2.results.tsv")
    lines, expected = [], []
    with table.open(encoding="utf-8", newline="") as stream:
        for n, row in enumerate(csv.DictReader(stream, delimiter="\t"), 2):
            measured = Decimal(row["log2FoldChange"])
            gene = row["gene_id"]
            lines.append(f"{gene} was upregulated. {gene} 下调。")
            expected.extend([(n, measured > 0), (n, measured < 0)])
    paper = write(tmp_path / "paper.md", "\n".join(lines))
    result, pin = report_review.create(paper, [table], out=tmp_path / "first")
    assert result["summary"]["semantic"]["states"] == {"supported": 982, "falsified": 982}
    assert len(result["statements"]) == len(expected)
    for claim, row, (n, truth) in zip(result["statements"], result["checks"], expected):
        assert claim["coverage"] == "complete" and not claim["admissible"]
        assert row["current"]["line"] == n and row["current"]["field"] == "log2FoldChange"
        assert claim["state"] == ("supported" if truth else "falsified")
    assert report_review.verify(tmp_path / "first", expect=pin) == result


def test_real_multifield_evidence_and_unverified_prose_do_not_mix(upstream, tmp_path):
    import biomount as bm

    evidence = [upstream("clinvar_20261215_grch38_window.vcf"), upstream("treatment_mCherry_hND6_.deseq2.results.tsv")]
    text = (
        "VCV001749764 is Likely benign.\n"
        "VCV001749764 is Likely benign and has no impact.\n"
        "ENSMUSG00000076613 was significantly downregulated (log2FC > 1; padj < .05).\n"
        "ENSMUSG00000076613 was significantly upregulated (log2FC > 1; padj < .05).\n"
        "ENSMUSG00000076613 was upregulated in human liver.\n"
        "ENSMUSG00000023978 was significantly upregulated (padj < .05)."
    )
    _, pin = bm.review_report(write(tmp_path / "study.md", text), evidence, out=tmp_path / "draft")
    view, pin = report_review.update(tmp_path / "draft", expect=pin, out=tmp_path / "approved", confirm_all=True)
    agent = bm.open_review(tmp_path / "approved", expect=pin)
    statuses = [(s["state"], s["admissible"]) for s in view["statements"]]
    assert statuses == [
        ("supported", True),
        ("undetermined", False),
        ("falsified", False),
        ("supported", True),
        ("undetermined", False),
        ("undetermined", False),
    ]
    assert agent.find_evidence_gaps()["total"] == 4
    assert agent.verify_claim("S0003")["statement"]["evidence"][0]["current"]["state"] == "supported"


def test_directions_comparisons_and_scope_in_tables(tmp_path):
    text = (
        "Gene | padj | 方向 | Contrast | Tissue | Species\n---|---|---|---|---|---\n"
        "TP53 | <.05 | 下调 | cases vs controls | liver | human\n"
        "TP53 | <.05 | 上调 | cases vs controls | liver | human\n"
        "TP53 | <.05 | Up | controls vs cases | liver | human\n"
        "TP53 | <.05 | unclear | cases vs controls | liver | human\n"
        "TP53 | | up | cases vs controls | liver | human\n\n"
        "| Gene | Direction |\n|---|---|\n| TP53 | Down |\n\n"
        "| Gene | log2FC | Direction | Contrast | notes |\n|---|---|---|---|---|\n| TP53 | 1.5 | up | cases vs controls | causal? |"
    )
    result, pin = review(tmp_path, text, PAIRED)
    statements = result["statements"]
    assert [s["state"] for s in statements] == [
        "falsified",
        "supported",
        "undetermined",
        "undetermined",
        "undetermined",
        "undetermined",
        "undetermined",
    ]
    assert "unspecified_contrast" in statements[5]["issues"]
    assert statements[1]["parts"][2]["role"] == "direction"
    assert "contrast_mismatch" in statements[2]["issues"]
    assert "empty_cell" in statements[4]["issues"]
    assert statements[-1]["unverified"][0]["text"] == "causal?"
    assert report_review.verify(tmp_path / "draft", expect=pin) == result


def test_minimal_pairs_and_common_renderings(tmp_path):
    comparisons = {
        "与对照组相比，患者组 TP53 显著上调（log2FC>1，padj<0.05）。": "supported",
        "与患者组相比，对照组 TP53 显著上调（log2FC>1，padj<0.05）。": "undetermined",
        "患者组与对照组相比，TP53 显著上调（padj < 0.05）。": "supported",
        "TP53 在患者组中相对于对照组下调，padj 小于 0.05。": "falsified",
        "在患者组中，TP53 的表达量比对照组更高（log2FC>1，padj<0.05）。": "supported",
        "TP53 was higher in cases than in controls (padj < 0.05).": "supported",
        "TP53 increased in cases vs controls and.": "undetermined",
    }
    path = tmp_path / "paired"
    path.mkdir()
    paired, _ = review(path, "\n".join(comparisons), PAIRED)
    assert [s["state"] for s in paired["statements"]] == list(comparisons.values())
    cases = {
        "TP53 在人肝组织中上调。": "supported",
        "TP53 is not significant (padj ≥ .05).": "falsified",
        "TP53 padj 不小于 .05。": "falsified",
        "TP53 padj 不大于 .05。": "supported",
        "TP53 log2FC is not less than 1.": "supported",
        "TP53 padj is not < 0.05.": "falsified",
        "TP53 was NOT not upregulated.": "undetermined",
        "TP53 was never upregulated (padj < .05).": "undetermined",
        "TP53 padj < .05 and (log2FC > 1.": "undetermined",
        "TP53 ↓ (padj < .05).": "falsified",
        "TP53 padj ≈ .03.": "supported",
        "TP53 padj <0.050000000000000001.": "undetermined",
        "TP53 [timepoint=24h] upregulated.": "undetermined",
        "TP53: log2FC > 0 is associated with improved outcomes.": "undetermined",
        "TP53 ↑ (padj < .05).": "supported",
    }
    view, _ = review(tmp_path, "\n".join(cases))
    assert [s["state"] for s in view["statements"]] == list(cases.values())


def test_source_scope_is_never_guessed_and_drift_survives_acknowledgement(tmp_path):
    text = "TP53 in human liver had padj < .05."
    _, pin = review(tmp_path, text)
    fresh = write(tmp_path / "new.csv", DATA.replace("liver", "lung"))
    view, pin = report_review.update(
        tmp_path / "draft", [fresh], out=tmp_path / "changed", expect=pin, confirm_all=True
    )
    assert view["checks"][0]["current"]["issue"] == "identity_mismatch"
    assert view["statements"][0]["event"] == "lost_coverage" and not view["statements"][0]["admissible"]
    changes = {"review_sha256": pin, "decisions": [{"id": "R0001", "choice": "acknowledge", "reason": "noted"}]}
    seen, _ = report_review.update(tmp_path / "changed", out=tmp_path / "seen", decisions=changes)
    assert not seen["checks"][0]["attention"]
    assert not seen["statements"][0]["admissible"] and seen["summary"]["semantic"]["attention"] == 1


def test_ties_round_away_from_zero_and_strict_thresholds_never_round(tmp_path):
    values = ["1.44999", "1.45", "1.54999", "1.55", "-1.45", "-1.54999", "-1.55", "0.050000000000000001"]
    data = "gene,log2FC\n" + "".join(f"X{i},{x}\n" for i, x in enumerate(values))
    report = "\n".join(f"gene:X{i} log2FC = {target}." for i, target in enumerate(["1.5"] * 4 + ["-1.5"] * 3))
    report += "\ngene:X7 log2FC <= .05."
    result, _ = review(tmp_path, report, data)
    assert [s["state"] for s in result["statements"]] == [
        "falsified",
        "supported",
        "supported",
        "falsified",
        "supported",
        "supported",
        "falsified",
        "undetermined",
    ]
    assert result["checks"][-1]["issue"] == "precision_loss"
    assert result["checks"][1]["current"]["raw"] == "1.45"
    assert result["statements"][1]["parts"][-1]["rounding"] == "half_up"


def test_unmatched_scopes_mixed_sources_and_uninterpretable_contrasts_block_citation(tmp_path):
    from biomount import open_review

    source1 = write(tmp_path / "first.csv", "gene,padj,contrast\nTP53,0.03,\nDemo,0.03,private-label\n")
    source2 = write(tmp_path / "second.csv", "gene,log2FC\nTP53,1.6\n")
    paper = write(
        tmp_path / "paper.md", "TP53 padj < .05 and log2FC > 0.\ngene:Demo in cases vs controls had padj < .05."
    )
    _, pin = report_review.create(paper, [source1, source2], out=tmp_path / "draft")
    result, pin = report_review.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "active")
    assert result["summary"]["monitored"]["states"] == {"supported": 2}
    assert result["checks"][-1]["status"] == "unlinked"
    assert [s["issues"] for s in result["statements"]] == [["unverified_join"], ["unverified_contrast"]]
    assert open_review(tmp_path / "active", expect=pin).find_evidence_gaps()["total"] == 2


def test_rounding_does_not_silently_relax_other_numeric_comparisons(tmp_path):
    inputs = [
        "TP53 padj < .04 ± .02.",
        "TP53 padj = 0.03 ± -1.",
        "TP53 padj = 3.14% ± .1.",
        "TP53 padj = 0.03 ± bad.",
        "TP53 padj = 0.0314100000000000000000001.",
        "TP53 padj ≈ 0.",
        "TP53 padj ≈ 0e-3.",
        "TP53 padj = 0.01 ± 1e301.",
        "TP53 padj > 0.01 ± 0.01.",
    ]
    view, _ = review(tmp_path, "\n".join(inputs))
    assert len(view["statements"]) == len(inputs)
    assert all(s["state"] == "undetermined" and s["coverage"] == "unverified" for s in view["statements"])
    assert all(r["status"] == "unlinked" for r in view["checks"])


def test_no_expression_direction_from_an_unrelated_outcome_or_incompatible_unit(tmp_path):
    result, _ = review(
        tmp_path,
        "TP53 had padj < .05 and increased risk.\n"
        "TP53 padj < .05 TPM.\n"
        "TP53 会导致死亡率升高（padj 小于 .05）。\n"
        "TP53 padj < .05 therefore improves survival.\n"
        "TP53 was upregulated at 24 h.",
    )
    claims = result["statements"]
    assert len(result["checks"]) == 5
    assert all(s["state"] == "undetermined" and not s["admissible"] for s in claims)
    assert "unverified_outcome" in claims[0]["issues"]
    assert "incompatible_unit" in claims[1]["issues"]
    assert all("unverified_inference" in claims[i]["issues"] for i in (2, 3))
    assert "unverified_number_or_identifier" in claims[4]["issues"]


def test_heading_code_and_comment_ranges_remain_outside_any_admission(tmp_path):
    import biomount as bm

    report = "# Results\n\nTP53 padj < .05.\n```\nTP53 padj > .08.\n```\n\n<!-- Private comment -->\n"
    view, pin = review(tmp_path, report)
    assert len(view["statements"]) == 1 and view["coverage"]["excluded_ranges"] == [[1, 1], [4, 6], [8, 8]]
    result, pin = report_review.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "active")
    agent = bm.open_review(tmp_path / "active", expect=pin, allow_drafts=True)
    assert result["statements"][0]["admissible"]
    first = agent.find_evidence_gaps(limit=2)
    assert first["total"] == 0 and first["excluded_nonblank_lines"] == 5 and first["next_offset"] == 2
    assert agent.find_evidence_gaps(offset=first["next_offset"])["excluded_ranges"] == [[8, 8]]
    assert agent.verify_claim(text=report)["excluded_nonblank_lines"] == 5


def test_negation_and_disjunction_remain_grouped_in_the_receipt(tmp_path):
    import biomount as bm

    _, pin = review(tmp_path, "TP53 padj < .01 OR log2FC > 1.\nTP53 NOT (padj < .01 AND log2FC > 1).")
    result, pin = report_review.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "active")
    agent = bm.open_review(tmp_path / "active", expect=pin)
    for s in result["statements"]:
        received = agent.accept_evidence(s["id"], pin, s["span_sha256"])
        assert received["accepted"] and received["logic"] == s["logic"]
        assert received["evidence"][0]["current"]["state"] == "falsified"
    assert result["statements"][0]["logic"] == {"any": ["R0001", "R0002"]}
    assert result["statements"][1]["logic"] == {"not": [{"all": ["R0003", "R0004"]}]}


def test_table_and_prose_share_decimal_thresholds_without_rounding_bare_cells(tmp_path):
    rows = [
        ("< 3.14%", "falsified"),
        ("3.14%", "supported"),
        ("== 3.14%", "supported"),
        ("< 3.14000000000000001%", "undetermined"),
        ("0.031400000000000000001", "undetermined"),
        ("0.031", "falsified"),
        ("= 0.031", "supported"),
        ("≈ 0.031", "supported"),
        ("= 3.1% ± 0.04%", "supported"),
        ("= 3.1% ± 0.03%", "falsified"),
        ("= 3.1% ± 0.04", "undetermined"),
        ("< 5% and something else", "undetermined"),
    ]
    paper = "|gene|padj|\n|---|---|\n" + "".join(f"| TP53 | {cell} |\n" for cell, _ in rows)
    data = DATA.replace("0.03141", "0.0314")
    view, pin = review(tmp_path, paper + "\nTP53 padj < 3.14%.", data)
    assert [s["state"] for s in view["statements"]] == [state for _, state in rows] + ["falsified"]
    assert view["checks"][0]["suggestion"] == view["checks"][-1]["suggestion"]
    for (cell, state), claim in zip(rows, view["statements"]):
        part = next(p for p in claim["parts"] if p["role"] == "predicate")
        assert part["text"] == cell
        if state == "undetermined":
            assert any(gap["text"] == cell for gap in claim["unverified"])
    assert view["statements"][6]["parts"][1]["precision"] == "reported"
    assert view["statements"][8]["parts"][1]["precision"] == "absolute"
    assert report_review.verify(tmp_path / "draft", expect=pin) == view


def test_confusable_field_and_label_names_keep_their_unverified_text(tmp_path):
    view, _ = review(tmp_path, "TP53 ſtars > 1.\nTP53 is Pathogenİc.\nTP53 padj < 5%.")
    assert [s["state"] for s in view["statements"]] == ["undetermined", "undetermined", "supported"]
    assert all(s["unverified"] for s in view["statements"][:2])
