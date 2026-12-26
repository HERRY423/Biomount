"""A condition is part of the address. A conflicting address is not a negative observation."""

from hashlib import sha256

import pytest

from biomount import open_review, review_bundle
from biomount import report_review as rr


def write(path, text):
    path.write_bytes(text.encode())
    return path


def review(root, text, *sources):
    paths = [write(root / f"study{i}.csv", body) for i, body in enumerate(sources)]
    return rr.create(write(root / "paper.md", text), paths, out=root / "draft")


# Controlled sentences using AGTR1 in PMC5390434, Table 1, sorted in different orders.
# SYAP1 and AMOT are from PMC11101176, Table 3. Signs are relative to the stated reference.
AGTR1 = "gene,log2FC,condition\nAGTR1,-3.51,thermoneutral\nAGTR1,6.00,heat\n"
SEX = "gene,log2FC,group,reference\nAMOT,-0.7,males,females\nSYAP1,-0.8,males,females\n"


def test_joint_selection_is_independent_of_order_and_sign(tmp_path):
    paper = (
        "AGTR1 [condition=heat] was downregulated.\n"
        "AGTR1 [condition=thermoneutral] was downregulated.\n"
        "AGTR1 was downregulated.\nAGTR1 [condition=other] was upregulated."
    )
    view, pin = review(tmp_path, paper, AGTR1)
    assert [s["state"] for s in view["statements"]] == ["falsified", "supported", "undetermined", "undetermined"]
    first, second, plain, other = view["checks"]
    assert [first["current"]["line"], second["current"]["line"]] == [3, 2]
    assert first["current"]["field"] == "log2FC" and first["current"]["raw"] == "6.00"
    assert plain["issue"] == "ambiguous_row" and other["issue"] == "scope_mismatch"
    for r in (plain, other):
        assert r["status"] == "unlinked" and "line" not in r["current"] and r["current"]["value"] is None
    swapped = "gene,log2FC,condition\nAGTR1,-2,heat\nAGTR1,-3.51,thermoneutral\n"
    active, pin = rr.update(
        tmp_path / "draft",
        [write(tmp_path / "new.csv", swapped)],
        out=tmp_path / "active",
        expect=pin,
        confirm_all=True,
    )
    first, second = active["checks"][:2]
    assert first["changed"] and first["event"] == "now_supported"
    assert first["baseline"]["line"] == 3 and first["current"]["line"] == 2
    assert second["event"] == "unchanged" and not second["value_changed"]
    assert active["summary"]["accepted"] == 2
    assert rr.verify(tmp_path / "active", expect=pin) == active


def test_single_wrong_block_is_never_a_factual_refutation_or_approvable(tmp_path):
    view, pin = review(tmp_path, "AGTR1 [condition=heat] was upregulated.", AGTR1.rsplit("AGTR1", 1)[0])
    (item,) = view["checks"]
    assert item["issue"] == "condition_mismatch" and "row_sha256" not in item["current"]
    (claim,) = view["statements"]
    assert claim["state"] == "undetermined" and claim["coverage"] == "unverified"
    decisions = {"review_sha256": pin, "decisions": [{"id": item["id"], "choice": "accept", "reason": "checked"}]}
    with pytest.raises(ValueError, match="cannot confirm"):
        rr.update(tmp_path / "draft", out=tmp_path / "no", decisions=decisions)


def test_duplicate_observations_never_win_by_file_order_or_completeness(tmp_path):
    report = "AGTR1 [condition=heat] was upregulated."
    view, _ = review(tmp_path, report, AGTR1 + "AGTR1,NA,heat\n")
    assert view["checks"][0]["issue"] == "ambiguous_row" and not view["checks"][0]["confirmable"]
    other = tmp_path / "duplicate"
    other.mkdir()
    view, _ = review(other, report, AGTR1, AGTR1)
    assert view["checks"][0]["issue"] == "ambiguous_source"
    exact = tmp_path / "exact"
    exact.mkdir()
    view, _ = review(exact, report, AGTR1.rsplit("AGTR1", 1)[0], AGTR1)
    assert view["checks"][0]["candidates"] == ["s2"] and view["checks"][0]["current"]["line"] == 3


def test_ordered_comparisons_and_separate_columns_are_equivalent_but_never_reversed(tmp_path):
    text = (
        "AMOT in males vs females was downregulated.\nSYAP1 in females vs males was upregulated.\n"
        "gene:AMOT [group=males] [reference=females] was upregulated.\n"
        "gene:SYAP1 [reference=males] was upregulated.\n"
        "|基因|组别|参考组|方向|\n|---|---|---|---|\n|SYAP1|males|females|下调|\n"
        "|AMOT|females|males|上调|\n"
    )
    view, _ = review(tmp_path, text, SEX)
    statements = view["statements"]
    assert [s["state"] for s in statements] == [
        "supported",
        "undetermined",
        "falsified",
        "undetermined",
        "supported",
        "undetermined",
    ]
    assert "contrast_mismatch" in statements[1]["issues"] and "unverified_contrast" in statements[3]["issues"]
    assert view["checks"][4]["current"]["identity"]["group"] == "males"
    root = tmp_path / "contrast"
    root.mkdir()
    view2, _ = review(
        root, text, SEX.replace("group,reference", "contrast").replace("males,females", "males vs females")
    )
    assert [s["state"] for s in view2["statements"]] == [s["state"] for s in statements]


def test_method_probability_and_time_are_independent_coordinates(tmp_path):
    # Values from the two analyses of the same public study in the frozen method panel.
    header = "gene,padj,pvalue,method,adjustment,timepoint,effect_unit\n"
    data = header + (
        "SERPINA3,0.02831,0.001,edgeR,BH,24h,log2\n"
        "SERPINA3,0.06534,0.001,DESeq2,BH,24h,log2\n"
        "SERPINA3,0.001,0.001,DESeq2,BH,48h,log2\n"
    )
    text = (
        "SERPINA3 [method=edgeR] [adjustment=BH] [timepoint=24h] padj < .05.\n"
        "SERPINA3 [method=DESeq2] [timepoint=24h] padj < .05.\n"
        "SERPINA3 [method=DESeq2] [timepoint=24h] pvalue < .05.\n"
        "SERPINA3 [method=DESeq2] padj < .05.\n"
        "SERPINA3 [method=edgeR] [effect_unit=ln] padj < .05.\n"
        "SERPINA3 [method=edger] padj < .05.\n"
        "SERPINA3 [method=DESeq2] [timepoint=48h] FDR < .05."
    )
    view, pin = review(tmp_path, text, data)
    assert [s["state"] for s in view["statements"]] == [
        "supported",
        "falsified",
        "supported",
        "undetermined",
        "undetermined",
        "undetermined",
        "undetermined",
    ]
    assert [r["current"].get("line") for r in view["checks"]] == [2, 3, 3, None, None, None, 4]
    assert view["checks"][-1]["issue"] == "missing_column"
    drift = write(tmp_path / "drift.csv", data.replace("edgeR,BH", "edgeR,BY"))
    changed, _ = rr.update(tmp_path / "draft", [drift], expect=pin, confirm_all=True, out=tmp_path / "changed")
    assert changed["checks"][0]["current"]["issue"] == "identity_mismatch"
    assert changed["statements"][0]["event"] == "lost_coverage"


def test_redundant_scope_and_unparseable_labels_fail_closed(tmp_path):
    csv = "gene,log2FC,contrast,group,reference\nAMOT,-0.7,males vs females,females,males\n"
    text = (
        "AMOT in males vs females was downregulated.\n"
        "AMOT [contrast=males vs females] [reference=males] was downregulated.\n"
        "AMOT [group=males] [group=females] [reference=males] was downregulated.\n"
        "AMOT [contrast=uninterpretable] was downregulated.\n"
    )
    view, _ = review(tmp_path, text, csv)
    assert all(s["state"] == "undetermined" for s in view["statements"])
    assert view["checks"][0]["issue"] == "identity_mismatch"
    assert view["checks"][2]["issue"] == "ambiguous_group"
    root = tmp_path / "headers"
    root.mkdir()
    with pytest.raises(ValueError, match="ambiguous evidence header"):
        review(root, text, csv.replace("contrast", "reference_group"))


def test_scope_values_cannot_inject_a_second_predicate_or_entity(tmp_path):
    view, pin = review(
        tmp_path,
        "AGTR1 [condition=AMOT padj > 0] was upregulated.",
        "gene,condition,log2FC,padj\nAGTR1,AMOT padj > 0,6,.01\nAMOT,x,-1,.5\n",
    )
    assert len(view["checks"]) == 1 and view["checks"][0]["rule"]["row"] == "AGTR1"
    assert view["statements"][0]["state"] == "supported"
    draft = open_review(tmp_path / "draft", expect=pin, allow_drafts=True)
    assert draft.verify_claim(text="AGTR1 [condition=AMOT padj > 0] ↑")["statement"]["state"] == "supported"


def test_format_two_byte_replay_and_approval_migration(tmp_path):
    """Golden pin and offline page from the pre-migration 0.5.0 wheel."""
    paper = write(
        tmp_path / "paper.md",
        "gene:AGTR1 [condition=heat] was upregulated.\ngene:AMOT in males vs females was downregulated.\ngene:SERPINA3 padj < .05.\n",
    )
    data = write(
        tmp_path / "measure.csv",
        "gene,log2FC,condition,contrast,padj\nAGTR1,-3.51,thermoneutral,,NA\nAMOT,-0.7,,males vs females,0.0000519\nSERPINA3,1,,,0.02831\n",
    )
    plan, raw, files = review_bundle.inputs(paper, [data], [], None)
    plan["format"] = "report-review/2"
    legacy = tmp_path / "legacy"
    v, pin = review_bundle.write(legacy, plan, raw, files)
    assert pin == "4e9a9825dae5465cff53a35810fc84f1d22c2c6745959ec894fb79c77e9b2e9f"
    assert (
        sha256((legacy / "review.html").read_bytes()).hexdigest()
        == "d14af57bb751d1f996aeb78520e3a19a033b1e7058746dd30df0e9f740f58317"
    )
    assert rr.verify(legacy, expect=pin) == v
    assert v["statements"][0]["state"] == "falsified"
    with pytest.raises(ValueError, match="expect"):
        rr.update(legacy, out=tmp_path / "unpinned")
    migrated, migrated_pin = rr.update(legacy, expect=pin, out=tmp_path / "migrated")
    assert migrated["format"] == "report-review/3" and migrated["report"] == v["report"]
    assert migrated["summary"]["accepted"] == 0 and migrated["statements"][0]["state"] == "undetermined"
    assert rr.verify(tmp_path / "migrated", expect=migrated_pin, parent=legacy) == migrated
    with pytest.raises(ValueError, match="new edition"):
        rr.update(tmp_path / "migrated", expect=migrated_pin, out=tmp_path / "noop")
    v, now = rr.update(legacy, expect=pin, confirm_all=True, out=tmp_path / "active")
    assert v["format"] == "report-review/3" and v["version"] == "0.5.0"
    assert v["statements"][0]["state"] == "undetermined"
    assert [r["status"] for r in v["checks"]] == ["unlinked", "accepted", "accepted"]
    assert v["checks"][0]["requires_review"]
    assert rr.verify(tmp_path / "active", expect=now, parent=legacy) == v


def test_even_one_named_condition_does_not_supply_an_implicit_population(tmp_path):
    body = "AGTR1 was downregulated.\nAGTR1 [condition=thermoneutral] was downregulated."
    v, pin = review(tmp_path, body, AGTR1.rsplit("AGTR1", 1)[0])
    one, two = v["statements"]
    assert one["state"] == "undetermined" and "unspecified_condition" in one["issues"]
    assert one["verification"] == "inapplicable" and not one["trace_sha256"]
    assert not v["checks"][0]["confirmable"] and "line" not in v["checks"][0]["current"]
    assert two["state"] == "supported"
    result, _ = rr.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "confirmed")
    assert result["summary"]["accepted"] == 1


def test_condition_and_reference_pair_requires_both_coordinates(tmp_path):
    data = "gene,condition,reference_group,log2FC\nX,A,B,2\nX,A,C,-2\nX,C,A,1\n"
    v, _ = review(
        tmp_path,
        "gene:X [condition=A] [reference=B] ↑.\ngene:X [condition=A] [reference=C] ↑.\n"
        "gene:X [condition=C] ↑.\n|gene|condition|reference|direction|\n|---|---|---|---|\n|X|C||up|",
        data,
    )
    assert [c["state"] for c in v["statements"]] == ["supported", "falsified", "undetermined", "undetermined"]
    assert "unspecified_contrast" in v["statements"][2]["issues"]
    assert "empty_scope" in v["statements"][3]["issues"]


def test_opaque_group_names_preserve_case_in_all_three_notations(tmp_path):
    data = "gene,group,reference,log2FC\nX,A,a,1\nX,a,A,-1\n"
    text = (
        "gene:X [group=A] [reference=a] ↑.\ngene:X [contrast=a vs A] ↑.\n"
        "gene:X in A vs a was upregulated.\n"
        "|gene|contrast|direction|\n|---|---|---|\n|X|a vs A|down|\n"
    )
    v, _ = review(tmp_path, text, data)
    assert [s["state"] for s in v["statements"]] == ["supported", "falsified", "supported", "supported"]
    assert [r["current"]["line"] for r in v["checks"]] == [2, 3, 2, 3]
    root = tmp_path / "paired"
    root.mkdir()
    other, _ = review(root, text, data.replace("group,reference", "condition,reference_group"))
    assert [r["current"]["line"] for r in other["checks"]] == [2, 3, 2, 3]


def test_method_is_part_of_a_single_imported_block_and_aliases_are_canonical(tmp_path):
    data = "gene,Analysis_Method,Adjustment_Method,Time_Point,log2FC\nX,edgeR,BH,24h,-1\n"
    text = (
        "gene:X [timepoint=24h] ↑.\n"
        "gene:X [method=DESeq2] ↑.\n"
        "gene:X [method=edgeR] [timepoint=24h] [adjustment=BH] ↑.\n"
        "gene:X [analysis_method=edgeR] [time_point=24h] [adjustment_method=BH] ↑.\n"
    )
    v, _ = review(tmp_path, text, data)
    a, b, c, d = v["statements"]
    assert "unspecified_method" in a["issues"] and "method_mismatch" in b["issues"]
    assert all(s["verification"] == "inapplicable" and not s["trace_sha256"] for s in (a, b))
    assert all(s["verification"] == "falsified" and s["proposal"] for s in (c, d))
    assert v["checks"][2]["current"]["identity"] == {"method": "edgeR", "adjustment": "BH", "timepoint": "24h"}
    assert v["checks"][2]["scope"] == v["checks"][3]["scope"]


def test_omitted_timepoint_and_non_log2_effect_cannot_generate_corrections(tmp_path):
    table = "gene,TimePoint,Effect_Unit,log2FC,padj\nX,24h,log2,1,.04\nY,24h,ln,-1,.02\nZ,24h,unknown,-1,.03\n"
    v, pin = review(
        tmp_path,
        "gene:X was downregulated.\ngene:X [timepoint=24h] was downregulated.\n"
        "gene:Y [timepoint=24h] [effect_unit=ln] log2FC > 0.\ngene:Y [timepoint=24h] ↑.\n"
        "gene:Z [timepoint=24h] log2FC > 0.\ngene:Y [timepoint=24h] padj < .05.\n"
        "gene:Y [group=A] log2FC > 0.",
        table,
    )
    a, b, c, d, e, f, g = v["statements"]
    assert "unspecified_timepoint" in a["issues"] and b["proposal"]
    assert "unverified_contrast" in g["issues"]
    assert all("incompatible_effect_unit" in s["issues"] for s in (c, d, e))
    for claim in (a, c, d, e, g):
        assert claim["verification"] == "inapplicable" and claim["state"] == "undetermined"
        assert not claim["trace_sha256"] and not claim["proposal"]
    assert f["verification"] == "supported"
    assert rr.verify(tmp_path / "draft", expect=pin) == v


def test_bilingual_scope_headers_do_not_hide_or_duplicate_a_coordinate(tmp_path):
    data = "gene,时间点,方法,效应单位,log2FC\nX,24h,edgeR,log2FC,-2\n"
    v, _ = review(tmp_path, "gene:X [时间点：24h] [方法=edgeR] 下调。\ngene:X [时间点=24h] 上调。", data)
    first, second = v["statements"]
    assert first["verification"] == "supported" and second["verification"] == "inapplicable"
    assert v["checks"][0]["scope"] == {"timepoint": "24h", "method": "edgeR"}
    duplicate = tmp_path / "dup"
    duplicate.mkdir()
    with pytest.raises(ValueError, match="ambiguous evidence header"):
        review(duplicate, "gene:X ↑.", data.replace("方法", "AMethod,METHOD,方法"))


def test_identifiers_and_label_tokens_do_not_merge_across_hidden_markup(tmp_path):
    data = "gene,condition,log2FC\nXY,AB,-3\nX__Y,A__B,1\n"
    text = (
        "gene:X__Y [condition=A__B] ↑.\ngene:XY [condition=A__B] ↑.\n"
        "gene:XY [condition=A**B] ↑.\ngene:XY [condition=**AB**] ↑.\n"
        "gene:XY [condition=AB] [method=] ↑.\n"
        "|gene|condition|direction|\n|---|---|---|\n|X__Y|A__B|up|\n"
    )
    v, _ = review(tmp_path, text, data)
    assert [r["state"] for r in v["statements"]] == [
        "supported",
        "undetermined",
        "undetermined",
        "undetermined",
        "undetermined",
        "supported",
    ]
    for i in [0, 5]:
        assert v["checks"][i]["current"]["line"] == 3
    for s in v["statements"][1:5]:
        assert not s["trace_sha256"] and not s["proposal"]


def test_boolean_global_label_has_scope_over_every_branch(tmp_path):
    data = "gene,condition,log2FC,FDR\nX,A,1,0.2\nX,B,-1,0.001\n"
    text = (
        "gene:X [condition=A] log2FC > 0 OR FDR < .05.\n"
        "gene:X [condition=B] NOT (log2FC > 0 OR FDR < .05).\n"
        "gene:X log2FC > 0 OR [condition=B] FDR < .05.\n"
        "gene:X NOT [condition=B] (log2FC > 0 OR FDR < .05).\n"
    )
    v, _ = review(tmp_path, text, data)
    a, b, c, d = v["statements"]
    assert a["verification"] == "supported" and b["verification"] == "falsified"
    assert all(s["trace_sha256"] and not s["proposal"] for s in (a, b))
    assert all(not s["trace_sha256"] and "ambiguous_scope" in s["issues"] for s in (c, d))


@pytest.mark.parametrize(
    "headers,values",
    [
        ("contrast", "males vs females"),
        ("CONTRAST", "males vs females"),
        ("对比", "males vs females"),
        ("group,reference", "males,females"),
        ("comparison_group,reference_group", "males,females"),
        ("组别,参考组", "males,females"),
        ("condition,reference", "males,females"),
    ],
)
def test_single_export_needs_the_same_comparison_in_every_header_layout(tmp_path, headers, values):
    data = f"gene,log2FC,padj,{headers}\nAMOT,-0.7,0.01,{values}\n"
    paper = (
        "AMOT was upregulated.\n"
        "AMOT [contrast=males vs females] was upregulated.\n"
        "AMOT [group=males] [reference=females] was downregulated.\n"
        "AMOT padj < 0.05.\n"
        "AMOT [contrast=females vs males] was upregulated."
    )
    view, pin = review(tmp_path, paper, data)
    absent, reverse, exact, probability, other = view["statements"]
    assert reverse["state"] == "falsified" and reverse["proposal"]
    assert exact["state"] == "supported" and exact["trace_sha256"]
    for missing in (absent, probability, other):
        assert missing["state"] == "undetermined" and missing["verification"] == "inapplicable"
        assert not missing["trace_sha256"] and not missing["proposal"]
        check = view["checks"][view["statements"].index(missing)]
        assert check["status"] == "unlinked" and not check["confirmable"] and "line" not in check["current"]
    assert (
        absent["issues"]
        == probability["issues"]
        == ["unspecified_condition" if headers.startswith("condition,") else "unspecified_contrast"]
    )
    assert "contrast_mismatch" in other["issues"]
    confirmed, active = rr.update(tmp_path / "draft", expect=pin, confirm_all=True, out=tmp_path / "active")
    assert confirmed["summary"]["accepted"] == 2 and confirmed["summary"]["semantic"]["admissible"] == 1
    client = open_review(tmp_path / "active", expect=active)
    for item in (absent, probability, other):
        delivery = client.verify_claim(
            item["id"], answer={"review_sha256": active, "span_sha256": item["span_sha256"], "verdict": "supported"}
        )["delivery"]
        assert delivery["status"] == "unverified" and not delivery["attachment"] and not delivery["comparison"]


def test_legacy_approval_is_dropped_only_where_the_comparison_was_implicit(tmp_path):
    """Golden pins obtained via create and --confirm-all on the prior report-review/2 wheel."""
    src = write(tmp_path / "table.csv", "gene,padj,log2FC,contrast\nAMOT,0.01,-0.7,males vs females\n")
    paper = write(
        tmp_path / "paper.md", "AMOT was downregulated.\nAMOT [contrast=males vs females] was downregulated."
    )
    plan, raw, files = review_bundle.inputs(paper, [src], [], None)
    plan["format"] = "report-review/2"
    first, pin = review_bundle.write(tmp_path / "original", plan, raw, files)
    assert pin == "e8b83e9be75c3c513fcbbafd137af0c4392ab337f2715802aa14e7734e0f1e49"
    plan.update(generation=2, parent_sha256=pin)
    plan["decisions"] = {
        c["id"]: {
            "choice": "accept",
            "rule": c["rule"],
            "identity": c["current"]["identity"],
            "span_sha256": c["span"]["sha256"],
            "decision_pin": pin,
            "reason": "Confirmed with --confirm-all",
        }
        for c in first["checks"]
    }
    old, trusted = review_bundle.write(tmp_path / "old", plan, raw, files)
    assert trusted == "a833bdb320295a09f054bdbf54c96f9f58a81a0c71d4f5d7fdcf4dc967890ff1"
    assert old["summary"]["accepted"] == old["summary"]["semantic"]["admissible"] == 2
    new, current = rr.update(tmp_path / "old", expect=trusted, out=tmp_path / "migrated")
    assert rr.verify(tmp_path / "migrated", parent=tmp_path / "old", expect=current) == new
    assert rr.verify(tmp_path / "old", expect=trusted) == old
    assert rr.verify(tmp_path / "original", expect=pin) == first
    assert new["summary"]["accepted"] == new["summary"]["semantic"]["admissible"] == 1
    first, second = new["statements"]
    assert not first["admissible"] and first["issues"] == ["unspecified_contrast"] and not first["trace_sha256"]
    assert second["admissible"] and second["trace_sha256"]
