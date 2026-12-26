"""A proposed column is never a verdict. Exact matches, scope and field contracts remain mandatory."""

import copy
import json

import pytest

import biomount as bm
from biomount import report_review as rr
from biomount import review_tables


def save(path, value):
    path.write_bytes(value.encode())
    return path


def prepare(root, text, body, suffix=".csv"):
    paper = save(root / "draft.md", text)
    src = save(root / ("data" + suffix), body)
    preview = root / "prep"
    view, pin = rr.preview(paper, [src], out=preview)
    mapping = json.loads((preview / "mapping.json").read_bytes())
    return view["sources"]["s1"], pin, mapping


def load(root, pin, mapping):
    return rr.import_review(root / "prep", expect=pin, out=root / "review", mapping=mapping)


def approved(mapping):
    choice = mapping["sources"]["s1"]
    choice["confirmed"] = True
    return choice


def jats(headers, body, caption=""):
    return (
        "<article><body><table-wrap id='results'><caption>" + caption + "</caption><table>"
        "<thead><tr>"
        + "".join("<th>" + k + "</th>" for k in headers)
        + "</tr></thead><tbody>"
        + body
        + "</tbody></table></table-wrap></body></article>"
    )


def test_custom_grammar_counts_units_and_permitted_comparators(tmp_path):
    text = "id:a gene_count == 42 genes.\n\nid:a gene_count > 42.\n\nid:a gene_count == 42.25.\n\nid:a [unit=cells] gene_count == 42.\n\nid:b gene_count == 2.\n\nid:c gene_count == 0.\n\nid:d gene_count == 3.\n\nid:e gene_count == 1.\n\nid:f gene_count == 42.\n\nid:g gene_count == 4.\n\nid:h gene_count == 1."
    info, pin, m = prepare(
        tmp_path,
        text,
        "id,gene_count\na,42\nb,2.5\nc,−1\nd,3.000000000000000001\ne,NA\nf,9007199254740992\ng,4\ng,5\nh,1e-600\n",
    )
    assert info["status"] == "needs_confirmation"
    approved(m)
    result, ref = load(tmp_path, pin, m)
    claims = result["statements"]
    assert claims[0]["verification"] == "supported"
    assert [s["verification"] for s in claims[1:]] == [
        "inapplicable",
        "invalid_input",
        "inapplicable",
        "invalid_input",
        "invalid_input",
        "invalid_input",
        "missing_evidence",
        "invalid_input",
        "ambiguous",
        "invalid_input",
    ]
    assert claims[1]["next_action"] == "check_applicability" and "operator_not_allowed" in claims[1]["issues"]
    assert claims[7]["next_action"] == "withhold_missing_value"
    assert not any(c["trace_sha256"] or c["proposal"] for c in claims[1:])
    other, _ = rr.create(tmp_path / "draft.md", [tmp_path / "data.csv"], out=tmp_path / "plain")
    assert not any(c["trace_sha256"] for c in other["statements"])
    draft = bm.open_review(tmp_path / "review", expect=ref, allow_drafts=True)
    assert draft.review_report(text="id:a gene_count == 42.")["statements"][0]["verification"] == "supported"


def test_unit_and_type_declarations_follow_individual_measures(tmp_path):
    text = "id:d1 mass == 0.4 mg.\n\nid:d1 [unit=mg] gene_count == 125.\n\nid:d1 gene_count == 125 genes.\n\nid:d1 [unit=mg] mass == 0.4.\n\nid:d1 mass == 0.4 mL.\n\n| id | gene_count | mass |\n|---|---|---|\n| d1 | 125 | 0.4 |"
    _, pin, m = prepare(tmp_path, text, "id,gene_count,Mass [mg]\nd1,125,4E-01\n")
    spec = approved(m)
    spec["fields"]["mass"] = {"column": 3, "type": "number", "unit": "mg", "operators": ["=="]}
    result, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == [
        "supported",
        "inapplicable",
        "supported",
        "supported",
        "inapplicable",
        "supported",
    ]
    assert all(s["trace_sha256"] for s in result["statements"] if s["verification"] == "supported")


def test_mapped_agent_triages_keeps_raw_private_and_rejects_wrong_citations(tmp_path):
    text = "id:a gene_count == 33.\n\nid:b gene_count == 33.\n\nid:c gene_count == 33.\n\nid:d undeclared == 2.\n\nid:e gene_count == 33."
    _, pin, m = prepare(tmp_path, text, "id,gene_count\na,NA\nb,33\nc,24\nd,99\n")
    approved(m)
    result, key = load(tmp_path, pin, m)
    agent = bm.open_review(tmp_path / "review", expect=key)
    gaps = agent.find_evidence_gaps()
    assert gaps["statements"][0]["id"] == "S0003"
    assert [s["next_action"] for s in agent.review_report()["statements"]] == [
        "withhold_missing_value",
        "check_citation_gate",
        "review_contradiction",
        "inspect_source_table",
        "find_missing_evidence",
    ]
    summary = agent.verify_claim("S0003")
    assert "gene_count" not in json.dumps(summary) and "genes" not in json.dumps(summary)
    assert "origin" not in summary["statement"]["evidence"][0]["current"]
    shared = bm.open_review(tmp_path / "review", expect=key, share_excerpts=True)
    s = result["statements"][2]
    obs = result["checks"][2]["current"]
    answer = {
        "review_sha256": key,
        "span_sha256": s["span_sha256"],
        "verdict": "falsified",
        "citation": {"source_sha256": obs["source_sha256"], "line": obs["line"], "fields": ["wrong"]},
    }
    checked = shared.verify_claim("S0003", answer=answer)
    attached = checked["delivery"]["attachment"]
    assert set(checked["delivery"]["citation_issues"]) == {"missing_fields", "extra_fields"}
    assert attached["checks"][0]["origin"] == obs["origin"]
    assert attached["checks"][0]["origin"]["declaration"]["type"] == "count"


def test_identity_and_method_survive_selection_but_never_override_the_text(tmp_path):
    text = "gene:GX [contrast=T vs R] [method=DESeq2] log2FC > 0.\n\ngene:GX [contrast=R vs T] log2FC > 0.\n\ngene:GX [method=edgeR] log2FC > 0.\n\ngene:GX was upregulated."
    xml = jats(["Gene", "Log2FC (T/R)", "Adjusted P"], "<tr><td>GX</td><td>2</td><td>.001</td></tr>", "DESeq2 results")
    info, pin, m = prepare(tmp_path, text, xml, ".xml")
    option = info["tables"][0]["choices"][0]
    assert option["context_options"] == {"contrast": "T vs R", "method": "DESeq2"}
    choice = approved(m)
    choice["context"]["method"] = "edgeR"
    with pytest.raises(ValueError, match="study labels"):
        load(tmp_path, pin, m)
    choice["context"]["method"] = "DESeq2"
    result, ref = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == [
        "supported",
        "inapplicable",
        "inapplicable",
        "supported",
    ]
    assert result["checks"][0]["current"]["origin"]["context"] == option["context_options"]
    replacement = save(tmp_path / "changed.xml", xml.replace("DESeq2", "edgeR"))
    with pytest.raises(ValueError, match="schema changed"):
        rr.update(tmp_path / "review", [replacement], expect=ref, out=tmp_path / "moved")


def test_merged_group_cells_and_physical_row_addresses(tmp_path):
    xml = jats(
        ["Group", "Symbol", "log2FC", "P-value"],
        "<tr><td rowspan='2'>A vs B</td><td>GX</td><td>-1</td><td>.8</td></tr>"
        "<tr><td>GY</td><td>− 1.5</td><td>6.37×10<sup>−7</sup></td></tr>"
        "<tr><td>B vs A</td><td>GY</td><td>2</td><td>1.49E − 03</td></tr>",
    )
    text = "gene:GY pvalue < .05.\n\ngene:GY [contrast=B vs A] log2FC > 0."
    info, pin, m = prepare(tmp_path, text, xml, ".xml")
    spec = approved(m)
    assert info["tables"][0]["merged"] == [1]
    spec.update(scope={"contrast": 1}, where={"contrast": "A vs B"})
    result, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == ["supported", "inapplicable"]
    o = result["checks"][0]["current"]
    assert o["raw"] == "6.37E-7" and o["origin"]["raw"] == "6.37×10−7"
    assert o["origin"]["row"] == 2 and o["origin"]["column"] == 3 and o["origin"]["header_column"] == 4
    assert o["origin"]["key_column"] == 1
    assert o["origin"]["scope"]["contrast"]["row"] == 1


def test_non_unique_keys_and_inapplicable_context_are_not_counterevidence(tmp_path):
    text = "gene:GX [condition=x] pvalue < .01.\n\ngene:GX [condition=y] pvalue < .01.\n\ngene:GX [condition=z] pvalue < .01.\n\ngene:GX pvalue < .01."
    _, pin, m = prepare(tmp_path, text, "gene,condition,p_value\nGX,x,.001\nGX,x,.002\nGX,y,.2\n")
    spec = approved(m)
    spec["scope"] = {}
    with pytest.raises(ValueError, match="scope column"):
        load(tmp_path, pin, m)
    spec["scope"] = {"condition": 2}
    result, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == ["ambiguous", "falsified", "inapplicable", "ambiguous"]


def test_decimal_comma_is_explicit_and_ensembl_normalization_detects_collisions(tmp_path):
    ident = "ENSMUSG00000023034"
    text = ident + " log2FC > 4."
    info, pin, m = prepare(tmp_path, text, 'ENSEMBL,log2FC\nENSM USG 00000023034,"4,6237"\n')
    assert {"decimal_comma", "check_spacing"} <= set(info["reasons"])
    spec = approved(m)
    spec.update(decimal=",")
    spec["key"]["normalize"] = "ensembl_spacing"
    result, ref = load(tmp_path, pin, m)
    obs = result["checks"][0]["current"]
    assert obs["value"] == 4.6237 and obs["origin"]["key_raw"] == "ENSM USG 00000023034"
    assert obs["origin"]["raw"] == "4,6237"
    next_file = save(tmp_path / "next.csv", (tmp_path / "data.csv").read_text() + ident + ',"4,6237"\n')
    other, _ = rr.update(tmp_path / "review", [next_file], out=tmp_path / "next", expect=ref)
    assert other["statements"][0]["verification"] == "ambiguous"
    assert not other["statements"][0]["trace_sha256"]


def test_ambiguous_columns_require_explicit_choice_and_preserve_distinct_fields(tmp_path):
    info, pin, m = prepare(tmp_path, "gene:G1 padj < .05.", "Gene,p_value,padj,Adjusted p-value\nG1,.001,.002,.3\n")
    assert info["reasons"] == ["competing_columns"]
    spec = approved(m)
    spec["fields"]["padj"]["column"] = 4
    result, ref = load(tmp_path, pin, m)
    assert result["statements"][0]["verification"] == "falsified"
    assert result["checks"][0]["current"]["origin"]["header"] == ["Adjusted p-value"]
    assert rr.verify(tmp_path / "review", expect=ref) == result


def test_repeated_adjacent_blocks_cannot_borrow_numbers(tmp_path):
    info, pin, m = prepare(tmp_path, "gene:g1 pvalue < .05.", "Gene,pval,Gene,pval\ng1,.5,g2,.004\n")
    assert len(info["tables"][0]["choices"]) == 2
    approved(m)["fields"]["pvalue"]["column"] = 4
    with pytest.raises(ValueError, match="different comparison"):
        load(tmp_path, pin, m)


def test_sign_warning_changes_only_direction_words_not_numeric_comparisons(tmp_path):
    text = "gene:GX was upregulated.\n\ngene:GX was downregulated.\n\ngene:GX log2FC < 0.\n\ngene:GX was upregulated (log2FC < 0).\n\ngene:GX log2FC > 0."
    source = jats(
        ["Gene", "log2FC"],
        "<tr><td>GX</td><td>−1.3</td></tr>",
        "Negative effects denote upregulation in the study group",
    )
    info, pin, m = prepare(tmp_path, text, source, ".xml")
    assert info["status"] == "needs_confirmation" and "confirm_direction" in info["reasons"]
    spec = approved(m)
    with pytest.raises(ValueError, match="sign convention"):
        load(tmp_path, pin, m)
    spec.update(direction="negative_is_up")
    result, key = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == [
        "supported",
        "falsified",
        "supported",
        "supported",
        "falsified",
    ]
    assert [r["rule"]["op"] for r in result["checks"]] == ["<", ">", "<", "<", ">"]
    assert all(r["current"]["value"] == -1.3 for r in result["checks"])
    assert result["checks"][0]["current"]["origin"]["direction"] == "negative_is_up"
    selected = ["S0002", "S0005"]
    fixed, ref = rr.update(tmp_path / "review", out=tmp_path / "fixed", expect=key, apply=selected)
    assert all(s["verification"] == "supported" for s in fixed["statements"])
    assert rr.verify(tmp_path / "fixed", expect=ref, parent=tmp_path / "review") == fixed
    fresh = bm.open_review(tmp_path / "review", expect=key, allow_drafts=True)
    assert fresh.verify_claim(text="gene:GX was upregulated.")["statement"]["verification"] == "supported"


def test_split_superscript_and_underlined_identifier_but_not_footnote_digits(tmp_path):
    table = jats(
        ["Gene", "pval"],
        "<tr><td><underline>GX</underline></td><td>1.23 × 10<sup>−</sup><sup>38</sup></td></tr>"
        "<tr><td>GY</td><td>0.02<sup>1</sup></td></tr>"
        "<tr><td>GZ</td><td>&lt;0.01</td></tr>",
    )
    _, pin, _ = prepare(
        tmp_path, "gene:GX pvalue < .05.\n\ngene:GY pvalue < .05.\n\ngene:GZ pvalue < .05.", table, ".xml"
    )
    result, _ = load(tmp_path, pin, None)
    assert [c["verification"] for c in result["statements"]] == ["supported", "invalid_input", "invalid_input"]
    assert result["checks"][0]["current"]["value"] == 1.23e-38
    assert result["checks"][0]["current"]["origin"]["raw"] == "1.23 × 10−38"


@pytest.mark.parametrize(
    "name,field",
    [
        ("gene_count", {"column": 1}),
        ("gene_count", {"column": True}),
        ("gene_count", {"column": -1}),
        ("gene_count", {"unit": ""}),
        ("gene_count", {"type": "text"}),
        ("gene_count", {"operators": []}),
        ("gene_count", {"operators": ["==", "=="]}),
        ("gene_count", {"operators": ["between"]}),
        ("gene_count", {"operators": ["startswith"]}),
        ("gene_count", {"comment": "skip"}),
        ("new field", {}),
        ("condition", {}),
        ("pvalue", {}),
        ("log2fc", {}),
        ("a.*", {}),
        ("_link", {}),
    ],
)
def test_invalid_contracts_never_publish(tmp_path, name, field):
    _, pin, m = prepare(tmp_path, "id:x gene_count == 42.", "id,gene_count\nx,42\n")
    spec = approved(m)
    entry = spec["fields"].pop("gene_count")
    spec["fields"][name] = {**entry, **field}
    with pytest.raises(ValueError):
        load(tmp_path, pin, m)
    assert not (tmp_path / "review").exists()


@pytest.mark.parametrize(
    "xml",
    [
        "<article/>",
        "<article><table-wrap>",
        "<pmc-articleset><article/><article/></pmc-articleset>",
        "<!DOCTYPE article [<!ENTITY local 'x'>]><article>&local;</article>",
        "<?xml version='1.0' encoding='UTF-16'?><article/>",
        "<article>" + "<x>" * 100 + "</x>" * 100 + "</article>",
        "<article><table-wrap id='same'/><table-wrap id='same'/></article>",
    ],
)
def test_reject_unsupported_xml(xml):
    with pytest.raises(ValueError):
        list(review_tables.read("xml", xml.encode()))


@pytest.mark.parametrize(
    "body",
    [
        "<tr><td colspan='3'>GX</td></tr>",
        "<tr><td>GX</td></tr>",
        "<tr><td rowspan='99999'>GX</td><td>8</td></tr>",
    ],
)
def test_unreadable_table_has_explicit_reason_and_no_partial_rows(tmp_path, body):
    info, pin, m = prepare(tmp_path, "gene:GX log2FC < 0.", jats(["Gene", "log2FC"], body), ".xml")
    assert info["status"] == "unparsed" and info["tables"][0]["issue"]
    assert info["next_action"] == "supply_rectangular_table"
    with pytest.raises(ValueError):
        load(tmp_path, pin, m)


def test_edited_mapping_cannot_discard_context_or_relabel_a_p_value(tmp_path):
    _, pin, m = prepare(tmp_path, "gene:G1 pvalue < .05.", "gene,pvalue,padj\nG1,.005,.3\n")
    edit = copy.deepcopy(m)
    del edit["sources"]["s1"]["fields"]["padj"]
    with pytest.raises(ValueError, match="edited_mapping"):
        load(tmp_path, pin, edit)
    spec = approved(edit)
    spec["fields"]["pvalue"]["column"] = 3
    with pytest.raises(ValueError, match="recognized column role"):
        load(tmp_path, pin, edit)


def test_untrusted_cells_and_names_are_inert_in_both_pages(tmp_path):
    injected = "</script><script>throw Error(1)</script>"
    xml = jats(
        ["Gene", "P value"],
        "<tr><td>GX</td><td>0.01</td></tr>",
        "&lt;/script&gt;&lt;script&gt;throw Error(1)&lt;/script&gt;",
    )
    _, pin, m = prepare(tmp_path, "gene:GX pvalue < .05.", xml, ".xml")
    load(tmp_path, pin, m)
    for path in (tmp_path / "prep/preview.html", tmp_path / "review/review.html"):
        data = path.read_text(encoding="utf-8")
        assert injected not in data
        assert "default-src 'none'" in data and "script-src 'sha256-" in data


def test_different_units_under_identical_names_are_not_jointly_parsed(tmp_path):
    sources = [save(tmp_path / f"s{i}.csv", f"id,gene_count\na{i},3\n") for i in [1, 2]]
    f = save(tmp_path / "p.md", "id:a1 gene_count == 3.\n\nid:a2 gene_count == 3.")
    _, pin = rr.preview(f, sources, out=tmp_path / "prep")
    m = json.loads((tmp_path / "prep/mapping.json").read_bytes())
    for i, unit in enumerate(["genes", "cells"], 1):
        choice = m["sources"][f"s{i}"]
        choice.update(confirmed=True)
        choice["fields"]["gene_count"]["unit"] = unit
    with pytest.raises(ValueError, match="conflicting measure"):
        load(tmp_path, pin, m)


@pytest.mark.parametrize("role", ["contrast", "method", "timepoint", "condition", "adjustment", "unit", "species"])
@pytest.mark.parametrize("absent", ["", "NA", "n/a"])
def test_missing_mapped_coordinate_never_disappears_from_the_rule(tmp_path, role, absent):
    info, pin, m = prepare(tmp_path, "gene:GX log2FC > 0.", f"Gene,log2FC,{role}\nGX,4,{absent}\n")
    assert info["selection"]["scope"] == {role: 3}
    target, _ = load(tmp_path, pin, m)
    claim = target["statements"][0]
    assert claim["verification"] == "inapplicable" and not claim["trace_sha256"]
    assert "unverified_" + role in claim["issues"]


def test_custom_probability_percent_in_prose_and_conflicting_statistics(tmp_path):
    report = "id:a response_rate == 5%.\n\nid:a response_rate = 5.0%.\n\nid:a response_rate < 5%.\n\nid:a response_rate > 101%.\n\nid:a sample_count == 500%.\n\nid:b response_rate >= .1."
    _, pin, m = prepare(tmp_path, report, "id,response_rate,sample_count\na,.05,5\nb,1.2,3\n")
    spec = approved(m)
    spec["fields"]["response_rate"] = {
        "column": 2,
        "type": "probability",
        "unit": "1",
        "operators": ["==", "<", ">=", ">", "between"],
    }
    result, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == [
        "supported",
        "supported",
        "falsified",
        "invalid_input",
        "invalid_input",
        "invalid_input",
    ]
    assert result["checks"][0]["current"]["origin"]["raw"] == ".05"
    assert all(not s["trace_sha256"] for s in result["statements"][3:])


def test_declared_transposed_unit_cannot_contradict_first_cell(tmp_path):
    _, pin, m = prepare(tmp_path, "id:a mass == 3 mg.", "key,sample A\nmass [mL],3\n")
    spec = {
        "confirmed": True,
        "table": "data",
        "key": {"role": "id", "labels": {"2": "a"}},
        "scope": {},
        "fields": {"mass": {"row": 2, "label": "mass [mL]", "type": "number", "unit": "mg", "operators": ["=="]}},
    }
    m["sources"]["s1"] = spec
    with pytest.raises(ValueError, match="name or unit"):
        load(tmp_path, pin, m)


def test_no_rule_reads_one_exact_row_only_for_opted_in_manual_inspection(tmp_path):
    text = "id:a mystery == 99.\n\nid:b mystery == 99.\n\nid:c mystery == 99.\n\nid:d gene_count == 2."
    _, pin, m = prepare(tmp_path, text, "id,gene_count,note\na,74,PRIVATE_NOTE\nb,4,test\nb,5,test\nd,NA,Z\n")
    approved(m)
    result, key = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == ["unparsed"] * 3 + ["missing_evidence"]
    assert not any(s["proposal"] or s["trace_sha256"] or s["admissible"] for s in result["statements"])
    first, *others = result["checks"]
    assert not first["rule"] and not first["current"] and not first["confirmable"]
    assert all("inspection" not in row for row in others)
    hint = first["inspection"]
    assert hint["purpose"] == "inspection_only" and hint["line"] == 2
    assert hint["cells"][0]["raw"] == "74" and hint["cells"][0]["column"] == 2
    redacted = bm.open_review(tmp_path / "review", expect=key)
    assert "inspection" not in redacted.verify_claim("S0001")["statement"]["evidence"][0]
    assert redacted.review_report()["table_import"] == {
        "preview_sha256": pin,
        "mappings": 1,
        "confirmed": 1,
        "excluded_keys_by_slot": {},
    }
    shared = bm.open_review(tmp_path / "review", expect=key, share_excerpts=True, allow_drafts=True)
    for view in (shared.verify_claim("S0001"), shared.verify_claim(text="id:a other == 4.")):
        detail = view["statement"]["evidence"][0]
        assert detail["inspection"] == hint and "PRIVATE_NOTE" not in json.dumps(detail)
        assert view["statement"]["next_action"] == "inspect_source_table"


def test_wrong_scope_does_not_supply_an_inspection_row(tmp_path):
    text = "gene:GX [method=edgeR] mystery == 7.\n\ngene:GX mystery == 7.\n\ngene:GX [method=DESeq2] mystery == 7."
    _, pin, m = prepare(tmp_path, text, "Gene,method,log2FC\nGX,DESeq2,7\n")
    approved(m)
    result, _ = load(tmp_path, pin, m)
    assert ["inspection" in r for r in result["checks"]] == [False, False, True]


@pytest.mark.parametrize(
    "sep,encoded", [(",", "12,345"), ("space", "12 345"), ("space", "12 345"), ("space", "12 345")]
)
def test_thousands_separators_require_a_confirmed_count(tmp_path, sep, encoded):
    _, pin, m = prepare(
        tmp_path,
        "id:a gene_count == 12345.\n\nid:b gene_count == 12345.",
        f"id\tNumber of genes\na\t{encoded}\nb\t1{encoded[2]}23{encoded[2]}45\n",
        ".tsv",
    )
    spec = approved(m)
    spec["fields"]["gene_count"]["grouping"] = sep
    if sep == ",":
        spec["decimal"] = ","
        with pytest.raises(ValueError, match="digit grouping"):
            load(tmp_path, pin, m)
        del spec["decimal"]
    result, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == ["supported", "invalid_input"]
    obs = result["checks"][0]["current"]
    assert obs["origin"]["raw"] == encoded and obs["raw"] == "12345"


def test_new_inconsistent_direction_holds_existing_citations_and_preserves_literal_sign(tmp_path):
    report = save(tmp_path / "paper.md", "gene:GX was upregulated.\n\ngene:GX log2FC > 0.")
    table = save(tmp_path / "study.tsv", "Gene\tlog2FC\tRegulation\nGX\t1.5\tUp\n")
    original, pin = rr.create(report, [table], out=tmp_path / "first", auto_map=True)
    assert original["summary"]["verification"] == {"supported": 2}
    confirmed, k = rr.update(tmp_path / "first", expect=pin, out=tmp_path / "confirmed", confirm_all=True)
    assert all(c["admissible"] for c in confirmed["statements"])
    save(table, "Gene\tlog2FC\tRegulation\nGX\t1.5\tDown\n")
    changed, k2 = rr.update(tmp_path / "confirmed", [table], expect=k, out=tmp_path / "changed")
    word, number = changed["statements"]
    assert word["event"] == "lost_coverage" and not word["admissible"] and not word["trace_sha256"]
    assert word["next_action"] == "check_applicability" and "direction_label_mismatch" in word["issues"]
    assert number["verification"] == "supported" and number["admissible"]
    agent = bm.open_review(tmp_path / "changed", expect=k2)
    assert agent.monitor_study()["statements"][0]["id"] == word["id"]
    assert not agent.accept_evidence(word["id"], k2, word["span_sha256"])["accepted"]
    assert agent.accept_evidence(number["id"], k2, number["span_sha256"])["accepted"]
    with pytest.raises(ValueError, match="confirm"):
        rr.create(report, [table], out=tmp_path / "unsafe", auto_map=True)


@pytest.mark.parametrize("label", ["", "?", "UNCHANGED", "1"])
def test_unrecognized_row_direction_requires_reading_the_table(tmp_path, label):
    info, pin, m = prepare(tmp_path, "gene:GX was downregulated.", f"Gene,log2FC,Direction\nGX,-2,{label}\n")
    assert info["status"] == "needs_confirmation"
    choice = approved(m)
    choice["direction"] = "positive_is_up"
    view, _ = load(tmp_path, pin, m)
    assert "unreadable_direction_label" in view["statements"][0]["issues"]
    assert not view["statements"][0]["trace_sha256"]


@pytest.mark.parametrize(
    "heading,role,unit",
    [
        ("#Genes", "gene_count", "genes"),
        ("Heritable genes", "heritable_gene_count", "genes"),
        ("Gene number", "gene_count", "genes"),
        ("Chromosome length (bp)", "length_bp", "bp"),
        ("Sequence length [bp]", "length_bp", "bp"),
    ],
)
def test_key_and_integer_hints_are_never_silent(tmp_path, heading, role, unit):
    info, pin, m = prepare(
        tmp_path,
        f"id:3 {role} == 7000.\n\nid:2 {role} == 140.",
        f"Chromosome ID\t{heading}\n1\t45\n2\t100\n3\t7,000\n",
        ".tsv",
    )
    assert {"confirm_identifier", "declare_measure", "check_grouping"} <= set(info["reasons"])
    assert info["status"] == "needs_confirmation"
    with pytest.raises(ValueError, match="confirmation"):
        load(tmp_path, pin, m)
    spec = approved(m)
    assert spec["key"] == {"role": "id", "column": 1}
    assert spec["fields"][role] == {"column": 2, "type": "count", "unit": unit, "operators": ["=="], "grouping": ","}
    view, k = load(tmp_path, pin, m)
    assert [s["verification"] for s in view["statements"]] == ["supported", "falsified"]
    assert rr.verify(tmp_path / "review", expect=k) == view


@pytest.mark.parametrize("bad", ["1,00", "2 000", "1.000", "-231", "1,23,456"])
def test_grouping_is_a_whole_column_proposal(tmp_path, bad):
    _, pin, m = prepare(
        tmp_path, "id:a gene_count == 2000.", "id\tgene_count\na\t2,000\nb\t10\nc\t10\nd\t10\ne\t" + bad + "\n", ".tsv"
    )
    assert "grouping" not in approved(m)["fields"]["gene_count"]
    assert load(tmp_path, pin, m)[0]["statements"][0]["verification"] == "invalid_input"


def test_explicit_confirmation_can_distinguish_gene_counts_from_gene_names(tmp_path):
    info, pin, m = prepare(
        tmp_path, "id:a region_gene_count == 8.\n\nid:b region_gene_count == 4.", "Chr,Genes\na,8\nb,X\n"
    )
    assert "choose_measure" in info["reasons"]
    spec = approved(m)
    field = {"column": 2, "type": "count", "unit": "genes", "operators": ["=="]}
    for name, other in [
        ("region_gene_count", {"unit": "reads"}),
        ("region_gene_count", {"type": "number"}),
        ("sample_count", {}),
    ]:
        spec["fields"] = {name: dict(field, **other)}
        with pytest.raises(ValueError, match="column role"):
            load(tmp_path, pin, m)
    spec["fields"] = {"region_gene_count": field}
    result, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in result["statements"]] == ["supported", "invalid_input"]
    assert result["checks"][0]["current"]["origin"]["header"] == ["Genes"]


@pytest.mark.parametrize("heading", ["#Genes", "Genes"])
def test_gene_identifier_column_still_matches_in_expression_table(tmp_path, heading):
    info, pin, m = prepare(tmp_path, "gene:GX log2FC > 0.", f"id,{heading},log2FC\na,GX,1\n")
    assert info["selection"]["key"] == {"role": "gene", "column": 2}
    assert list(info["selection"]["fields"]) == ["log2FoldChange"]
    assert load(tmp_path, pin, m)[0]["statements"][0]["verification"] == "supported"


@pytest.mark.parametrize(
    "header", ["gene_count (per sample)", "Length", "Size (bp)", "Length (Mb)", "Conserved genes"]
)
def test_unknown_count_or_unit_is_not_guessed(tmp_path, header):
    info, _, _ = prepare(tmp_path, "id:a length_bp == 2.", f"Chr,{header}\na,2\nb,GX\n")
    assert not info["selection"]["fields"] and "choose_measure" in info["reasons"]


@pytest.mark.parametrize("period,other", [("Year 1", "Year 2"), ("Day 1", "Day 2"), ("T1", "T2"), ("12 h", "24 h")])
def test_wide_timepoints_cannot_be_crossed(tmp_path, period, other):
    report = (
        f"gene:GX [timepoint={period}] padj < 0.05.\n\ngene:GX [timepoint={other}] log2FC > 0.\n\ngene:GX log2FC < 0."
    )
    info, pin, m = prepare(
        tmp_path, report, f"Gene,log2FC ({period}),log2FC ({other}),padj ({period}),padj ({other})\nGX,1,-1,.01,.8\n"
    )
    assert "confirm_comparison" in info["reasons"]
    options = info["tables"][0]["choices"]
    assert [o["context_options"]["timepoint"] for o in options] == [period, other]
    spec = approved(m)
    assert spec["context"] == {"timepoint": period}
    spec["fields"]["padj"]["column"] = 5
    with pytest.raises(ValueError, match="comparison block"):
        load(tmp_path, pin, m)
    spec["fields"]["padj"]["column"] = 4
    spec["context"]["timepoint"] = other
    with pytest.raises(ValueError, match="study labels"):
        load(tmp_path, pin, m)
    spec["context"]["timepoint"] = period
    r, _ = load(tmp_path, pin, m)
    assert [s["verification"] for s in r["statements"]] == ["supported", "inapplicable", "falsified"]
    assert r["checks"][0]["current"]["origin"]["context"] == spec["context"]


@pytest.mark.parametrize("name", ["BH-FDR", "FDR (False Discovery Rate)", "False discovery rate"])
def test_explicit_fdr_spelling_does_not_activate_raw_p_or_q(tmp_path, name):
    text = "id:C FDR == .05.\n\nid:C pvalue == .05.\n\nid:C q_value == .05."
    info, pin, m = prepare(tmp_path, text, f"Candidate,{name}\nC,.05\n")
    assert "confirm_identifier" in info["reasons"]
    assert list(approved(m)["fields"]) == ["FDR"]
    view, _ = load(tmp_path, pin, m)
    assert view["statements"][0]["verification"] == "supported"
    assert all(not c["trace_sha256"] for c in view["statements"][1:])
    assert view["checks"][0]["current"]["origin"]["header"] == [name]


def test_required_header_label_is_not_a_default_when_a_report_drops_its_condition(tmp_path):
    data = "Gene,log2FC (T2 vs. T1),log2FC (T5 vs. T2)\nGX,2,-1\n"
    text = (
        "gene:GX [condition=T2vsT1] log2FC > 0.\n\ngene:GX [condition=T5vsT2] log2FC < 0.\n\n"
        "gene:GX log2FC < 0.\n\ngene:GX [condition=T2vsT1] [contrast=T1 vs T2] log2FC > 0."
    )
    view, pin, m = prepare(tmp_path, text, data)
    options = view["tables"][0]["choices"]
    assert [c["condition_labels"] for c in options] == [["T2vsT1"], ["T5vsT2"]]
    assert "required_condition" not in view["selection"]
    spec = approved(m)
    for label in (None, False, [], "T1vsT2", "T5vsT2", "T2", "t2vst1", "  T2vsT1"):
        spec["required_condition"] = label
        with pytest.raises(ValueError, match="condition label"):
            load(tmp_path, pin, m)
    spec["required_condition"] = "T2vsT1"
    contrast = spec.pop("context")
    with pytest.raises(ValueError, match="condition label"):
        load(tmp_path, pin, m)
    spec["context"] = contrast
    first, k = load(tmp_path, pin, m)
    assert first["statements"][0]["verification"] == "supported"
    for s in first["statements"][1:]:
        assert s["state"] == "undetermined" and not s["trace_sha256"]
    cell = first["checks"][0]["current"]
    assert cell["identity"]["condition"] == cell["origin"]["required_condition"] == "T2vsT1"
    assert cell["identity"]["contrast"] == "T2 vs T1"
    m["additional"] = [
        {"source": "s1", "mapping": dict(options[1]["mapping"], confirmed=True, required_condition="T5vsT2")}
    ]
    both, p = rr.import_review(tmp_path / "prep", expect=pin, mapping=m, out=tmp_path / "both")
    assert rr.verify(tmp_path / "both", expect=p) == both
    assert [s["state"] for s in both["statements"]] == ["supported", "supported", "undetermined", "undetermined"]
    draft = bm.open_review(tmp_path / "review", expect=k, allow_drafts=True)
    assert not draft.review_report(text="gene:GX log2FC > 0.")["statements"][0]["trace_sha256"]


def test_conflicting_short_condition_is_never_proposed_or_accepted(tmp_path):
    xml = """<article><table-wrap id="t"><table><thead><tr><th rowspan="2">Gene</th><th>Heat Stress</th><th>Heat Recovery</th></tr>
    <tr><th>log2FC</th><th>log2FC</th></tr></thead><tbody><tr><td>GX</td><td>1</td><td>-1</td></tr></tbody></table></table-wrap></article>"""
    info, pin, m = prepare(tmp_path, "gene:GX [condition=heat] log2FC > 0.", xml, ".xml")
    assert not any(c.get("condition_labels") for c in info["tables"][0]["choices"])
    approved(m)["required_condition"] = "heat"
    with pytest.raises(ValueError, match="condition label"):
        load(tmp_path, pin, m)


def test_short_condition_cannot_shadow_a_row_coordinate_or_an_unrelated_column(tmp_path):
    _, pin, m = prepare(
        tmp_path, "gene:GX [condition=comparison1] log2FC > 0.", "Gene,log2FC1,padj,condition\nGX,1,.02,other\n"
    )
    approved(m)["required_condition"] = "comparison1"
    with pytest.raises(ValueError, match="condition label"):
        load(tmp_path, pin, m)


@pytest.mark.parametrize(
    "heading",
    [
        "Up/Downregulation",
        "Up or Down Regulation",
        "UP-regulated/DOWN-regulated",
        "Down / up",
        "Regulation (Up/Down)",
        "上调／下调",
    ],
)
def test_direction_heading_variants_never_override_a_conflicting_label(tmp_path, heading):
    info, pin, mapping = prepare(
        tmp_path,
        "gene:GX was upregulated.\n\ngene:GX log2FC > 0.",
        f"Gene,log2FC,{heading}\nGX,2,Down\n",
    )
    assert "confirm_direction" in info["reasons"] and info["status"] == "needs_confirmation"
    assert info["tables"][0]["direction_counts"] == {"negative_is_up": 1}
    spec = approved(mapping)
    with pytest.raises(ValueError, match="sign convention"):
        load(tmp_path, pin, mapping)
    spec["direction"] = "positive_is_up"
    view, _ = load(tmp_path, pin, mapping)
    word, numeric = view["statements"]
    assert not word["trace_sha256"] and "direction_label_mismatch" in word["issues"]
    assert numeric["verification"] == "supported" and numeric["trace_sha256"]
    assert view["checks"][0]["current"]["origin"]["direction_label"] == {
        "row": 2,
        "column": 3,
        "raw": "Down",
        "consistent_with": "negative_is_up",
    }


def test_direction_column_cannot_be_confused_with_a_different_subject(tmp_path):
    data = "Gene,log2FC,Up/Downregulation of a different gene\nGX,2,Down\n"
    info, pin, selection = prepare(tmp_path, "gene:GX was upregulated.", data)
    assert "direction_columns" not in info["tables"][0]
    view, _ = load(tmp_path, pin, selection)
    assert "direction_label" not in view["checks"][0]["current"]["origin"]


def test_sign_warning_from_earlier_table_requires_explicit_selection(tmp_path):
    report = save(tmp_path / "paper.md", "gene:GX was upregulated.\n\ngene:GX log2FC > 0.")
    old = save(tmp_path / "earlier.csv", "Gene,log2FC,Direction\nGX,2,Down\n")
    src = save(tmp_path / "current.csv", "Gene,log2FC,Direction\nGX,1,Up\n")
    prep = tmp_path / "prep"
    preview, pin = rr.preview(report, [src], baseline=[old], out=prep)
    table = preview["sources"]["s1"]["tables"][0]
    assert table["earlier"]["direction_counts"] == {"negative_is_up": 1}
    assert table["earlier"]["direction_warning"] and not table["direction_warning"]
    assert "confirm_direction" in preview["sources"]["s1"]["reasons"]
    with pytest.raises(ValueError, match="confirm"):
        rr.create(report, [src], baseline=[old], auto_map=True, out=tmp_path / "automatic")
    mapping = json.loads((prep / "mapping.json").read_bytes())
    spec = approved(mapping)
    with pytest.raises(ValueError, match="sign convention"):
        load(tmp_path, pin, mapping)
    spec["direction"] = "positive_is_up"
    result, k = load(tmp_path, pin, mapping)
    assert result["checks"][0]["baseline"]["issue"] == "direction_label_mismatch"
    assert result["checks"][0]["current"]["state"] == "supported"
    assert result["checks"][1]["baseline"]["state"] == "supported"
    assert rr.verify(tmp_path / "review", expect=k) == result


def test_warning_in_a_different_baseline_table_of_the_same_notice(tmp_path):
    article = jats(["Gene", "Log2FC", "Direction"], "<tr><td>GX</td><td>2</td><td>Up</td></tr>", "One comparison")
    block = article[article.index("<table-wrap") : article.index("</body>")]
    article = article.replace(
        "<body>", "<front><article-meta><article-id pub-id-type='pmid'>123</article-id></article-meta></front><body>"
    )
    article = article.replace("</body>", block.replace("'results'", "'prior'").replace(">Up<", ">Down<") + "</body>")
    src = save(tmp_path / "notice.xml", article)
    report = save(tmp_path / "paper.md", "gene:GX was upregulated.")
    prep = tmp_path / "prep"
    preview, pin = rr.preview(report, [src], baseline=[src], out=prep)
    table = preview["sources"]["s1"]["tables"][0]
    assert table["baseline_choices"][0]["direction_warning"] and not table["earlier"]["direction_warning"]
    mapping = json.loads((prep / "mapping.json").read_bytes())
    spec = approved(mapping)
    spec["baseline_table"] = "prior"
    with pytest.raises(ValueError, match="sign convention"):
        load(tmp_path, pin, mapping)
    spec["direction"] = "numeric_only"
    result, k = load(tmp_path, pin, mapping)
    assert result["checks"][0]["baseline"]["issue"] == "undeclared_polarity"
    assert result["checks"][0]["current"]["issue"] == "undeclared_polarity"
    assert rr.verify(tmp_path / "review", expect=k) == result


def test_preview_finds_requested_rows_outside_first_screen_without_scoring_values(tmp_path):
    rows = [f"K{i},{1 if i % 2 == 0 else -1}" for i in range(1, 21)]
    data = "Gene,log2FC\n" + "\n".join(rows) + "\n"
    text = "\n\n".join(f"gene:K{i} log2FC > 0." for i in (17, 9, 2, 5, 11, 6, 15))
    info, pin, m = prepare(tmp_path, text, data)
    table = info["tables"][0]
    assert [r["row"] for r in table["samples"]] == [2, 3, 4, 5]
    matches = table["matches"]
    assert [r["row"] for r in matches] == [6, 7, 10, 12]
    assert all(r["key_columns"] == [1] for r in matches)
    assert [r["cells"][0] for r in matches] == ["K5", "K6", "K9", "K11"]
    other = tmp_path / "other"
    other.mkdir()
    reversed_info, _, _ = prepare(other, text.replace("> 0", "< 0"), data)
    assert reversed_info["tables"][0]["matches"] == matches
    assert rr.verify_preview(tmp_path / "prep", expect=pin)["sources"]["s1"] == info
    view, _ = load(tmp_path, pin, m)
    assert len(view["statements"]) == 7


def test_flat_table_caption_offers_an_ordered_comparison_and_method_before_import(tmp_path):
    text = "gene:GX [contrast=T vs R] [method=DESeq2] log2FC > 0.\n\ngene:GX [contrast=R vs T] [method=DESeq2] log2FC > 0.\n\ngene:GX [contrast=T vs R] [method=edgeR] log2FC > 0."
    xml = jats(["Gene", "log2FC"], "<tr><td>GX</td><td>2</td></tr>", "DESeq2 estimates (T vs. R)")
    info, pin, m = prepare(tmp_path, text, xml, ".xml")
    assert info["status"] == "needs_confirmation"
    assert {"confirm_comparison", "confirm_method"} <= set(info["reasons"])
    assert m["sources"]["s1"]["context"] == {"contrast": "T vs R", "method": "DESeq2"}
    with pytest.raises(ValueError, match="confirmation"):
        load(tmp_path, pin, m)
    approved(m)
    view, _ = load(tmp_path, pin, m)
    yes, reverse, method = view["statements"]
    assert yes["verification"] == "supported" and yes["trace_sha256"]
    assert all(s["verification"] == "inapplicable" and not s["trace_sha256"] for s in (reverse, method))
    assert view["checks"][0]["current"]["origin"]["context"] == {"contrast": "T vs R", "method": "DESeq2"}


def test_source_method_column_has_priority_over_mentions_in_the_caption(tmp_path):
    xml = jats(["Gene", "Method", "log2FC"], "<tr><td>GX</td><td>edgeR</td><td>2</td></tr>", "Compared with DESeq2")
    info, pin, m = prepare(tmp_path, "gene:GX [method=DESeq2] log2FC > 0.", xml, ".xml")
    assert "context" not in m["sources"]["s1"] and "confirm_method" not in info["reasons"]
    view, _ = load(tmp_path, pin, m)
    assert view["statements"][0]["verification"] == "inapplicable" and not view["statements"][0]["trace_sha256"]


def test_no_guess_between_caption_methods(tmp_path):
    xml = jats(["Gene", "log2FC"], "<tr><td>GX</td><td>2</td></tr>", "DESeq2 and edgeR")
    info, pin, m = prepare(tmp_path, "gene:GX [method=DESeq2] log2FC > 0.", xml, ".xml")
    assert "context" not in m["sources"]["s1"] and "method" not in info["tables"][0]["choices"][0]["context_options"]
    view, _ = load(tmp_path, pin, m)
    assert view["statements"][0]["verification"] == "inapplicable" and not view["statements"][0]["trace_sha256"]
