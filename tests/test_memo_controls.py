"""Offline controls for exact ledger labels and the separate prose guard."""

import json
from unittest.mock import Mock

import pytest

from biomount import claim_fields, claims, report, report_memo, rna_tools, row_evidence


def _binding(**extra):
    return {"claim_id": "review", "predicate": {
        "field": "gene.symbol", "record": "gene/APP/record.json", **extra}}


def _check(note, binding=None, aliases=None):
    report_memo.check(note, [binding or _binding()], aliases or [], report.FIELD_LABELS, report.Refusal)


def test_neutral_notes_and_numeric_names_are_allowed():
    for note in ("Figure 1. APP is one of the examples in Table 2.",
                 "APP, CDK4, ACAD9, BRCA1 and CYP2D6 are mentioned in Fig. 12B.",
                 "APP was not examined in CD8+ T cells.", "图1 提及 APP，后续需要独立核查。",
                 "We had a workshop in 2016.", "The approach was benign."):
        _check(note)


def test_bound_decisions_and_handwritten_scores_fail_closed():
    for note in ("APP was unsupported.", "APP was not detected.", "A\u0301PP is be**nign**.",
                 "AP\r\nP is benign.", "APP be\nnign", "A P P is B.", "A P P 为 良 性。",
                 "APP 下調", "APP 未獲證實。", "APP ↘", "APP = LP", "APP clnsig: B",
                 "APP ★★★", "APP had four submissions.", "APP review stars: two", "APP 由四星調整",
                 "APP 星級為四", "APP status: Ⅳ", "APP STAR4", "APP SCORE2", "APP AF4",
                 "APP log₂FC4", "APP ０.８", "APP ৪", "APP 1⁄2", "APP Figure 1.2",
                 "q ≤ 0.05", "P=1e-5", "adjusted p_value = 0.34"):
        with pytest.raises(report.Refusal, match="contradiction_in_narrative"):
            _check(note)
    with pytest.raises(report.Refusal, match="control_character"):
        _check("A\ud800PP")


def test_frozen_aliases_are_scoped_to_the_selected_records():
    def snapshot(gene, alias):
        record = {"gene": {"symbol": gene, "aliases": [alias], "prev_symbol": ["OLD-1"],
                           "hgnc_id": "HGNC:620", "ensembl_gene_id": "ENSG123"}}
        return Mock(read=Mock(return_value=(None, json.dumps(record).encode())))

    snaps = {"baseline": snapshot("APP", "AD1"), "current": snapshot("APP", "ABPP")}
    aliases = report_memo.symbols(snaps, [_binding(), _binding()])
    assert aliases == ["ABPP", "AD1", "APP", "ENSG123", "HGNC:620", "OLD-1"]
    for side in snaps.values():
        side.read.assert_called_once_with("gene/APP/record.json")
    for name in ("AD1", "ABPP", "old‑1", "HGNC 620", "ENSG123.4"):
        with pytest.raises(report.Refusal, match="contradiction_in_narrative"):
            _check(name + " is benign.", aliases=aliases)
    _check("CDK4 is benign.", aliases=aliases)
    _check("OLD-10 was benign.", aliases=aliases)


def test_vep_only_records_and_non_latin_row_labels():
    term = _binding(field="vep.consequence", record="variant/GRCh38/21-25891784-C-T/annotation.json")
    record = {"results": [{"transcripts": [{"gene_symbol": "APP"}]}]}
    snap = Mock(read=Mock(return_value=(None, json.dumps(record).encode())))
    assert report_memo.symbols({"current": snap}, [term]) == ["APP"]
    row = _binding(field="spatial.regional_expression", record="spatial/study/record.json",
                   row={"region_id": "右侧", "feature_id": "S1"}, predicate={"column": "gene_umi"})
    for note in ("右侧增加。", "S1 下降。", "gene_umi = 15"):
        with pytest.raises(report.Refusal, match="contradiction_in_narrative"):
            _check(note, row)


def _selectors():
    variant = "variant/GRCh38/21-25891784-C-T/annotation.json"
    for field in sorted(set(claims.VALID) | claim_fields.DIRECT | claim_fields.FREQUENCY_FIELDS):
        term = {"field": field, "record": variant, "op": "==", "value": 0}
        if field.startswith("clinvar."):
            term.update(variation_id=18088, value="P" if field == claims.CLASS else 2)
        elif field in claim_fields.TX:
            term.update(transcript="ENST00000346798", value="test")
        elif field in claim_fields.FREQUENCY_FIELDS | {claims.AF}:
            term.update(stratum="exome")
        elif field in claims.RNA_COLUMNS:
            term.update(record="transcriptome/test/record.json", feature_id="CDK4",
                        cell_type="CD8+ T cells", engine="permutation")
        elif field == claim_fields.RETRACTION:
            term.update(record="paper/1671712/record.json", pmid="1671712", value=False)
        elif field in claim_fields.CONSTRAINT | {"gene.symbol"}:
            term.update(record="gene/BRCA1-AS1/record.json", value="BRCA1-AS1" if field == "gene.symbol" else 0)
        elif field in claim_fields.DIRECT:
            term.update(value="test")
        yield term
    numeric = rna_tools.NUMBER | rna_tools.INTEGER | row_evidence.SPATIAL_INT | row_evidence.SPATIAL_FLOAT
    for field, (_, columns, keys) in claim_fields.TABLES.items():
        record = ("transcriptome" if field.startswith("rna.") else "spatial") + "/test/record.json"
        for column in sorted(set(columns) - set(keys)):
            yield {"field": field, "record": record, "row": {key: "test" for key in keys},
                   "predicate": {"column": column, "op": "eq", "value": 0 if column in numeric else "test"}}


def test_every_registered_field_accepts_its_exact_label_only():
    terms = list(_selectors())
    assert set(report.FIELD_LABELS) == {t["field"] for t in terms} | {"criterion.PP3", "criterion.PS4"}
    for term in terms:
        claim_fields.validate(term)
        field = term["field"]
        label = report._field_label(term)
        if field in claim_fields.TABLES:
            assert label.endswith(" " + term["predicate"]["column"])
        if field in claim_fields.TX:
            assert label.endswith(" for " + term["transcript"])
        if "stratum" in term:
            assert label.startswith(term["stratum"] + " ")
        rules = {"test": {"all": [term]}}
        subject = "BRCA1-AS1" if term["record"].startswith("gene/") else "{{bio:test#1:entity}}"
        template = "Figure 1. " + subject + " " + label + " {{bio:test#1:" + field + ":current}}."
        assert report._anchored_slots(template, rules, "GRCh38")[1]
        for fake in (label + " 4", "unsupported label"):
            with pytest.raises(report.Refusal):
                report._anchored_slots(template.replace(label, fake), rules, "GRCh38")


def test_controlled_rounding_preserves_the_displayed_direction():
    text = "{{bio:test#1:entity}} LOEUF {{bio:test#1:constraint.LOEUF:baseline|f2}} → "
    text += "{{bio:test#1:constraint.LOEUF:current}}."
    rule = {"field": "constraint.LOEUF", "record": "gene/CDK4/record.json", "op": "<", "value": 1}
    tokens, prose = report._anchored_slots(text, {"test": {"all": [rule]}}, "GRCh38")

    def show(old, new):
        term = dict(rule, baseline={"actual": old, "pass": True}, current={"actual": new, "pass": True})
        bindings = [{"rendered": "CDK4"}]
        for token in tokens[1:]:
            side, fmt = token["part"], token["fmt"]
            bindings.append({"rendered": report._value(term, side, fmt, token.start()), "side": side,
                             "format": fmt or "raw", "actual": term[side]["actual"], "offset": token.start()})
        return report._render_text(text, bindings, prose)

    assert show(.101, .12) == "CDK4 LOEUF 0.10 → 0.12."
    for new in (.104, .103, .10):
        with pytest.raises(report.Refusal, match="rounding_changes_direction"):
            show(.104, new)


@pytest.mark.parametrize("symbol", ["C11orf16", "HSPB2-C11orf52", "C4B_2", "APOBEC3A_B", "HOXA@", "PCDHA@"])
def test_project_path_dsl_and_exact_hgnc_display_agree(symbol):
    from biomount import claim_dsl, claims, projects

    project = projects.Project.parse({"format": projects.PROJECT_FORMAT, "name": "test",
                                      "assembly": "GRCh38", "genes": [symbol]})
    graph = claim_dsl.compile_rules(f'claim test: gene.symbol(gene="{symbol}") == "{symbol}".')
    term, = claims.predicates(graph)["test"]
    assert term["record"] == f"gene/{project.genes[0]}/record.json"
    assert term["value"] == symbol
    rules = {"test": {"all": [term]}}
    sentence = " gene symbol {{bio:test#1:gene.symbol:current}}."
    assert report._anchored_slots(symbol + sentence, rules, "GRCh38")[1]
    for other in ("HOXB@", "TP53", "C11orf17", "@entity", "C4B_3"):
        with pytest.raises(report.Refusal):
            report._anchored_slots(other + sentence, rules, "GRCh38")
    binding = {"predicate": term, "claim_id": "test"}
    _check(f"Figure 1 mentions {symbol}.", binding, [symbol])
    with pytest.raises(report.Refusal, match="contradiction_in_narrative"):
        _check(f"{symbol} was benign.", binding, [symbol])


@pytest.mark.parametrize("bad", ["A@B", "HOXA@@", "@entity", "../APP", "A/B", "NUL", "CON.1", "ß"])
def test_symbol_extensions_do_not_permit_arbitrary_paths_or_spoofed_markers(bad):
    from biomount import claim_dsl
    with pytest.raises(ValueError):
        claim_dsl.compile_rules(f'claim test: gene.symbol(gene="{bad}") == "APP".')
