"""Small local OOXML fixtures exercise the same stdlib reader as the packaged CLI."""

import io
import json
import zipfile

import pytest

import biomount as bm
from biomount import report_review as review
from biomount import review_tables, review_workbook

ROWS = """
<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="inlineStr"><is><t>log2FC</t></is></c></row>
<row r="2"><c r="A2" t="s"><v>1</v></c><c r="B2"><v>-1.75</v></c></row>
"""
SHEET = """<worksheet xmlns="urn:sheet"><sheetData>{}</sheetData>{}</worksheet>"""


def archive(rows=ROWS, *, tail="", xml=None, target="worksheets/sheet1.xml", mode="Internal", extra=None):
    parts = {
        "xl/workbook.xml": """<workbook xmlns:r="urn:relationship"><sheets>
        <sheet name="Results" r:id="r1"/><sheet name="Internal" state="veryHidden" r:id="r2"/>
        </sheets></workbook>""",
        "xl/_rels/workbook.xml.rels": f"""<Relationships>
        <Relationship Type="urn:sheet/worksheet" TargetMode="{mode}" Id="r1" Target="{target}"/>
        </Relationships>""",
        "xl/worksheets/sheet1.xml": SHEET.format(rows, tail) if xml is None else xml,
        "xl/sharedStrings.xml": """<sst><si><t>Gene</t></si><si><r><t>G</t></r><r><t>X</t></r></si></sst>""",
        "xl/styles.xml": """<styleSheet><cellXfs>
        <xf numFmtId="0"/><xf numFmtId="164"/><xf numFmtId="10"/></cellXfs></styleSheet>""",
    }
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", compression=zipfile.ZIP_DEFLATED) as book:
        for name, text in {**parts, **(extra or {})}.items():
            book.writestr(name, text)
    return data.getvalue()


def prepare(root, raw, text="gene:GX log2FC < 0."):
    report = root / "paper.md"
    report.write_text(text, encoding="utf-8")
    data = root / "data.xlsx"
    data.write_bytes(raw)
    view, pin = review.preview(report, [data], out=root / "prep")
    return view["sources"]["s1"], pin, json.loads((root / "prep" / "mapping.json").read_bytes())


def test_local_sheet_raw_cells_and_recheck(tmp_path):
    info, pin, _ = prepare(tmp_path, archive(target="/xl/worksheets/sheet1.xml"))
    assert info["status"] == "ready"
    assert info["tables"][1]["issue"] == "hidden_worksheet"
    result, key = review.import_review(tmp_path / "prep", expect=pin, out=tmp_path / "first")
    assert result["summary"]["verification"] == {"supported": 1}
    obs = result["checks"][0]["current"]
    orig = obs["origin"]
    assert (orig["table"], orig["cell"], orig["key_cell"], orig["key_raw"]) == ("Results", "B2", "A2", "GX")
    assert orig["header_rows"] == [1] and orig["raw"] == "-1.75"
    assert obs["line"] == 2 and obs["value"] == -1.75
    assert review.verify(tmp_path / "first", expect=key) == result
    moved = ROWS.replace('"2"', '"42"').replace("A2", "A42").replace("B2", "B42").replace("-1.75", "2")
    update = tmp_path / "update.xlsx"
    update.write_bytes(archive(moved))
    changed, ref = review.update(tmp_path / "first", [update], expect=key, out=tmp_path / "after")
    assert changed["checks"][0]["current"]["origin"]["cell"] == "B42"
    assert changed["checks"][0]["baseline"]["origin"] == orig
    assert changed["summary"]["verification"] == {"falsified": 1}
    agent = bm.open_review(tmp_path / "after", expect=ref, share_excerpts=True)
    assert agent.verify_claim("S0001")["statement"]["evidence"][0]["current"]["origin"]["cell"] == "B42"


def test_unsupported_keys_require_consent_and_remain_visible(tmp_path):
    rows = (
        ROWS
        + """
    <row r="3"><c r="A3" s="1"><v>35750</v></c><c r="B3"><v>3</v></c></row>
    <row r="7"><c r="A7" t="str"><f>CONCAT("G","Y")</f><v>GY</v></c><c r="B7"><v>2</v></c></row>
    <row r="8"><c r="B8"><v>4</v></c></row>"""
    )
    info, pin, mapping = prepare(tmp_path, archive(rows), "gene:GX log2FC > 0.\n\ngene:GY log2FC > 0.")
    assert "unreadable_keys" in info["reasons"]
    col = info["tables"][0]["columns"][0]
    assert col["unreadable_rows"] == [3, 7] and col["invalid_key_rows"] == [3, 7, 8]
    mapping["sources"]["s1"]["confirmed"] = True
    dest = tmp_path / "out"
    with pytest.raises(ValueError, match="unreadable"):
        review.import_review(tmp_path / "prep", expect=pin, mapping=mapping, out=dest)
    mapping["sources"]["s1"]["skip_invalid_keys"] = True
    result, ref = review.import_review(tmp_path / "prep", expect=pin, mapping=mapping, out=dest)
    assert result["coverage"]["sources"]["s1"]["current"]["unreadable_keys"] == {
        "count": 3,
        "rows": [3, 7, 8],
        "column": 1,
    }
    a, b = result["statements"]
    assert a["verification"] == "falsified"
    assert b["next_action"] == "inspect_source_table" and "invalid_key_cells" in b["issues"] and not b["trace_sha256"]
    assert review.verify(dest, expect=ref) == result


@pytest.mark.parametrize(
    "cell",
    [
        '<c r="B2"><f>1-2</f><v>-1</v></c>',
        '<c r="B2" s="1"><v>44982</v></c>',
        '<c r="B2" s="2"><v>0.04</v></c>',
        '<c r="B2" t="b"><v>1</v></c>',
        '<c r="B2" t="e"><v>#REF!</v></c>',
        '<c r="B2" t="d"><v>2025-01-01</v></c>',
        '<c r="B2" t="str"><v>-1</v></c>',
    ],
)
def test_never_use_formula_cache_or_formatted_non_numeric_cells(tmp_path, cell):
    info, pin, _ = prepare(tmp_path, archive(ROWS.replace('<c r="B2"><v>-1.75</v></c>', cell)))
    assert info["tables"][0]["columns"][1]["unreadable"] == 1
    result, _ = review.import_review(tmp_path / "prep", expect=pin, out=tmp_path / "out")
    claim = result["statements"][0]
    assert claim["verification"] == "invalid_input" and not claim["trace_sha256"]
    assert result["checks"][0]["current"]["value"] is None


def test_blank_formatted_cell_is_missing_not_percentage(tmp_path):
    info, pin, _ = prepare(tmp_path, archive(ROWS.replace('<c r="B2"><v>-1.75</v></c>', '<c r="B2" s="2"/>')))
    assert info["tables"][0]["samples"][0]["unreadable"] == []
    result, _ = review.import_review(tmp_path / "prep", expect=pin, out=tmp_path / "out")
    assert result["statements"][0]["next_action"] == "withhold_missing_value"


def test_title_and_merged_header_paths(tmp_path):
    rows = """
    <row r="1"><c r="A1" t="inlineStr"><is><t>DESeq2 analysis</t></is></c></row>
    <row r="3"><c r="A3" t="s"><v>0</v></c><c r="B3" t="inlineStr"><is><t>T vs R</t></is></c></row>
    <row r="4"><c r="B4" t="inlineStr"><is><t>log2FC</t></is></c>
        <c r="C4" t="inlineStr"><is><t>padj</t></is></c></row>
    <row r="5"><c r="A5" t="s"><v>1</v></c><c r="B5"><v>-2</v></c></row>"""
    tail = '<mergeCells><mergeCell ref="A1:C1"/><mergeCell ref="A3:A4"/><mergeCell ref="B3:C3"/></mergeCells>'
    info, pin, m = prepare(tmp_path, archive(rows, tail=tail))
    assert "check_header" in info["reasons"] and "confirm_comparison" in info["reasons"]
    table = info["tables"][0]
    assert table["header_rows"] == [3, 4] and table["caption"] == "DESeq2 analysis"
    assert table["columns"][2]["header"] == ["T vs R", "padj"]
    m["sources"]["s1"]["confirmed"] = True
    result, _ = review.import_review(tmp_path / "prep", expect=pin, mapping=m, out=tmp_path / "review")
    assert result["checks"][0]["current"]["origin"]["cell"] == "B5"


@pytest.mark.parametrize(
    "args",
    [
        {"rows": ROWS.replace("B2", "A2")},
        {"rows": ROWS.replace("B2", "AMK2")},
        {"rows": ROWS.replace("B2", "B9")},
        {"target": "../external.xml"},
        {"target": "https://example.invalid/sheet.xml", "mode": "External"},
        {"rows": ROWS.replace('<row r="2">', '<row r="2" hidden="1">')},
        {"tail": '<cols><col min="2" max="3" hidden="1"/></cols>'},
        {"tail": '<mergeCells><mergeCell ref="A2:B2"/></mergeCells>'},
        {"rows": ROWS.replace("<v>1</v>", "<v>5</v>")},
        {"rows": ROWS.replace("A1", "A0")},
        {"xml": '<!DOCTYPE worksheet [<!ENTITY v "unexpected">]>' + SHEET.format(ROWS, "")},
        {"xml": '<?xml version="1.0" encoding="UTF-16"?>' + SHEET.format(ROWS, "")},
        {"xml": "<worksheet><sheetData></worksheet>"},
        {"xml": SHEET.format(ROWS, "<sheetData/>")},
        {"xml": SHEET.format(ROWS, "<a>" * 100 + "</a>" * 100)},
    ],
)
def test_invalid_or_hidden_parts_never_publish_partial_results(tmp_path, args):
    info, _, _ = prepare(tmp_path, archive(**args))
    assert info["tables"][0]["issue"] and not info["tables"][0]["samples"]
    assert info["status"] == "unparsed" and not info["selection"]


def test_archive_boundaries(monkeypatch):
    with pytest.raises(ValueError, match="invalid XLSX"):
        review_tables.content_size("xlsx", b"not a workbook")
    with pytest.raises(ValueError, match="plain XLSX"):
        review_tables.content_size("xlsx", archive(extra={"xl/vbaProject.bin": b""}))
    assert review_workbook.letter(27) == "AA" and review_workbook.letter(1024) == "AMJ"
    monkeypatch.setattr(review_workbook, "MAX_TOTAL", 32)
    with pytest.raises(ValueError, match="expanded"):
        review_tables.content_size("xlsx", archive())
