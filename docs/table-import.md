# Map a table to an existing report

Use this workflow with the **0.5.0** build that lists `--preview` in `bm review --help`. It works offline with a local report and CSV, TSV, JATS XML or XLSX files. It creates a new directory for each preview and review. Keep those directories private. They contain complete source files, including worksheets and columns you did not select.

## Try a published correction

After installation, run from the source checkout.

~~~bash
python examples/report-review/published_correction.py example
~~~

Open `example/preview/preview.html`, `example/draft/review.html` and `example/revised/review.html` in order. [Gancheva et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9187703/) printed earlier and replacement tables in the same correction notice. The example reads the unmodified article in the test fixtures and constructs twelve test statements from the earlier counts. It explicitly pairs Taba with Tabb and Tabc with Tabd. The earlier and later values differ at 11 of 12 positions. For example, the first row of Table 2 under *Fasting glucose* changed from 231 to 1219. The example applies just the eleven proposed corrections to a new draft and verifies its link to the parent. All twelve checks still need author review before citation.

The article explains the origin of these numbers. Checking a count does not establish the interpretation, scientific quality or applicability of a study.

## Check a file

~~~bash
bm review paper.md article.xml --preview --out prep
bm review --verify-preview prep --expect "$PREVIEW_PIN"
bm review --import prep --expect "$PREVIEW_PIN" --mapping selected.json --out draft
bm review --verify draft --expect "$DRAFT_PIN"
~~~

1. Save the printed preview SHA-256 separately as `PREVIEW_PIN`. If someone else supplied the preview, get the pin through a trusted channel and verify **before opening** the HTML. Review copies all inputs locally and does not fetch URLs.
2. Open `prep/preview.html`. Read the original headings, caption, footnotes, row sample, units, comparison order and methods. The tool ranks candidates by exact identifier overlap and recognized fields. The preview shows up to four opening rows, then up to four later rows whose identifiers match the report. The additional rows follow source order and show the matching column numbers. A hit is a candidate and can still be a duplicate. An agreement with the report’s numerical answer never earns a better rank. A suggested table may still be the wrong comparison.
3. Select the key and measurements. Keep distinct raw P, adjusted P, Q and FDR columns. Check the study context and explicit sign convention. Use **Add table or comparison** for another block of the same input. Use **Keys in columns** when the count is a named row with subjects across columns. Check any irreversible data loss in the original file before excluding unreadable keys.
4. Save **Download selected.json**. Editing a selection clears its confirmation. Pass the saved file explicitly via `--mapping`. Preserve it and the preview if the author decision will need to be audited. The command replays the pinned preview and validates the selected declarations. A confirmation here authorizes the table interpretation only.
5. Retain the **new** review SHA-256 as `DRAFT_PIN`. Open `draft/review.html` and use the [review and revision workflow](report-review.md#review-a-revised-manuscript). The original report and original evidence stay unchanged.

Use `--json` on the preview command for `summary`, `sources` and `preview_sha256`. The preview gate `--fail-on mapping` returns 1 when any source is `needs_confirmation` or `unparsed`, leaving the preview available. Invalid usage or data returns 2. A stale source, mismatched pin, changed suggestion or edited offline page prevents import. `mapping.json` is an editable template, excluded from the replay comparison. Editing it has no effect unless you pass it to `--mapping`. The final review pins the mappings actually used.

If every source is `ready`, omit `--mapping` or use the single-step command. `--auto-map` refuses the entire operation when any selection is unresolved. `--link-symbols` separately requests a marked copy for eligible leading gene identifiers. The original report remains intact.

~~~bash
bm review paper.md data.tsv --auto-map --link-symbols --out draft
~~~

Ordinary `bm review paper.md data.tsv --out draft` retains the existing TSV, CSV and site-only VCF workflow. Use that workflow for VCF or `--assembly`. A mapped review supports numeric table measurements only.

## Declare a measurement

A report might contain `id:T2_BMI gene_count == 17.` and a table with headings `id,gene_count`. Confirm the following entry under `sources.s1` in a copy of the generated mapping. Retain the top-level format, preview digest and all other sources.

~~~json
{
  "table": "data",
  "confirmed": true,
  "key": {"role": "id", "column": 1},
  "scope": {},
  "fields": {
    "gene_count": {"column": 2, "type": "count", "unit": "genes", "operators": ["=="]}
  }
}
~~~

- Column numbers are one-based physical positions in the expanded header. This keeps identically named columns distinct. Choose a unique `gene`, `gene_id` or `id` key. Evidence identity combines the exact key, relevant study conditions and the mapping. Repeated keys that cannot be separated remain ambiguous. No best-value or nearest-row selection is performed.
- A new field starts with a lower-case ASCII letter and can contain digits and underscores, up to 48 characters. Keep its type and unit consistent across sources. Existing measurement and study terms are reserved. A `count` is a nonnegative integer, a `number` is finite and a `probability` is in [0,1] with unit `1`. No implicit conversion between measurement units is available.
- Under **Comparisons**, use **Choose a set…** to restrict one measure to several comparisons. The set starts empty. Check each permitted operator and confirm the edited mapping. For example, select `>` and `<=` on a log2 field and `<` and `>=` on adjusted P. The sets are independent. A statement using an excluded comparison stays inapplicable. Switching the measure or its type resets the options, so check them again. Earlier preview pages from the first P1 build remain verifiable with unchanged data. Generate a fresh preview to use the new controls.
- Allow a nonempty subset of `==`, `!=`, `<`, `<=`, `>`, `>=` and `between`. Counts exclude `between`. Reported precision or an explicit tolerance can create a `between` test. Use `==` for exact equality. A percent in a probability statement is converted to a proportion. Do not relabel a percentage column as a proportion.
- Confirm `"decimal": ","` at table level for decimal commas. For a count field only, use `"grouping": ","` or `"grouping": "space"` to require groups of three digits when separators occur. These require separate marks. A cell with an inequality or an unclear footnote stays unresolved. An explicit power of ten can be read from JATS superscripts.
- Check key and count suggestions before confirming. A chromosome or scaffold label may occur in several regions. Three-digit grouping is proposed only for consistent integer cells. A heading such as `#Genes` may contain identifiers. To treat `Genes` or `#Genes` as a count, confirm a custom `gene_count` or `*_gene_count` with type `count` and unit `genes`. Text identifiers remain nonnumeric.
- Add `"normalize": "ensembl_spacing"` to a confirmed `gene_id` key to join typesetting spaces in a recognizable Ensembl gene ID. Keep the original cell for review. Do not infer missing letters or reverse spreadsheet date conversions.
- `"skip_invalid_keys": true` requires explicit confirmation. Review the count and first 100 locations in each edition. This excludes blank, unreadable, overlong or non-printable identifiers. The review records exclusions under `coverage.sources`. An unmatched key in such a source can be unreadable, so the Agent is directed to inspect the table.

## Keep comparisons distinct

For a long table, set `"scope": {"group": 2, "reference": 3, "method": 4}` and describe both groups in the report. To explicitly select one result throughout this report, add `"where": {"group": "treated", "reference": "controls", "method": "DESeq2"}` after checking the source. Selection uses exact cell values, with surrounding whitespace trimmed. An explicit report constraint still has to match. A missing coordinate, reversed order, different method or repeated match cannot support a claim.

For wide headings, choose a single comparison block per selection. The editor offers table-wide `context` labels only when they can be grounded in the selected headings, caption or notes. Inspect every proposed label. A label in an arbitrary paragraph or another table supplies no automatic context. If a table defines negative log2 changes as upregulated for the report’s target group, set `"direction": "negative_is_up"` after reading the note. This affects direction words only. A literal `log2FC < 0` still uses the original sign. Recognized direction columns, such as `Regulation` and `Up/Downregulation`, trigger a check of the printed labels. The editor checks both selected editions for warnings and applies one confirmed convention to both. Empty labels never inherit text from adjacent rows unless the table has an explicit spanning cell. When a label disagrees with the chosen sign convention, the direction stays unverified. Select `"direction": "numeric_only"` to withhold all direction words while retaining explicit numeric comparisons. Polarity detection covers limited expressions. For example, the printed labels in [this table](https://pmc.ncbi.nlm.nih.gov/articles/PMC11936997/#T1) do not fit a single convention. The table alone cannot establish which interpretation the authors intended.

When the manuscript specifies a method or an ordered comparison, the preview can propose a matching dimension even in a flat table. The candidate must come from the heading, caption or notes. It requires confirmation. Review the wording carefully. The mention of a method alone does not establish it was used. A row-level method column takes precedence over such mentions. A reversed comparison or a different method in a statement cannot be overridden by confirming the suggestion.

When a report uses `[condition=heat]` for a block labeled *Heat Stress*, choose **Required report condition** and confirm the full heading. The equivalent mapping property is `"required_condition": "heat"`. Only unambiguous labels grounded in a single heading are available. All measures in the selection must be under that heading. The editor can offer exact names, short forms drawn from heading words, numbered comparisons and compact ordered names such as `T2vsT1`. An ordered name also requires the original `contrast`. A missing or different label in the report leaves a gap, even with a single available comparison. A report-wide `context` or `where` selection can supply omitted context, so use a required condition when an explicit label is necessary. These decisions are distinct.

The editor keeps measurements from numbered time headings, such as *Year 1* and *Year 2*, in separate blocks. The proposed `timepoint` retains the exact wording. Ensure it matches the intended time point before confirming.

For a transposed count table, choose a named row and assign a unique report ID per selected column. An entry can replace `key` with `{"role":"id","labels":{"4":"T2_GLUCOSE"}}` and the field's `column` with `"row":1, "label":"Number of genes"`. The first cell must match the exact row label and the table must use the declared layout. Only one measure is allowed per such selection.

In JSON, add a top-level `additional` list of `{"source":"s1","mapping":...}` entries to give one file multiple explicit selections. Each entry must name an original source and carry a distinct confirmed mapping. Extra logical slots follow the original slots. A replacement of `s1` refreshes every selection from that file. The same entity present in multiple blocks can still be ambiguous. Include the distinguishing report conditions.

## Verify changes and source coordinates

Supply `--baseline` once per original file, in order, during preview. A mapping applies to both editions. A change to the pinned headings, table identity, caption, notes or header shape requires a fresh preview. For two versions printed in the same JATS notice, pass the article as both input and baseline and explicitly select `baseline_table`. This requires the same article identifier, nonempty caption, heading paths, notes and body merge structure. Read the notice to determine chronological order. The next refresh compares against the previous current table.

~~~bash
bm review --update draft --expect "$DRAFT_PIN" --replace s1=next.xml --out refreshed
~~~

Each resolved check retains the source SHA-256, row digest, line and field. Read `checks[].current.origin` or `baseline.origin` for the mapping digest, original key, header path, raw cell, context and declaration. Use the exact reported field name for a submitted citation, including the table and column index.

| Input | How to find the cell |
| --- | --- |
| CSV or TSV | `start_line` through `row`, the final physical line of a record, then `column`. `record` counts data records after the header. |
| JATS XML | Article and table ID, one-based `tbody/tr` including section rows, then the actual child cell. `header_column` gives the expanded heading position. A spanning context cell keeps its own row and column. |
| XLSX | Worksheet name and `cell` such as `C17`. `key_cell` locates the identifier for a row-oriented table. `header_rows` identifies the proposed headings. |

## Python and Agent behavior

~~~python
import json
from pathlib import Path
from biomount import report_review

view, preview_pin = report_review.preview("paper.md", ["results.xlsx"], out="prep")
report_review.verify_preview("prep", expect=preview_pin)
# The author saves selected.json in the local editor.
mapping = json.loads(Path("selected.json").read_bytes())
result, review_pin = report_review.import_review(
    "prep", expect=preview_pin, mapping=mapping, out="draft"
)
report_review.verify("draft", expect=review_pin)
~~~

The Python fast path is `biomount.review_report(..., auto_map=True)`. Serve a verified draft using the [same six read-only tools](report-review.md#connect-an-agent). The host makes mapping decisions outside MCP. `review_report` returns action totals and a table-import summary. `find_evidence_gaps` puts complete contradictions first, followed by conflicts. Never treat a proposed mapping, an unverified row or an edit as a citation.

| `next_action` | What the host should do |
| --- | --- |
| `review_contradiction` | Examine a fully traced contradiction and any proposed edit. |
| `resolve_conflict` or `disambiguate_source` | Keep competing readings separate and identify the intended source. |
| `inspect_source_table` | Review an unparsed statement or invalid input. With excerpt sharing, a unique scoped row may be supplied under `inspection` as a reading aid. It has no admissible trace. |
| `withhold_missing_value` | Keep the statement unverified. A blank cell cannot answer the question. |
| `check_applicability` | Review study identity, comparison order, unit or allowed operator. |
| `find_missing_evidence` or `check_column_mapping` | Locate the missing evidence or check the selected fields. |
| `refresh_source` or `review_unverified_text` | Refresh a carried source or review remaining unsupported text. |
| `check_citation_gate` | Request `accept_evidence` with both pins. Only approved, eligible evidence can pass. |

## Reader limits

Each source file is limited to 64 MiB, and the combined decoded budget is 256 MiB. Up to 16 logical mappings are allowed, with at most 32 numeric fields each and 64 distinct custom field names per report. Split large reviews. The map is a local, versioned interpretation that must be checked against the study.

- CSV, TSV and JATS can be gzip-compressed. Use UTF-8 and rectangular data. A single JATS article can be in a PMC article set. JATS supports up to 16 MiB, 128 tables and bounded markup. A table needs one explicit header and body. Merged headers, section rows and bounded row spans in context columns are supported. Merged key or measurement cells are excluded.
- XLSX requires a plain local workbook. The reader uses visible rectangular sheets with explicit cell addresses. It reads a first populated heading row, bounded merged headings or a title followed by a blank line and headings. Confirm headings away from row 1. A worksheet part can be at most 64 MiB with up to 200,000 populated rows, 1,024 columns and two million rectangular positions. Metadata and shared-string parts are limited to 16 MiB each. Unsupported sheets remain listed separately.
- The reader never evaluates formulas, uses their caches or follows links. Dates, custom numeric formats, percentage styles, errors and booleans are withheld for numerical checks. Supply a clean, separately identified export for unsupported formats. No PDF, image or chart extraction is attempted.
