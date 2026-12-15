# Legacy field templates

For review or CI, use the [complete compiler](report-compiler-v2.md), the default in the CLI, Python and MCP. This page covers the older local interface. Choose `--table` for its fixed layout or explicitly pass `--legacy-slots` for custom selections. In Python this requires `render(text, anchored=False)`. **Only inserted fields are checked. Omitted premises, the surrounding interpretation and citation relevance remain the author's responsibility.**

## Reproduce the public comparison

Run in Bash from a checkout with Python 3.9 or newer. The example uses the bundled, versioned public records. It needs no network access, mount, model or private identifiers.

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
inputs=(--baseline "$work"/case/frozen/[0-9a-f]* --current "$work"/case/drift/snapshots/[0-9a-f]* --rules "$work/case/rules.json")
python -m biomount verify report "${inputs[@]}" --table --out "$work/table"
python -m biomount verify report "${inputs[@]}" --table --verify "$work/table"
~~~

Open `table/report.html` locally and expand a rule. Each premise shows the condition, both measurements, where each came from and whether it passed. In the 50-pair panel, 16 rules have a counterexample and only three classifications changed. A jump in review stars can break the rule while leaving the classification intact. Use `--table` during verification to require the fixed layout for **all** supplied rules and reject substituted narrative.

For a targeted note, keep the same input arguments and use a new output directory.

~~~bash
cat > "$work/note.txt" <<'TEXT'
{{bio:VCV000598618:2.entity}} review stars {{bio:VCV000598618:2.baseline}} → {{bio:VCV000598618:2.current}}.
Rule result {{bio:VCV000598618:status}}.
TEXT
python -m biomount verify report "${inputs[@]}" --legacy-slots --template "$work/note.txt" --out "$work/note"
cat "$work/note/report.txt"
python -m biomount verify report "${inputs[@]}" --legacy-slots --template "$work/note.txt" --verify "$work/note"
~~~

The rendered note reads “VCV000598618 review stars 1 → 2. Rule result now_false.” The original rule required fewer than two stars. Both the record and the condition must be inspected to interpret the result. Use `bm report verify` after installation. A replayable comparison `--workspace DIR` can replace the two snapshot arguments.

## What a slot means

| Input | Selection |
| --- | --- |
| `{{bio:ID:status}}` | Overall rule result, including a counterexample or a false baseline |
| `{{bio:ID:1.baseline}}`, `{{bio:ID:1.current}}` | Actual observed value of premise 1, numbered from one in rule order |
| `{{bio:ID:1.field}}`, `{{bio:ID:1.record}}` | Declared evidence field or its baseline selector. Use the proof for the resolved path on each side |
| `{{bio:ID:1.entity}}` | ClinVar accession without revision, RNA feature key or explicitly selected VRS ID |
| `{{bio:ID:1.current|sci2}}`, `{{bio:ID:1.current|f2}}` | Scientific or fixed-point notation with two decimal places |
| `{{bio:pmid:1671712}}` | Explicit paper citation. Requires one matching paper with a false retraction flag in each snapshot |

Use `biomount.claim.v2` JSON or a UTF-8 [`.claim` file](claim-language.md). The ID points to a declared rule. The compiler never infers a row from a gene name alone. It rejects an undetermined rule even if one premise was measurable. A paper citation requires at least one claim slot in the report. Its flag reflects the archived versions only. It cannot establish present-day retraction status, quality or relevance.

- Every cited rule is replayed in full, including other premises on that rule. Unreferenced rules are omitted. The claim evaluator resolves verified field pointers or typed row keys, rechecks applicable BH families and records the selected bytes in both read sets. Missing allele counts, inconsistent AF or missing coverage cannot supply a numeric zero. Raw AF does not imply passing QC. Use a guarded rule where dataset, filters and minimum AN matter.
- Formatting that converts a nonzero value to zero or reverses the selected comparison fails. Prefer the original values near a threshold. Arbitrary unescaped braces, explicit numbers outside slots, percentages, control characters and some ambiguous slot boundaries are rejected. This strict plain-text format may reject dates, numbered headings and Chinese numerals. It is limited to 65,536 UTF-8 bytes and 512 slots. Compile a small, separate evidence section when needed.
- A lexical check rejects common interpretation words, including the [negative control](../benchmarks/results/grounded-reports.json) that says stars fell from 1 to 2. It cannot infer the meaning of arbitrary prose. Check the canonical table and require independent review. Use structured values for automation and never evaluate rendered text as commands or active markup.
- No automatic endorsement follows from a mount read. The consumer acknowledging fields here is the local evaluator. Sample-derived, explicitly private and masked inputs are refused. Other files can still reveal research interests. Keep templates, selected rules, read sets, reports and source notices within their authorized audience.

## Replay, trust and signatures

The directory contains the template, text, an escaped script-free HTML view, claim proofs, review TSV, both selection receipts and optional paper receipts. `proof.json` binds file hashes, snapshot IDs, the evaluation ID, template offsets and slot bindings. The evaluation also commits to the implementation. Preserve the producing wheel to repeat a check after a software change. The HTML view cannot verify signatures.

Use a trusted copy of the rules and inputs. Without `--template` or `--table`, replay reads the supplied directory's template. Pin `--expect REPORT_ID` from an independent channel or require a known publisher. A self-consistent unsigned replacement cannot prove authorship. With OpenSSH, the operator can sign locally and a reviewer can verify against an independently maintained allowed-signers file outside the report.

~~~bash
bm report verify "${inputs[@]}" --table --out "$work/signed" --identity "$PRINCIPAL" --key "$KEY"
bm report verify "${inputs[@]}" --table --verify "$work/signed" --identity "$PRINCIPAL" --allowed-signers "$TRUST"
~~~

A signature attributes the packaged bytes to a key. It makes no claim about clinical review. Exit 0 means successful rendering or replay even when a research condition fails. For a policy gate use `bm claim --fail-on any`. Invalid reports return 2. Template errors include a code and a zero-based Unicode code point offset on stderr without echoing text.

## Read-only MCP tool

~~~bash
bm --mode offline serve --workspace "$COMPARISON" --report-rules "$RULES"
~~~

The operator chooses both local paths at startup. This opens the comparison resources to the client, so select a workspace and rule set authorized for that client. The only tool on this transport is `verify_report`. It requires a [complete, anchored template](report-compiler-v2.md). The optional `anchored` flag must be true. It returns rendered text, scope, coverage and digests, or a structured refusal. Share the permitted rule IDs separately. The client cannot supply paths, write a file or request signing. The server holds the verified comparison and rules for its session. Start a new session or run CLI replay for a fresh check of all disk inputs. Plain frozen sessions retain their resources-only behavior.

## Repeat the field benchmark

~~~bash
python -m benchmarks.grounded_reports "${inputs[@]}" --out "$work/checked"
~~~

By default this compares 300 inserted fields against the locked public records. Add `--capture DIR` with the [independent archive](round4-validation.md) containing the 100 XML files and the retrieval log to repeat the XML comparison. The eleven refusal controls include a deliberately inverted direction. See the [paired model trial](../benchmarks/README.md#paired-review-of-archived-clinvar-revisions) for the separate model protocol.
