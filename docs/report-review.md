# Review an existing report

Install the [0.5.0 wheel](quickstart.md#using-a-released-wheel) or run `bm review` from the matching checkout. Start with existing text and local evidence. No template, account, model, daemon, mount or network connection is required. The command suggests individual checks. The author decides which ones to monitor.

**Keep the entire output directory private.** It contains the original report and complete input files, including unreferenced columns. Use the smallest adequate exports. Prepare a site-only VCF before running the command. Never share the HTML, JSON or a decision file without checking its contents.

## See a difference in one minute

~~~bash
python -m biomount review --demo --out draft
~~~

Open `draft/review.html` locally. The synthetic report contains seven addressable spans and eight checks. Seven checks have a candidate link. Four would change state. No rules have been accepted yet.

1. Compare the first two checks. The label changes from **Pathogenic** to **Likely pathogenic**. An exact comparison fails. The P/LP rule still has support.
2. Use **Evidence & rule** to inspect the file, original field, line, raw observation, row digest and predicate. **Edit link or rule** can substitute another source, row, field, operator or threshold. Give a reason for corrections.
3. Select **Accept rule** for each desired check. **Defer** records a reason for leaving a decision open. **Reject rule** excludes a check from monitoring. Use **Show selected** to inspect pending decisions across filters. Save decisions to `reviewed.json` and apply the downloaded file from its actual location.

~~~bash
bm review --update draft --decisions reviewed.json --out approved
~~~

Save the printed SHA-256 outside the output directory. It identifies `review.lock`. Substitute the independently retained value in the following command.

~~~bash
bm review --verify approved --expect "$APPROVED_PIN"
~~~

Verification reconstructs the proposals, author decisions, observed values, private evidence session when present, packaged Radar leads and rendered products. It needs the same software and catalog. A hash checks integrity against a trusted copy. It cannot authenticate a person, a data provider or a scientific conclusion.

## Try a historical change from the checkout

These commands use archived ClinVar table projections from the repository. The report sentences are illustrative. No publication was assessed.

~~~bash
panel=benchmarks/bioclaimbench/blind
printf '%s\n' 'AlleleID 19362: ClinicalSignificance == Pathogenic.' \
  'AlleleID 19362 is P/LP.' > note.md
python -m biomount review note.md "$panel/2020-12.tsv" --assembly GRCh38 --out first
~~~

Inspect `first/review.html`. For this two-rule exercise, copy the printed pin into `FIRST_PIN` after inspecting both checks. The next command confirms eligible proposals against the **earlier** data before advancing the evidence.

~~~bash
python -m biomount review --update first "$panel/2026-12.tsv" \
  --confirm-all --expect "$FIRST_PIN" --out later
~~~

Expect two monitored rules, one changed state and one paragraph to revisit. The symbol changes from GBA to GBA1. The stable identifiers and allele coordinates agree. The label changed within the same broad group, so default [Radar](radar.md) does not flag this site. A public catalog miss cannot answer the exact study question.

The historical [regression test](../tests/test_review_evidence.py) runs both predicates across the frozen panel. Among 799 alleles with records in both editions, 132 exact checks and 221 P/LP checks change state. Of the 132 exact changes, 80 lack default Radar alerts. Another 260 alleles have no earlier row. They gain coverage and stay outside the confirmed historical comparison. These counts describe selected records and machine-generated sentences. They do not estimate general recall on manuscripts.

## Use your own study

For a workbook, JATS article, custom count or ambiguous header, [preview the original table](table-import.md) before linking. Run `bm review paper.md supplement.xlsx --preview --out prep`. The ordinary route below keeps the existing formats and defaults.

~~~bash
bm review paper.md labels.tsv expression.tsv \
  --baseline old-labels.tsv --baseline old-expression.tsv \
  --assembly GRCh38 --out first-pass
bm review --update first-pass --decisions reviewed.json --out tracked
bm review --update tracked new-labels.tsv new-expression.tsv \
  --expect "$TRACKED_PIN" --out next --fail-on attention
~~~

- A single edition establishes the current observation. It cannot demonstrate a transition. With paired editions, give one `--baseline` per current file in the same order. The first pair is `s1`, then `s2`, and so on. Never swap sources with similar schemas.
- A report alone works for citation leads and unlinked prose. Supply the first set of evidence files on a subsequent update. For later advances, provide a full ordered set or name each changed source with `--replace`. Each replaced file's previous edition becomes its baseline. Biomount only opens the supplied paths and the pinned local archive.
- Each output must be new. The defaults are `biomount-review` and `DIR-next`. An update without a directory reads `biomount-review`. Retain the preceding folders for the full history. Each child contains its parent digest and the two relevant editions. Verify older generations with their own pins.
- Updates use the archived report by default. Use [`--revise`](#review-a-revised-manuscript) to match a new manuscript against the pinned original. Run updates when new data arrive. The CLI installs no polling service.
- In **Editorial queue**, one entry groups all open monitored checks in a paragraph. **Reviewed · keep tracking** records a reason without changing the scientific rule. A changed observation reopens a reviewed or deferred check. Reordering unchanged evidence rows keeps the resolution.
- The **State changes** filter shows changes in the rule result. **Value only** shows measurements that changed while the predicate stayed in the same state. Both filters include previews. Check the status badge before treating a change as monitored. **Reopened** shows reviewed or deferred items that now need another look.
- The HTML works offline. Without JavaScript, copy `decisions.json` elsewhere, edit the copy and pass it with `--decisions`. Keep the original sealed template intact. Each submitted file must match the exact review SHA-256. The CLI validates edited rules against the reviewed inputs before reading replacement data.

If only the expression table has been updated, replace it by handle. This also avoids order mistakes when several files have the same schema.

~~~bash
bm review --update tracked --replace s2=new-expression.tsv \
  --expect "$TRACKED_PIN" --out expression-only
~~~

The other sources retain their last observed values and receive `not_refreshed`. No new comparison is implied. Name more than one source by repeating `--replace`. Use either named or positional files in a single update.

### From Python

The same offline operations are available from `biomount.report_review`. The following example assumes `tracked` is already reviewed, with the independently retained digest set in the environment. Keep the new digest outside the new directory.

~~~python
import os
from biomount import report_review

prior_pin = os.environ["TRACKED_PIN"]
prior = report_review.verify("tracked", expect=prior_pin)
result, pin = report_review.update(
    "tracked", replacements={"s2": "new-expression.tsv"}, expect=prior_pin, out="expression-only"
)
assert result["parent_sha256"] == prior_pin
print(pin)
for paragraph in result["paragraphs"]:
    if paragraph["attention"]:
        print(paragraph["line"], paragraph["attention"])
~~~

Use a fresh destination if you have already tried the shell example. The API also accepts `report_review.create("paper.md", ["labels.tsv", "expression.tsv"], out="draft")` to begin a review. Pass a decoded decisions object to `update` using `decisions=`.

## Check a statement

Install this checkout in a virtual environment with `python -m pip install .`. Run the [offline walkthrough](../examples/report-review/walkthrough.py) from the repository root. It uses four small synthetic inputs and confirms only the example's field rules.

~~~bash
python examples/report-review/walkthrough.py work
~~~

Open `work/edited/review.html`. The example stores its three pins in `work/pins.json` for convenience. Keep independent copies of real study pins.

| Statement | What happened | May an agent use it? |
| --- | --- | --- |
| S0001 | Beta's log2 fold change moved from 1.1 to -1.1. Both measurements exceed -2. The word *upregulated* now fails. | Withhold |
| S0002 | The edited report says *downregulated*. The observed change is positive, even though both explicit inequalities hold. | Withhold |
| S0003 | Gamma's observed 0.03143 rounds to the reported 0.0314. The author confirmed this rule. | Eligible |
| S0004 | The evidence checks Delta's adjusted p-value. The claim about survival remains unchecked. | Withhold |
| S0005 | The new Zeta sentence matches its row and still needs author review. | Withhold |

Select **Unchecked text**, **Contradictions** or **Statement changes**. Both previews and monitored results appear in the filters. Expand a statement to inspect the logic, each phrase and its source checks. A failed operand can belong to a true OR or NOT expression. The statement result accounts for that distinction.

### Interpretation and limits

- A statement uses one sentence or one supported table row. Each `S` ID groups the `R` field checks at that address. The JSON `parts` and `unverified` arrays use zero-based Unicode code-point offsets relative to the original span, with an exclusive end. In Python, `span["text"][start:end]` reproduces the exact fragment. Line and column addresses are one-based. IDs are local to a review pin.
- English and Chinese direction words and arrows require a signed `log2FoldChange`. Up and down mean strictly positive and strictly negative. A direct negation includes zero. The reader proposes a sign check when the sentence has no explicit fold-change comparison. “Significant” requires one explicit lower-tail threshold on `padj`, `pvalue`, `FDR` or `q_value`. A negative significance statement needs an explicit upper-tail condition. No cutoff is assumed. “Not significantly upregulated” has ambiguous scope and requires human review.
- `cases vs controls` and `cases compared with controls` preserve comparison order. Provide the ordered `contrast` in the table. No sign reversal or unit conversion is guessed. A measured unit such as TPM is checked on `baseMean`. Attaching one to a probability cannot establish a match. Natural terms cover a small [documented vocabulary in the parser](../biomount/_services/report_language.py). Use explicit `[species=human]`, `[tissue=liver]`, `[condition=treated]`, `[population=adult]`, `[timepoint=24h]`, `[cohort=A]`, `[cell_type=...]`, `[assay=...]` or `[unit=TPM]` for other labels. The evidence needs matching fields. Scope drift invalidates the accepted identity. The reader cannot infer missing metadata from a gene identifier or a filename.
- `gene:X padj < .05 AND (log2FC > 1 OR baseMean > 20)` groups distinct comparisons on one record. Use parentheses for mixed operators. `NOT (padj < .05 AND log2FC > 1)` negates the group. Ambiguous negation, mixed operators without grouping, uncertain scope, overlapping tests and unconfirmed joins cannot authorize a citation. Field checks retain their own results regardless of the statement operator.
- In prose and table cells a single `=` with decimal places or `≈` uses the printed precision for continuous fields. A tilde (`~`) is accepted in prose only. It remains ambiguous in Markdown tables. Ties round away from zero. `padj = 0.0314` accepts the decimal interval from 0.03135 inclusive to 0.03145 exclusive. `==`, integer counts and bare table cells stay exact. `log2FC = 1.4 ± 0.1` applies the explicit absolute tolerance, endpoints included. With percentages specify both signs, as in `AF = 2% ± 0.1%`. Inequalities retain their threshold. Review the resulting closed floating-point interval and raw value before approval. When rounding an input into the session's number type could change a comparison at a boundary, the reader reports a gap.
- `coverage` is `complete`, `partial` or `unverified`. It is independent of support, conflict, refutation and author approval. Unknown qualifiers, omitted measurements and unparsed assertions remain visible. Rejecting or acknowledging a finding cannot validate missing evidence. An edited predicate that differs from the text can be monitored separately. It cannot certify that text.
- `admissible` requires a supported, fully covered statement, approved matching rules, fresh observations and no deferred or reopened decision. It applies only to the declared local rules. It cannot establish study validity, causal effects, replication or safety. The scanner skips non-prose lines as described below and cannot resolve arbitrary discourse or cross-sentence references. See `coverage.excluded_ranges` for inclusive one-based line ranges outside statement review. The agent returns these ranges on the gap pages.

## Select the right observation

An identifier may occur in several experiments. The reader first matches the identifier **and** the declared study labels, then reads the measurement. It never chooses a row because its value would support the claim. For example, two methods can report different estimates for the same comparison.

~~~text
gene:DemoA [condition=late] [method=DESeq2] [adjustment=BH] increased in treated vs controls (padj < .05).
~~~

| What to specify | How the reader matches it |
| --- | --- |
| Condition and time | `[condition=late] [timepoint=24h]` selects rows with those exact column values. Name every nonempty `condition` and `timepoint` even if the export contains only one block. |
| Ordered comparison | `[group=treated] [reference=controls]` or `[contrast=treated vs controls]` matches `group` and `reference` columns or an ordered `contrast`. A `condition` paired with `reference` can serve as the group. When the evidence specifies an ordered comparison, name both groups in order even for a single row. This also applies to a single `contrast` column and to probability-only statements. An unnamed comparison produces no automatic link, edit or approval. |
| Analysis and scale | `[method=DESeq2] [adjustment=BH] [effect_unit=log2]` uses the corresponding metadata columns. Name a nonempty `method` even when a single method was exported. A reported `padj` does not supply a missing `FDR` field. For a log2 fold change, an explicit `effect_unit` must identify a log2 scale (`log2`, `log2FC`, `log2FoldChange`, `log2 fold change` or `log2(fold change)`, ignoring case). No scale conversion is inferred. |
| Other metadata | Use the labels listed under [interpretation](#interpretation-and-limits). Pipe tables also accept scope headings. Use only one value per role. For OR or NOT put explicit labels before the whole expression. |

Only known bilingual group, species and tissue synonyms are normalized. Opaque labels, including method names, are case sensitive. Scope headers match regardless of ASCII case. The reader also accepts Chinese names for study labels in brackets, evidence headers and report tables. Supported header aliases include `comparison_group`, `reference_group`, `analysis_method`, `adjustment_method` and `time_point`. A wrong, absent, repeated or contradictory context can leave a statement `undetermined`. Inspect `issues` and `verification` before acting. A reversed comparison supplies no evidence for the stated direction. Split reports with more than 64 different sets of scope dimensions per identifier.

For bare, mixed-case gene names, try `bm review study.md estimates.csv --link-symbols --out draft` when starting a review. Python accepts `link_symbols=True`. This checks only a leading ASCII name followed by whitespace in prose with a recognized predicate. A unique exact match in the current evidence can add `gene:` in a **separate** `linked.md`. Inspect `markers`, both statement digests and the original in `report.md`. Neither fuzzy matching nor editing the source document is involved. Addresses and submitted pins always refer to the original. Each marked check needs an individual decision. A manuscript revision recomputes the mapping on the previous data before any refresh.

## Select a correction

Run the [six-sentence example](../examples/report-review/corrections.py) after installing this build.

~~~bash
python examples/report-review/corrections.py edits
~~~

Open `edits/draft/review.html` and choose **Suggested edits**. At the declared condition and method the first sentence reverses the effect direction and misses the boundary at exactly 0.05. Its replacement changes both pieces. The second sentence has the right conclusion and an incorrect citation in the reader's answers. Different problems require different actions.

Select one or more proposals. The page prepares a command with fixed statement IDs and the current review pin. Substitute your own directories. Saving rule decisions is a separate operation. The example already creates `edits/revised` from the first selection. To reproduce that selection in another folder, use the independently retained draft pin, then verify with the newly printed pin.

~~~bash
bm review --update edits/draft --expect "$DRAFT_PIN" --apply S0001 --out another
bm review --verify another --expect "$NEW_PIN" --parent edits/draft
~~~

Repeat `--apply` for more selections. In Python use `report_review.update("edits/draft", expect=draft_pin, apply=["S0001"], out="another")`. Supply no other manuscript, decisions or replacement evidence in this operation. Only the host can apply changes. The command takes IDs, checks the parent, reconstructs the replacement from sealed inputs and writes a **new** review. It preserves surrounding bytes, including line endings. Changed statements need fresh individual decisions even when the new result is supported.

The available changes are deliberately narrow. They can replace a direction word or arrow, complement a supported comparison operator without moving its numerical threshold, or correct an exact or displayed expression measurement. The reader replays the proposed text and requires full support at the same row and fields. Missing scope, partial coverage, ambiguous matches, conflicting operands, unverified inference, explicit tolerances, zero-effect direction changes and complex Boolean edits never justify a replacement. Inspect each `proposal.edits` and its `trace_sha256`. Verify the meaning, methods and surrounding prose yourself.

`summary.recheck` counts resolved, remaining and introduced contradictions independently from the data comparison. Use **New contradictions**, **Still contradicted**, **Resolved contradictions** or **Lost coverage** to inspect any such changes. Check `unmatched`, `unresolved` and `gained_coverage` separately. Removing part of an assertion, moving an edit across section contexts or masking a conflict with a true OR branch cannot count as a repair. Deleted or unmatchable checks are listed under `revision.removed`. A later data refresh can invalidate a previously corrected sentence.

## Review a revised manuscript

Use the previous review's independent pin. Adding evidence files to this command also compares the new data with the previous current observations. With no new data, the previous measurements remain in place.

~~~bash
bm review --update tracked --revise revised.md --expect "$TRACKED_PIN" --out revised
bm review --verify revised --expect "$REVISED_PIN" --parent tracked
~~~

Check the revision panel before saving decisions. `--parent` recomputes the alignment with the preceding manuscript's verified review. Keep that folder for this extra check. A child stores prior addresses and fingerprints without embedding deleted prose. It also has its own standalone replay pin.

- A unique unchanged span, heading path, front matter, local lead ending in a colon, table header and column, and inferred field predicate can keep an earlier approval, correction, rejection or follow-up. It can move to another line. Every accepted binding is regenerated against the current report. New observations are compared against the existing identity.
- A changed sentence can show a previous field and source as a lead. Added, rewritten, ambiguous and context-changed checks require individual decisions. `--confirm-all` skips those checks, even on a later update. The earlier check's ordinal alone gives no authority. A new decision file must name the new review pin. If you supply decisions and a revision together, decisions always apply to the previous report first.
- `revision.matches` and `revision.removed` describe the most recent manuscript alignment. Removed entries include earlier checks without a unique successor. Data-only updates keep this alignment. Inspect the heading and surrounding narrative manually when a paragraph changes meaning.

The package remains **0.5.0**. Ordinary reviews use `report-review/3`. Explicit previews and automatic table mapping create `report-review/4` reviews, with separate pins for the preview and mapping. Replaying `report-review/1` or `report-review/2` preserves the old field or statement interpretation and its original products. Use `bm review --update OLD --expect "$OLD_PIN" --out NEXT` to migrate, or add `--revise NEW.md` to change the text. A changed interpretation or identity requires another review. The agent endpoint supports formats 2, 3 and 4. Answer attachments, proposed edits and joint scope selection require format 3 or 4.

## Connect an agent

Run this with the installed 0.5.0 build and a separately saved pin. The server uses local MCP stdio. It opens one verified edition at startup and accepts no client-selected paths. Export settings to standard output by appending `--client-config mcp`, `--client-config biomni`, `--client-config langchain` or `--client-config codex`. Settings include the absolute Python launcher, private review directory and pin. Keep them local.

~~~bash
bm review --serve tracked --expect "$TRACKED_PIN" --client-config mcp
bm review --serve tracked --expect "$TRACKED_PIN" --client-config biomni > biomount.yaml
bm review --serve tracked --expect "$TRACKED_PIN"
~~~

The first command prints an `mcpServers` object. The second writes JSON-compatible YAML for `A1.add_mcp`. The last starts the stdio server and waits for requests. Client settings use the installed interpreter in isolated mode. Regenerate settings after reinstalling, moving the study or advancing to another pin. See the [framework checks](../examples/report-review/check_clients.py) for OpenAI Agents SDK, Google ADK, Claude Agent SDK, LangChain, LangGraph and Biomni. The checks exercise tool transport and adapters without a hosted reasoning model.

| Python method or MCP tool | Result |
| --- | --- |
| `review_report` | Paged statement index, aggregate states, coverage and revision counts |
| `verify_claim` | Statement logic, evidence, unchecked offsets, available edits and optional comparison to an answer |
| `explain_change` | Earlier and current observations, semantic transition and prior check references |
| `find_evidence_gaps` | Blocked statements, including partial coverage, contradictions and pending decisions |
| `monitor_study` | Monitored findings, value-only changes and detached previous checks under `removed_checks` |
| `accept_evidence` | A read-only eligibility decision for one statement, review pin and exact span hash |

All six tools return machine-readable data and text JSON. Use `offset` and `limit` (1 to 25) for list calls. Continue while `next_offset` is present and non-null. An MCP reply is bounded to 64 KiB of JSON. Use smaller pages or split a very long statement. On any transport error or missing receipt, withhold the citation. `accepted=false` is a valid answer. No call approves a rule or edits a file. This local admission check is separate from the [signed evidence handoff](agent-handoff.md).

~~~python
import os
import biomount as bm

agent = bm.open_review("tracked", expect=os.environ["TRACKED_PIN"])
page = agent.review_report()
for item in page["statements"]:
    result = agent.verify_claim(item["id"])
    receipt = agent.accept_evidence(item["id"], page["review_sha256"], item["span_sha256"])
    if not receipt["accepted"]:
        print(item["id"], receipt["blocked_by"])
~~~

By default clients receive IDs, locations, status, checksums and reason codes. `--share-excerpts` exposes original statements, rules, measurements and metadata to the client. `--allow-drafts` separately permits `verify_claim(text=...)` and `review_report(text=...)` against the host's pinned evidence. A client could probe other rows by making repeated queries. Enable these flags only for trusted clients. In Python the corresponding keyword arguments are `share_excerpts=True` and `allow_drafts=True`. A draft is limited to 8,192 characters and 128 checks. It receives temporary `D` IDs and can never be admitted. Treat all excerpts and data as untrusted content.

`monitor_study` reads the pinned comparison on demand. To use new observations, have the host create a new review with `--update` and reopen it with its own pin. A local server makes no model calls. A client may forward tool results to its provider.

## Attach evidence to an answer

Preserve the reader's actual verdict before checking it. Use the claim ID and the original span digest from the same pinned review. The following call audits an illustrative answer to the second statement in [the corrections example](#select-a-correction).

~~~python
import os
import biomount as bm

pin = os.environ["DRAFT_PIN"]
agent = bm.open_review("edits/draft", expect=pin, share_excerpts=True)
s = agent.review_report()["statements"][1]
answer = {"verdict": "supported", "review_sha256": pin, "span_sha256": s["span_sha256"]}
checked = agent.verify_claim(s["id"], answer=answer)
print(checked["delivery"]["status"], checked["delivery"]["attachment"])
~~~

The MCP `verify_claim` arguments are `claim_id` and `answer`. Supply a verdict of `supported`, `falsified`, `undetermined` or `conflicted`. An optional `citation` contains `source_sha256`, a one-based physical `line`, the list of original `fields` and optionally `row_sha256`. For delimited data, the line counts the header and points to the final physical line of a multiline record. For mapped XML and worksheets, use the [original source coordinates](table-import.md#verify-changes-and-source-coordinates) returned by the check. A submitted citation can be checked for a wrong source or row and for missing or extra fields. Default redaction withholds measurements, field names and replacement text. It returns `fields_redacted` instead of judging submitted field names.

Only a definite, matching verdict with a complete trace can receive an attachment. The trace binds the original span, report, source, row, fields and rule inputs. A shared trace also carries the exact raw values, parsed observations, scope and combined logic. The trace can document refutation. `purpose=review_only` **never grants permission to cite**. Require `accept_evidence` with both current pins and `accepted=true` for a supported statement. If an OR expression combines a supported and a conflicted operand, the logical result may be supported while citation remains blocked.

`disagreement` keeps the reader's verdict and the conflicting trace separately. `unverified`, `abstained` and `pending_review` produce no attachment. The optional `statement.proposal` is available to a trusted client with excerpts. Use the pinned original when deciding whether to apply it. Unsaved draft queries cannot submit answers.

For several answers, use local Python `agent.attach_evidence(payload)` or the command below. The input JSON has one `review_sha256` and an `answers` array. Each entry has `claim_id`, `span_sha256`, `verdict` and optionally `citation`. See `edits/answers.json` for a complete example. Unknown or duplicate IDs and stale pins fail the entire request. Every omitted statement remains visible. Output from the local CLI **includes private excerpts and measurements**. The sample intentionally reports disagreements and returns 1 with this gate.

~~~bash
bm review --verify edits/draft --expect "$DRAFT_PIN" --attach edits/answers.json \
  --fail-on answers > private-audit.json
~~~

### Check what the client actually received

The Python host can use `agent.audit_delivery(payload, receipts)` to reconcile replies from the pinned review. Use the same disclosure settings as the client. Save each observed reply as `{"claim_id": requested_id, "response": structured_content}`. Bind the **requested** statement ID to the JSON-RPC ID when sending each request. Replies may arrive in a different order. Use the returned `structuredContent` or the decoded tool JSON, excluding the transport wrapper. Pass a list with at most one final response per statement. A missing entry or `None` represents a lost response. Use `prefetched=True` only if the host collected `verify_claim(claim_id)` replies before submitting the reader's answers.

The host replays each response and checks the answers separately. `retry_ids` lists missing or inconsistent responses. `unanswered_ids` lists missing answers. Duplicate and unexpected receipt IDs are rejected. In answer mode `answer_sha256` binds the submitted verdict, identity and optional citation even under redaction. The [example](../examples/report-review/corrections.py) exercises a dropped reply. Retry through the same pinned client or mark the affected items incomplete.

`delivery_complete` means all replies match and all answers are present. It can be true even when every verdict is wrong. Only collect receipts from a trusted host. Content comparison cannot prove that the model read them or that a remote service ran. Neither host helper is exposed as a model-callable write or approval tool.

### Preserve the reader's output format

Run `python examples/report-review/structured_feedback.py` for a two-row, offline example. The [adapter](../examples/report-review/structured_feedback.py) takes a host-side `agent` with shared excerpts, its batch `payload` and actual `receipts` from answer-bearing `verify_claim` calls. It calls `audit_delivery` before formatting anything. Pass its return value to the reader for a second pass, retain the original answer and verify the resulting manuscript as a new revision.

This example has a specific contract. The host writes one sentence per answer in report order, such as `gene:Demo [condition=A] was upregulated (FDR < 0.05).` The CSV has one header and one physical line per record. A citation uses the physical line. The numbered answer uses the data row, so line 3 becomes `row=02`. For a contradicted sentence, the adapter copies the verified replacement into the reader's direction and FDR fields. A wrong address alone keeps the original wording. A redacted, incomplete or out-of-format batch stops for review. The example makes no approvals and sends no data to a model.

## How a sentence becomes a check

The scanner reads UTF-8 `.md`, `.qmd` or `.txt`. Blank lines separate paragraphs. Sentence punctuation and line ends separate spans. One-based line and character positions refer to the saved text. The scanner skips front matter, headings, fenced and indented code and comment lines. It does not execute Quarto or follow URLs. Export other document types as plain text first.

| Report text | Interpretation |
| --- | --- |
| `AlleleID 44 is Pathogenic.` | Exact `ClinicalSignificance` comparison |
| `ClinVar classifies VCV000000101 as Pathogenic.` | Exact comparison to the local classification field |
| `VCV000000101 is P/LP.` | Open classification policy with explicit conflict labels |
| `AlleleID 44: ClinicalSignificance in {Pathogenic, Likely pathogenic}.` | Closed set. Every other measured string fails |
| `VCV000000101 has fewer than two review stars.` | Numeric `stars < 2` or a mapped `ReviewStatus` |
| `GRCh38:1-100-A-G AF < 1%.` | Exact reference, alternate and assembly. The frequency threshold is 0.01 |
| `gene:Example padj < 0.05 and log2FC > 1.` | Two independent field checks on the same row |
| `ENSMUSG00000076613 log2FoldChange >= 1.` | Exact gene identifier and signed numeric threshold |

Markdown pipe tables can also supply checks. Include a separator row of at least three hyphens per column, a single identifier column, and distinct measurement headings. For example, the first measurement below proposes a threshold. The second proposes exact equality.

| Gene ID | padj | log2FC |
| --- | ---: | ---: |
| ENSMUSG00000076613 | < 5% | 10.3761 |

A table check retains the header line and digest, one-based cell number, complete original row and evidence record. Bare numbers propose exact numeric comparisons. Write `= 0.031` to check the displayed precision or `= 3.1% ± 0.04%` for a specified tolerance. Both prose and tables convert percentages before comparing them. A value of 0.0314 satisfies `3.14%` and fails `< 3.14%`. Qualifiers, duplicate measurement columns or a mismatch in cell count require review. Nested tables, escaped pipes and merged cells are outside this reader's scope.

The P/LP policy supports Pathogenic, Likely pathogenic and the combined Pathogenic/Likely pathogenic label. It refutes the three corresponding benign labels. The [explicit mapping](../biomount/_services/report_extract.py) assigns six conflict labels to `conflicted`. Unlisted classifications such as Uncertain significance remain `undetermined`. Numeric comparisons use Biomount's existing finite-number and probability bounds.

For a study-specific vocabulary choose **Custom labels** in the editor. Enter three JSON arrays inside a single array, such as `[["yes","replicated"],["no"],["mixed"]]`. The lists give support, refutation and conflict in that order. Labels must be distinct across all three lists. Any other measured value remains undetermined. Every edition reuses the accepted lists until an author explicitly edits the rule.

Author review is required. Negation, conditional language, multiple identifiers, unsupported expressions and ambiguous matches can leave a span unlinked. A linked span has at least one matched field. It may contain other unsupported assertions. [Statement review](#check-a-statement) combines checks only within its documented grammar. Other language, causal inferences and recommendations require separate review. Use [claim rules](claim-language.md) for explicit composite hypotheses or [living reports](living-reports.md) for controlled template generation.

### Evidence and identity

Delimited tables use a header with unique names. Recognized row keys include `AlleleID`, `#AlleleID`, `VariationID`, `VCV`, `rsID`, `gene_id`, `gene`, `GeneSymbol`, `symbol`, `id` and explicit allele coordinates. A numeric ClinVar VariationID can resolve an unversioned VCV accession. A version suffix is never silently removed. A symbol must match a unique row in the chosen source. Inconsistent VCV and VariationID values, contradictory star counts and review statuses, and pipe-separated classification alternatives need review before linking. No fuzzy matching or positional liftover is performed.

Site-only VCF requires a recognized GRCh37 or GRCh38 assembly from the file or `--assembly`. Use literal A/C/G/T alleles and declared INFO fields. The reader selects per-alternate values using declared cardinality. A numeric VCF ID identifies a ClinVar variation only when the file declares ClinVar as the source. `CLNSIG`, `CLNREVSTAT`, `ALLELEID` and `AF` map to their corresponding checks.

A reviewed link retains its source slot, key, row, field, operator, threshold and available identity columns. If identifiers or coordinates drift, the linked value becomes unavailable. A later missing row cannot erase the last accepted identity. The human reviewer remains responsible for matching experimental design, populations, contrasts and source order.

### Decisions and replay products

A decision file can contain just the checks being changed. Choices are `accept`, `reject`, `defer` and `acknowledge`. Empty-reason `defer` entries in the template leave decisions untouched. An omitted `rule` reuses the current proposal. To correct it, include a complete rule and a reason.

~~~json
{
  "review_sha256": "replace with the reviewed 64-character pin",
  "decisions": [
    {
      "id": "R0001",
      "choice": "accept",
      "reason": "The methods require the exact label.",
      "rule": {
        "source": "s1",
        "key": "AlleleID",
        "row": "19362",
        "column": "ClinicalSignificance",
        "op": "==",
        "value": "Pathogenic"
      }
    }
  ]
}
~~~

| File | Purpose |
| --- | --- |
| `report.md` and `inputs/` | Full archived report bytes and content-addressed evidence, including any compression |
| `linked.md` | Optional exact gene markers, with original coordinates and both digests recorded in `review.json` |
| `review.html` | Local filters, original excerpts, decision editor, coverage and evidence details |
| `review.json` | Statements, unchecked ranges, revision links, field checks, paragraph queue, source coverage, public leads and transitions |
| `review.lock` | Source hashes, author choices, prior review pin, result digest and session pin |
| `decisions.json` | Immutable template for manual review |
| `bindings.json` | Living-report value selectors and status names for accepted checks. Each value names the exact handle, row, column and claim |
| `biomount.lock` and `.biomount/` | Private evidence session for accepted predicates only. Its tables contain normalized check rows. Follow `review.json` for the original row and coverage |

For the ordinary private session summary, run `bm watch --locked tracked/biomount.lock --expect-lock "$SESSION_PIN" --radar` with the independently recorded `session_sha256` from the verified result. The summary is redacted. The session binds the original report digest, span, rule, accepted identity and approval pin in `_link`. Existing public-only export requirements still apply.

The raw source hash covers the supplied bytes. A delimited row digest covers the parsed header-to-value mapping. A VCF row digest covers the decoded line without its line ending. The citation inventory counts explicit DOI and PMID identifiers across the report, including bibliographic lines. Public catalog findings link to the report line or matching VCF allele. They cannot fill missing local fields, confirm a rule or determine a clinical outcome.

### Status and exit codes

Use `--json` for the full private result including `review_sha256`. The default terminal summary leaves out manuscript text and row values. A state change requires measured values on both sides. Missing rows and fields produce `gained_coverage`, `lost_coverage` or `not_comparable`. Two out-of-policy labels remain `unresolved`. A changed measurement can still satisfy the same rule.

| Option | Return 1 when |
| --- | --- |
| `--fail-on change` | A monitored field or fully covered statement changes state across two measured observations |
| `--fail-on attention` | A monitored field or statement has an outstanding issue, transition or unsupported result |
| `--fail-on semantic` | Any scanned statement is ineligible under the research rules, including unapproved, partially covered or rejected text. Older receipts without statement results also fail |
| `--fail-on revision` | Any new check requires individual review or an earlier monitored check lacks a unique successor in the most recent alignment |
| `--fail-on incomplete` | Checks remain proposed or unlinked, or monitored observations lack a determination, earlier coverage or a refresh |
| `--fail-on mapping` | The table preview has an unresolved selection or an unreadable source |
| `--fail-on answers` | With `--attach`, a statement lacks an attachment or a supplied citation has issues. A missing citation filled by a matching trace is allowed |

Invalid input, failed verification and usage errors return 2. Successful operations otherwise return 0. Failure gates apply after writing the review. A verify operation writes no products.

The report limit is 1 MiB, 4,096 characters per span and 8,192 checks. On the ordinary route, each of up to 16 sources per edition accepts TSV, CSV or VCF, optionally gzip-compressed, up to 64 MiB before and after decompression. Combined decoded evidence is limited to 256 MiB. Large inputs should be projected into small, explicitly versioned research exports first.
