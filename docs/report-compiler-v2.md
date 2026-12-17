# Complete, replayable evidence reports

Give a reviewer both measurements for every condition, along with the records used to check them. Start with [two rules in one text file](quickstart.md#test-two-conditions-on-the-same-record) or use an existing rule set. A false condition is useful evidence and appears in the report. When a premise lacks evidence, compilation stops and identifies the gap.

The CLI, Python and MCP use strict coverage by default. Both flat rules and nested [claim graphs](claims-v3.md) use the existing `biomount.report.v2` envelope. The evaluator preserves shared leaves, operator order, witnesses and gaps. The operator chooses the rules for a [verification workspace](mcp-agent.md).

[Paired review results](../benchmarks/results/paired-review.json) separate model
judgments from compilation. See [the error counts](../benchmarks/README.md#measured-draft-review)
for false rejections, invented values, polarity errors and omissions.

## Replay a public comparison

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
inputs=(--baseline "$work"/case/frozen/[0-9a-f]* --current "$work"/case/drift/snapshots/[0-9a-f]* --rules "$work/case/rules.json")
python -m biomount report verify "${inputs[@]}" --anchored --out "$work/all"
python -m biomount report verify "${inputs[@]}" --anchored --verify "$work/all"
head -n 4 "$work/all/report.txt"
~~~

The default strict layout includes both sides of every predicate. For custom
text, supply the same trusted `--template` during generation and replay. Pin
`--expect` independently or [verify a signature](grounded-reports.md#replay-trust-and-signatures).
Self-consistent files alone cannot authenticate a substituted input set.

## Write a measurement sentence

For the two predicates in `examples/hybrid-discovery/claims.json`, this
template states a measurement and cites the paper on the exact allele.

~~~text
Figure 1: For {{bio:app-review-and-frequency#1:entity}}, the review stars {{bio:app-review-and-frequency#1:direction}} from {{bio:app-review-and-frequency#1:clinvar.review_status:baseline}} to {{bio:app-review-and-frequency#1:clinvar.review_status:current}} ({{bio:app-review-and-frequency#1:clinvar.review_status:pmid:1671712}}).
{{bio:app-review-and-frequency#2:gnomad.af:current|sci2}}
~~~

* Each sentence uses a single claim and one-based premise number. You can
  group complete sentences on one line using a period and a space. A standalone
  `Results` or `## Results` heading is also accepted. Free interpretation stays
  outside the strict report. Each current
  measurement must appear at least once per declared premise. A citation,
  baseline, repeated premise or direction does not fill an omitted result.
  Graph leaves follow first visit order from the root. Standalone requests
  produce self-describing JSON lines, even alongside controlled sentences.
* The compiler computes direction. Use the exact field label, an entity slot
  or an exact gene symbol from the selected rule, and optionally a Figure or
  Table number. Transcript labels include the stable ENST ID. Table labels
  include the selected column. The template tool includes the frequency
  stratum in every gnomAD label that has one. Cell
  labels must match their selector. The legacy local [slot compiler](grounded-reports.md)
  requires an explicit `--legacy-slots` for custom templates and
  allows recognized labels such as TP53, BRCA1, CD8+ T cells and log2 fold
  change. Its surrounding interpretation is outside the verified scope.
* Only typed values may be formatted. `f2` and `sci2` reject rounding to zero
  or flipping a predicate. The compiler also rejects paired formats that
  hide, introduce or reverse a difference. Unavailable frequencies stay unknown. RNA q-values
  require an intact tested family. Templates are limited to 65,536 UTF-8 bytes
  and 8,192 strict slots.
* A PMID must occur uniquely and without a retraction flag in each snapshot.
  A variant link also requires a PubMed citation in the exact versioned ClinVar
  archive matching the allele, assembly and genomic coordinates on both sides.
  The packaged APP example supplies one archive. Use `--citations DIR` for
  other trusted `VCV#########.version.xml.gz` files. Ambiguous, unlinked and
  unsupported associations fail closed. Linkage does not establish support
  for a claim. Scientific interpretation still requires human review.
* The proof includes ordered predicate hashes, claim outcomes, rule set digest,
  raw values, source locations, delivered receipts and any paper links.
  `human_endorsed` stays false after signing. Preserve the exact evaluation
  kernel, rule source, template, citations and both snapshots for replay.
* In a [report-enabled MCP workspace](grounded-reports.md), call `list_claims`
  and `report_template` to get exact labels and a complete template.
  `verify_report` always uses strict mode. Send a `template` and optionally
  `anchored: true`. Supplying false is refused. The client cannot set paths,
  sign, write files or change the configured rules. Refusals include a code
  and Unicode offset without echoing untrusted text.

## Attach research notes locally

The development CLI offers an explicit `--memo` layout for a separate UTF-8
note. The default strict report and MCP verification stay evidence-only.
After the public comparison above, create a note and compare the evidence
ID with the unsigned strict report.

~~~bash
printf '%s\n' 'Figure 1 illustrates the review process. Clinical impact was not assessed.' > "$work/notes.md"
python -m biomount report verify "${inputs[@]}" --memo "$work/notes.md" --out "$work/memo"
python -m biomount report verify "${inputs[@]}" --memo "$work/notes.md" --verify "$work/memo"
python -m biomount report build "$work/memo" "${inputs[@]}" --out "$work/review.html"
~~~

In Python, pass `narrative=notes` to `ReportCompiler.render` alongside the
strict template. Custom templates go in `--template`. Keep every measurement,
comparison and citation in that template and retain it for replay. The
compiler refuses a memo combined with legacy slots or the legacy table.
It stores the exact note in `narrative.txt` and leaves `report.txt`
evidence-only. Both HTML views label the amber section **UNVERIFIED PROSE**.
Markdown characters, links and embedded HTML in notes appear as literal
text. Never include confidential notes in a report intended for sharing.

The existing v2 envelope marks the `annotated_memo` profile with
`scope=verified_evidence_only`, `machine_grounded=false`,
`human_endorsed=false` and `narrative_verified=false`. A signature
authenticates the entire bundle, including the notes. It conveys no
approval of the scientific interpretation.

* `verified_evidence_sha256` is the exact unsigned strict report ID for the
  same evidence and template. Run the strict compiler without `--memo`,
  `--identity` or `--key` to reproduce that ID independently.
* `narrative_sha256` covers the original UTF-8 note bytes, including line
  endings. Editing only this file changes the narrative hash and overall
  report ID while keeping the strict evidence ID stable.
* The viewer builder checks both commitments, recomputes the guard and
  regenerates the HTML. The browser rehashes the unsigned strict proof,
  its original HTML and the note, and compares both displayed texts to
  their files. An edit to the displayed ledger or notes invalidates the
  browser check. Replay from the snapshots also re-derives the selected
  gene symbols and aliases from frozen gene, ClinVar and VEP records.
  Supply a trusted external
  `--expect` or trusted signers to establish provenance.

The [selector controls](../tests/test_memo_controls.py) exercise 32 registered
fields and 128 field and column combinations. They check the grammar.
Each study still needs its own evidence. A strict sentence can name the
exact symbol selected by its gene rule, including names outside the small
offline panel. It cannot substitute a different gene from the same catalog.

Notes are limited to 65,536 UTF-8 bytes. The conservative lexical check
examines the note as one context, including normalized text and Markdown
emphasis. It rejects a recognized classification, direction, outcome or
handwritten measurement in a context mentioning a selected entity or
metric. This includes apparently correct manual values. Use evidence slots
instead. Ordinary text such as “CDK4 was not discussed in Figure 1” is
allowed. Unrelated dates can trigger a refusal if the same note mentions a
bound entity. Paraphrases, unknown aliases and unsupported languages can
escape detection. A successful check never establishes that the prose is
true, complete or consistent.

## Offline controls

~~~bash
python -m benchmarks.report_adversarial --public-case "$work/case" --export "$work/challenge" > "$work/controls.json"
~~~

Keep answers separate from the request kit. The retraction and inconsistent
BH family are deliberate synthetic controls. The offline cases exercise
compiler behavior. They do not measure model error or reviewer agreement.
