# Complete, replayable evidence reports

The CLI and Python compiler require strict coverage by default. Use the
strict compiler to publish measured fields from two frozen public
snapshots. Supply a trusted rule set. An agent cannot choose a subset of it.
Both flat rules and nested [claim graphs](claims-v3.md) use the existing
`biomount.report.v2` envelope. The evaluator preserves shared leaves, operator
order, witnesses and gaps. A false result is reportable. An unresolved premise
in the declared scope blocks compilation.

[Paired review results](../benchmarks/results/paired-review.json) separate model
judgments from compilation. See [the error counts](../benchmarks/README.md#measured-draft-review)
for false rejections, invented values, polarity errors and omissions.

## Replay a public comparison

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
inputs=(--baseline "$work"/case/frozen/[0-9a-f]* --current "$work"/case/drift/snapshots/[0-9a-f]* --rules "$work/case/rules.json")
python -m biomount verify report "${inputs[@]}" --anchored --out "$work/all"
python -m biomount verify report "${inputs[@]}" --anchored --verify "$work/all"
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

* Each sentence uses a single claim and one-based premise number. Each current
  measurement must appear at least once per declared premise. A citation,
  baseline, repeated premise or direction does not fill an omitted result.
  Graph leaves follow first visit order from the root. Standalone requests
  produce self-describing JSON lines, even alongside controlled sentences.
* The compiler computes direction. Use the exact field label, an entity slot
  or a matching literal gene, and optionally a Figure or Table number. Cell
  labels must match their selector. The legacy local [slot compiler](grounded-reports.md)
  requires an explicit `--legacy-slots` for custom templates and
  allows recognized labels such as TP53, BRCA1, CD8+ T cells and log2 fold
  change. Its surrounding interpretation is outside the verified scope.
* Only typed values may be formatted. `f2` and `sci2` reject rounding to zero
  or flipping a predicate. Unavailable frequencies stay unknown. RNA q-values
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
* MCP `verify_report` always uses strict mode. Send a `template` and optionally
  `anchored: true`. Supplying false is refused. The client cannot set paths,
  sign, write files or change the configured rules. Refusals include a code
  and Unicode offset without echoing untrusted text.

## Offline controls

~~~bash
python -m benchmarks.report_adversarial --public-case "$work/case" --export "$work/challenge" > "$work/controls.json"
~~~

Keep answers separate from the request kit. The retraction and inconsistent
BH family are deliberate synthetic controls. The offline cases exercise
compiler behavior. They do not measure model error or reviewer agreement.
