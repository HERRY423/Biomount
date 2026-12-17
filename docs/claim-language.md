# Write a claim you can replay

Write conditions in a UTF-8 `.claim` file. Give that file to `bm claim` or `bm report verify`. Both compile it into the same [v3 evidence graph](claims-v3.md). The graph binds each condition to the values that decided it in two frozen snapshots.

## Start with a counterexample

Install the current project and run these Bash commands from the repository root. The example uses archived public revisions and works offline. You can replace `bm` with `python -m biomount`. If you use the 0.3.0 wheel, [compile to JSON first](#existing-json-rules).

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
cat > "$work/review.claim" <<'RULES'
# Check the classification and review threshold for the same record.
claim below_two:
  clinvar.classification(VCV000598618, gene=BRAF) in {Uncertain_significance},
  clinvar.review_stars(VCV000598618, gene=BRAF) < 2.
RULES
bm claim --baseline "$work"/case/frozen/[0-9a-f]* \
  --current "$work"/case/drift/snapshots/[0-9a-f]* \
  --rules "$work/review.claim" --out "$work/proof"
python -m json.tool "$work/proof/claims.json"
~~~

Look for `now_false` in the summary. The classification remains a variant of uncertain significance (`VUS`). The review rating rises from one star to two. The first condition still holds, but the second fails, so their conjunction changes from true to false. Revisit the review threshold wherever the study used it. Interpreting disease risk requires separate evidence.

Open `claims.json` in the proof directory to trace the result.

1. Use `claims[0].root` as a key in `proof_tree`. The conjunction's `logical` values are true at baseline and false at follow-up.
2. Look up the node named in `claims[0].witness.current[0]`. Its `selector.field` is `clinvar.review_status`. Its `baseline.actual` is 1 and its `current.actual` is 2.
3. Use the node's `baseline.receipt` and `current.receipt` to find the record, field location and digest of the delivered content in `baseline.reads.json` and `current.reads.json`. The separate `dependencies.json` lists records for every branch, including those outside the witness.

A missing observation, an identity mismatch or an incomparable measurement leaves a node `unresolved`. The claim then receives the status `undetermined` and no complete citation.

To replay the result, repeat the `bm claim` command with `--verify "$work/proof"` in place of `--out "$work/proof"`. Add `--expect` with an independently saved evaluation ID. See [the report walkthrough](quickstart.md#test-two-conditions-on-the-same-record) to share both measurements and their sources with a reviewer.

## Existing JSON rules

For claim evaluation, reports, the SDK and snapshot or project checks, the current checkout accepts rule files up to **4 MiB**. A lowercase `.claim` suffix selects UTF-8 text with or without a byte order mark. All other suffixes select compiled JSON.

The current CLI, Python SDK and MCP verification workspace import [legacy v2 conditions (Chinese)](zh/claims.md) into the same v3 graph used for text. Both routes share repeated conditions, preserve their first occurrence and keep the original claim order. A graph that exceeds the [graph limits](claims-v3.md#graph-syntax) fails validation. Use `compile` for text or `migrate` to save the converted JSON for an older rule file.

~~~bash
bm claim compile --input "$work/review.claim" --out "$work/rules.json"
bm claim migrate "$work/case/rules.json" --out "$work/panel.json"
~~~

For the single rule above, `--rules "$work/rules.json"` yields the same evaluation ID as the source file. The historical panel in `panel.json` contains different conditions. Check any numbered template slots after migration because repeated conditions can share a single slot. Keep the source text, compiled JSON, both snapshots and the proof directory. Protect the text and compiled rules because both may contain study identifiers even when a later report is redacted.

## Syntax and identifiers

- Start a rule with `claim name:`, write at least one premise and finish with a period. Commas between premises mean that all must hold. Use `#` for a line comment and JSON double quotes for labels that need quoting. Nest conditions with `all(...)`, `any(...)` and `not(...)`. Variables, user-defined functions and external calls are unavailable.
- Numeric comparisons support `<`, `<=`, `>=`, `>`, `==` and `!=`. The original v2 predicates also support membership tests such as `in {1, 2}`. Use finite JSON numbers, including scientific notation. ClinVar classifications allow only equality, inequality and membership. `Pathogenic` maps to `P` and `Likely_pathogenic` to `LP`. The combined category `P/LP` is a separate value and does not match `in {P, LP}`.
- ClinVar predicates include `clinvar.classification`, `clinvar.review_stars` and `clinvar.submitters`. The first argument is a VCV accession without a version suffix. Choose a gene record with `gene=BRAF` or a variant record with `record=variant/GRCh38/…/annotation.json`. The two snapshots supply the revisions. A row number or symbol cannot establish a revision.
- The `gene=` selector resolves to the uppercase path used by the project. For example, `gene.symbol(gene=C11orf16) == "C11orf16"` compares the exact value at `gene/C11ORF16/record.json`. Quote a symbol ending in an at sign, as in `gene="HOXA@"`. An explicit `record=` must use the frozen path. RNA feature IDs retain their original case.
- Pass `--baseline DIR` at compile time to resolve a bare VCV accession or a `VRS:ga4gh:VA.…` allele identifier without an explicit path. Exactly one record must match. If the VCV appears in both a gene record and a variant record, select one explicitly. The compiled rule retains the VRS identifier so the evaluator can check allele identity in both snapshots.

## Frequency conditions and evidence gaps

~~~text
claim observed_frequency:
  gnomad.af(record=variant/GRCh38/21-25891784-C-T/annotation.json, stratum=exome) < 1e-4.

claim threshold_with_quality_checks:
  PM2(record=variant/GRCh38/21-25891784-C-T/annotation.json,
      dataset=gnomad_r4, stratum=exome, min_an=10000, threshold=1e-4).
~~~

The first claim compares the reported allele frequency (AF). Both snapshots must agree on the assembly, dataset and stratum. The allele count (AC) and allele number (AN) must be valid, and AF must agree with AC divided by AN. Choose `exome`, `genome` or `joint` for `stratum`. With `stratum=popmax`, the frozen fields cannot establish the maximum population AF, so the result is `undetermined`. Neither overall AF nor FAF95 can fill that gap.

The second claim applies a frequency screen with thresholds chosen by the researcher. The `PM2` template tests whether AF is strictly below the threshold. `BA1` and `BS1` test whether AF is at or above it. All three require an explicit dataset, stratum, minimum AN and threshold. There is no default disease or threshold. The numbers above illustrate the syntax only.

The templates also enforce the minimum AN and require an explicitly empty filter list. A `context_receipt` covers the entire `/population_frequency` object. The public APP example records `null` for the filters. The first claim can still read the AF, while the second returns `missing_or_failed_filters`. Missing data stay unknown. These templates omit disease-specific cutoffs, population representativeness and other evidence requirements. They cannot automatically assign ACMG/AMP evidence strength.

You can include `PS4(record=…)` and `PP3(record=…)` as explicit evidence gaps. Without validated case-control statistics, PS4 returns `missing_case_control_evidence`. Without calibrated predictions, PP3 returns `missing_calibrated_predictor_evidence`. Neither accepts a caller-supplied truth value.

## RNA differential expression

~~~text
claim alpha_demo:
  rna.differential(study=cells-demo, gene=f01, cell_type=Alpha, engine=permutation).q < 0.05,
  rna.differential(study=cells-demo, gene=f01, cell_type=Alpha, engine=permutation).delta_log2_cpm > 1.
~~~

`study` selects a transcriptome study in the snapshot. Supply the exact `feature_id` from the differential expression table as `gene`. A symbol, approximate name or row number cannot substitute for that key. The default `cell_type` is `bulk`. The evaluator requires comparable analysis settings, an unambiguous study and biological row key, a tested row, a finite column value and a validated family of statistical tests.

| Selector | Frozen column | Analysis engine |
| --- | --- | --- |
| `.q` | `q_value` | `permutation`, `DESeq2` or `edgeR` |
| `.log2fc` | `log2_fold_change` | `DESeq2` or `edgeR` with recorded package and adapter script details |
| `.delta_log2_cpm` | `delta_log2_cpm` | `permutation` |

Each read binds the `differential.tsv` file, selected row and column, and digest of the test family. Use the `selector` in the read set to trace the selection. Evaluation reads archived results without starting R. A missing model estimate stays missing even if a difference in transformed means is available.

For projects containing sample data, the evaluator hashes row keys and hides the original values and labels. After updating the Rust binary, you can compare the [incremental preview (Chinese)](zh/incremental.md) with a full Python evaluation.

## v3 graphs and tables

Simple and nested conditions use one graph. Older scripts may still pass `--v3` to `bm claim compile`. The following example uses the archived public APP data. A strict report requires verifiable evidence for every premise, even when one branch of `any` is already true.

~~~text
claim review: any(mane.select(gene=APP) == ENST00000346798.8,
                  literature.retraction(1671712) == false).
claim transcript: vep.sift(transcript=ENST00000346798,
                           record=variant/GRCh38/21-25891784-C-T/annotation.json) == "tolerated(0.05)".
claim counted: gnomad.an(record=variant/GRCh38/21-25891784-C-T/annotation.json, stratum=exome) >= 1000,
               gnomad.ac(record=variant/GRCh38/21-25891784-C-T/annotation.json, stratum=exome) >= 1.
~~~

- `gene.symbol`, `mane.select`, `constraint.LOEUF`, `constraint.pLI` and `constraint.mis_z` accept either `gene` or a full `record` path. Absolute-value comparisons are available only for `constraint.mis_z` and the signed RNA effects `.log2fc` and `.delta_log2_cpm`.
- Supply the archived record for `vep.consequence`. Transcript-level VEP fields also require a stable ENST identifier without a version suffix.
- The retraction flag accepts only lowercase `true` or `false`. By default, the evaluator checks the archived paper record for the PMID. You can specify a literature network path instead.
- AC and AN thresholds must be nonnegative integers. `gnomad.faf95_popmax` requires `exome` or `genome`. Overall AF cannot substitute for the reported FAF95 in that stratum.
- RNA and spatial tables require a `study` or `record`, a [complete row key](claims-v3.md#available-fields) and a `column`. Each table's validator checks the column name, value type and comparison operator.

These two predicates select rows in the same study by feature and by pathway, respectively.

~~~text
claim tables:
  rna.differential(study=cells-demo, cell_type=Alpha, feature_id=f01, column=q_value) < 0.05,
  rna.gsea(study=cells-demo, cell_type=Alpha, pathway=module-one, column=q_value) < 0.05.
~~~
