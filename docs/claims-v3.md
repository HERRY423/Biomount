# Review multiple claims with one evidence graph

The [example rules](../examples/pillars/rules.json) ask four questions about the same historical ClinVar record. Both revisions reported a variant of uncertain significance (VUS). The review rating rose from one star to two.

| Condition | Baseline | Current | Review status |
| --- | --- | --- | --- |
| Fewer than two stars and a VUS classification | True | False | `now_false` |
| A VUS classification | True | True | `still_holds` |
| At least two stars | False | True | `baseline_false` |
| A VUS classification or PP3 evidence | True | True | `undetermined` because PP3 evidence is missing |

The last row shows why each claim has both a **logical value** and a **review status**. Under strong Kleene logic, one true branch makes an `any` expression true and one false branch makes an `all` expression false. Negating an unknown value leaves it unknown. The evidence check still covers every reachable premise. A gap anywhere yields `undetermined`, even when another branch decides the logical value. Missing, untested and incomparable observations remain unknown.

## Replay the example and migrate existing rules

Run these Bash commands from the repository root with the current checkout installed. You can also replace `bm` with `python -m biomount`. The migration step converts the historical panel's v2 rules. The remaining commands use the four example claims above.

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
pair=(--baseline "$work"/case/frozen/[0-9a-f]* --current "$work"/case/drift/snapshots/[0-9a-f]*)
bm claim migrate "$work/case/rules.json" --out "$work/migrated.json"
bm claim "${pair[@]}" --rules examples/pillars/rules.json --out "$work/result"
bm claim "${pair[@]}" --rules examples/pillars/rules.json --verify "$work/result"
bm report build "$work/result" --out "$work/graph.html" "${pair[@]}" --rules examples/pillars/rules.json
~~~

Open `$work/graph.html` locally to inspect the evidence. For a formal review, obtain the `evaluation_id` from a trusted independent record and pass it to `--expect` when verifying. An existing comparison workspace can supply both snapshots via `--workspace DIR`. Verification recomputes every file and compares its bytes. A change to the input digests, the evaluation code covered by the software digest or the set of files will prevent verification.

A successful run exits with code 0 by default. With `--fail-on any`, any status other than `still_holds` yields code 1. Verification errors yield code 2.

`bm claim` compiles text and imports v2 JSON into v3 before evaluation. Explicit v3 graphs keep their authors' node identifiers. The migrator shares identical predicates across claims and removes duplicate premises within a conjunction. Historical `biomount impact evaluate` and `biomount audit claims` commands retain the flat layout for old JSON. The explicit legacy report renderer also preserves the original slot numbering for those files. Existing receipts and signatures remain tied to the original bytes and software digest. Retain the original rules, implementation and receipts for historical replay.

## Graph syntax

The [JSON Schema](../schemas/claim-v3.schema.json) checks the structure and field vocabulary. Use `biomount.claim_v3.parse` on the original bytes to check duplicate JSON keys, reference integrity, cycles, reachability, graph limits and field-specific rules. Evaluating the resulting graph against both snapshots establishes its decisions.

The top-level object has the form `{"format":"biomount.claim.v3","nodes":{…},"claims":[{"id":"review","root":"gate"}]}`. A node contains either a complete observation predicate or one operator such as `{"all":["a","b"]}`, `{"any":["a","b"]}` or `{"not":"a"}`. The graph contains no executable expressions.

- Identifiers start with an ASCII letter or digit and can contain letters, digits, underscores, periods and hyphens. The maximum length is 96 characters.
- Every reference must resolve. The evaluator rejects cycles, unreachable nodes, duplicate keys, repeated children, empty branches and extra fields.
- A file can contain up to 4 MiB, 4,096 nodes, 4,096 claims, 16,384 edges and 64 levels. Expanding the claims can produce at most 250,000 root-to-leaf associations, counting each distinct leaf once per claim.

The evaluator visits roots and children in declaration order. It evaluates each shared leaf once, measuring the field in both snapshots. Three parts of `claims.json` let you trace the result.

| Field | What to inspect |
| --- | --- |
| `proof_tree` | The shared graph, including the value of each node on both sides. |
| `witness` | The leaves that explain each side's result. If several branches suffice, the evaluator takes the first in declaration order. It does not search for the smallest possible explanation. |
| `unresolved` | Every evidence gap under the claim's root, including gaps outside the witness. |

A complete claim cites all its leaves, including branches omitted from the short explanation. An incomplete claim receives no citations on either side.

### Available fields

- **Existing predicates.** The graph accepts the ClinVar, stratified allele frequency (AF), RNA differential expression and restricted template predicates from [v2 rules (Chinese)](zh/claims.md). PP3 without calibrated predictions, PS4 without case-control evidence and the original `gnomad.popmax` remain unresolved.
- **Allele counts and frequencies.** `gnomad.an` and `gnomad.ac` accept nonnegative integer thresholds and retain receipts for AF and its frequency context. `gnomad.faf95_popmax` reads the reported exome or genome FAF95. A missing value or population name, different populations across snapshots, or absent or failed filter checks leave the predicate unresolved. Overall AF cannot establish FAF95.
- **Gene constraints.** `constraint.LOEUF`, `constraint.pLI` and `constraint.mis_z` compare the archived values.
- **Gene and transcript annotations.** `gene.symbol`, `mane.select` and `vep.consequence` support exact text equality and inequality. MANE requires one Select row and compares the versioned Ensembl transcript. `vep.sift`, `vep.polyphen`, `vep.hgvsc`, `vep.hgvsp` and `vep.transcript_version` also require a stable, unversioned ENST identifier in `transcript`. The comparison must identify the field unambiguously on both sides. Missing matches remain unresolved.
- **Retractions.** `literature.retraction` requires a decimal string in `pmid`, a Boolean target and a `paper/…/record.json` or `literature/…/network.json` record. It checks the retraction flag at archival time. That flag cannot establish whether the paper supports a claim.

Nine workflow tables share the keys `record`, `field`, `row` and `predicate`. Each row must be unique under its biological key.

| Table | Required row keys |
| --- | --- |
| `rna.differential`, `rna.sensitivity` | `cell_type`, `feature_id` |
| `rna.gsea` | `cell_type`, `pathway` |
| `rna.enrichment` | `cell_type`, `pathway`, `direction` |
| `rna.interactions` | `comparison`, `feature_id` |
| `rna.interaction_gsea` | `comparison`, `pathway` |
| `spatial.expression` | `feature_id` |
| `spatial.regional_expression` | `region_id`, `feature_id` |
| `spatial.registration` | `barcode` |

The evaluator checks the full family of tests, the Benjamini–Hochberg adjustment where applicable and the analysis context. Incomparable contexts leave the predicate unresolved. Invalid table structure or failed arithmetic checks stop the evaluation.

The following JSON shows three independent leaves. Supply the matching study, analysis engine and stratum when reusing them. Keep the permutation statistic `delta_log2_cpm` distinct from the DESeq2 estimate `log2fc`.

~~~json
{
  "effect": {"field":"rna.differential.log2fc","record":"transcriptome/study/record.json","engine":"DESeq2","cell_type":"Alpha","feature_id":"f01","transform":"abs","op":">=","value":1.5},
  "enough": {"field":"gnomad.an","record":"variant/GRCh38/11-5227002-T-A/annotation.json","stratum":"exome","op":">=","value":10000},
  "adjusted": {"field":"rna.differential","record":"transcriptome/study/record.json","row":{"cell_type":"Alpha","feature_id":"f01"},"predicate":{"column":"q_value","op":"le","value":0.05}}
}
~~~

## Connect the graph to existing evidence

For public snapshots, `project_effects` links directional project claims to the same drift item. A rise in review stars can weaken a claim favoring a low rating while still satisfying a threshold of fewer than three stars. The graph records the direction of change and evaluates the threshold separately.

Workflows can reuse a fully cited single-field claim through `baseline.reads.json`. For a claim spanning multiple fields, select the dependency explicitly. A whole graph cannot stand in for one field.

`claims.json` binds the two snapshots, drift ID, rules and software digests, the two read sets and the [dependency manifest](claim-index.md). Private graphs replace claim and node names with ordinals, omit detailed selectors and actual values, and use `sha256:` followed by the SHA-256 digest of the UTF-8 record path for each dependency key. Digests and Boolean results may still reveal the scope of a study. Keep them in an authorized environment. The browser accepts only public graphs.

A claim can be `machine_grounded` even when the evidence disproves it. `human_endorsed` is always false.

## Supported consumers

Use `bm claim compile` for a flat rule or a nested
`any(...)`, `all(...)` or `not(...)` expression. Graphs retain their logic
when rendered in [strict reports](report-compiler-v2.md), reviewed in the
[offline browser](report-browser.md), registered for impact, checked against
a signed cache or used in a blind review. For each blind case, observations
follow first visit order of unique predicates under its root. Operator
structure is disclosed. Outcomes, pass flags and witnesses stay private.

Advisory and observatory triage inspect every reachable dependency. They
cannot infer truth from overlap. The optional badge supports the original
public field allowlist and anonymous operator references. Counterexample
drafts record changed predicates, including false-to-true changes under
negation. A draft confers no endorsement. The frozen fragility tool remains
limited to flat inputs.
