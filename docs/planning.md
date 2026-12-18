# Which observation should we check next?

The same missing identifier can hold up several claims. A different blank cell may sit on a branch that has already failed. `bm gaps` tries both outcomes for each open predicate on the current evidence graph. It reports the affected claims, checks which gaps matter together and ranks candidate actions under your assumptions.

## Try a target dossier

Run from the checkout in a shell with `bm` installed. Use a fresh directory for each run. The [plan](../examples/planning/plan.json) and [costs](../examples/planning/policy.json) are synthetic. The study has 12 claims and 23 graph nodes.

```bash
work=$(mktemp -d)
cp examples/planning/*.json examples/planning/*.tsv examples/planning/*.txt "$work/"
bm lock --root "$work" --plan plan.json
cd "$work"
bm watch --locked biomount.lock --radar --html radar.html
bm gaps --locked biomount.lock --policy policy.json --out gaps.json --html gaps.html
bm gaps --locked biomount.lock --policy policy.json --verify gaps.json
```

Open `gaps.html`. The two columns for each check show the new claim state if the observation supports or refutes its predicate. The original lock stays unchanged.

| Check | Cost units | Expected resolved weight | Weighted information in bits |
| --- | ---: | ---: | ---: |
| Reconcile the archive identifier | 0 | 7.5 | 7.3113 |
| Adjudicate the disputed citation | 1 | 3 | 3 |
| Check independent measurement records | 4 | 2.5 | 2.3113 |
| Recover optional metadata | 0 | 0 | 0 |

The identifier settles `identity` and `dossier` in either direction. If it fails, `joint` also fails. With equal odds the expected weight is 4 + 3 + 0.5. The eligibility check already failed, so optional metadata cannot change `masked`. The least expensive set that settles all five open claims across the modeled outcomes costs five units. The first three actions happen to have the same order by information and by expected resolution per unit of cost.

## Check every missing adjustment in a real table

The [RNA exercise](../examples/planning/rna.py) reads all 982 rows from the pinned nf-core DESeq2 output. It leaves the 22 missing adjusted probabilities untouched. For each affected row it asks four illustrative questions about a reported positive effect with `padj < 0.05`. Three require a log2 fold change above 0.5, 1 or 2. The fourth requires a change above 1 and `baseMean > 100`.

```sh
python -m examples.planning.rna --out rna-review
bm lock --root rna-review --plan plan.json
bm gaps --locked rna-review/biomount.lock --html rna-review/gaps.html
```

Under these rules 15 of 88 claims are open. Seven missing fields could change at least one result. The other 15 fields sit behind failed effect conditions. `ENSMUSG00000023978` could settle four claims. `ENSMUSG00000056055` and `ENSMUSG00000025386` tie at three each. A direct table scan checks each score independently. The claims overlap, so these counts measure the number of review decisions affected. They provide no estimate of biological value, recoverability or sample size. Check the reason a value is unavailable before commissioning further work.

## Read or change the assumptions

- `weights` maps claim names to nonnegative priorities. A priority of zero removes a claim from the score. The shared plan still covers it.
- `actions` maps a node ID from the first report, or a one-based leaf reference such as `identity#1`, to a label, `kind` (`data`, `review` or `measurement`), `cost` and `p_support`. Reuse the same predicate to pay once. A conflicted merge of already definite inputs can be adjudicated at the merge node.
- Default priorities and costs are one. The default probability of support is 0.5. These are planning inputs. Estimate them independently for your project. The model assumes a check settles its predicate in one of two directions. It excludes inconclusive follow-ups, correlated outcomes and changes to known observations. `shared_selectors` flags multiple predicates reading the same field. Reconcile dependencies and physical costs before allocating resources.
- `top_by_resolution` puts useful free checks first, then prioritizes expected resolved weight per cost. `top_by_information` uses the sum of claim-weighted mutual information between the action outcome and each currently open root after all modeled actions. Shared claims can contribute to several scores. Adding those scores would double count information.
- `decision_changes` flags impacts on already settled claims. `inert_for` requires no effect in any enumerated context. `joint_only_for` needs another change to matter. `goals` lists inclusion-minimal sets that settle one claim for all outcomes of that set. `guaranteed_plan` covers every open claim and must also survive additional modeled checks. A conflicting merge can remain unresolved.
- Every reported single flip is exact. Joint search tries unchanged, supported and falsified for up to eight actions per claim within a shared two-million-node evaluation budget. It limits each shared-plan combination step to 1,024 candidates. `unsearched`, `bound_exceeded` and null information mark incomplete results. An oversized single-flip workload is rejected. Narrow the graph and rerun.

The output includes the lock, policy and plan digests. Recompute with `--verify` and supply an independently trusted `--expect-lock SHA256` when taking over a study. A plan proposes reviews. Only new evidence and a fresh lock can update the findings. A public session also supports `model.gaps(policy)` in Python and `evidence_gaps` in the [author MCP workspace](mcp-agent.md).

## Bind sources, artifacts and the manuscript

From the checkout, combine two independent format controls in one review. The human ClinVar site and the mouse expression rows test separate claims. The [source registry](../tests/upstream/sources.tsv) records hashes and licenses. The workflow label and revision below are declarations for a replay of precomputed data.

```bash
work=$(mktemp -d)
cp examples/planning/workflow/* "$work/"
cp tests/upstream/clinvar_20261208_papu.vcf.gz "$work/sites.vcf.gz"
cp tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv "$work/de.tsv"
bm lock --root "$work" --plan plan.json --workflow nf-core/differentialabundance \
  --revision control --params params.json
cd "$work"
bm lock --check
bm trace --locked biomount.lock
bm claim --locked biomount.lock --out proof
bm verify --locked biomount.lock --verify proof
bm watch --locked biomount.lock --radar
bm gaps --locked biomount.lock --out gaps.json
bm publish --locked biomount.lock --out crate
bm publish --locked biomount.lock --verify crate
```

The [recipe](../examples/planning/workflow/plan.json) links figure 1 to `ENSMUSG00000076613`. Its reported values pass. The site identifier also passes. The adjusted probability for `ENSMUSG00000023978` is missing, leaving one open claim. `publish` creates a local review package. See [Nextflow](workflows.md#seal-a-plan-after-a-successful-run) for capture at completion.

Keep the single v2 `biomount.lock`, hidden `.biomount` archive and original files together. Paths in a recipe and `--params` are relative to `--root`. Replay rechecks those bytes, filters, families, expressions, selected references and manuscript bindings. Use a fresh directory and `before` for the next edition. Existing single-table and snapshot locks retain their original readers.

### Write a recipe

Choose a name, `tables` and `claims`. Private capture is the default. Use `"public": true` only for reviewed, shareable data. A public receipt may contain raw readings, record identifiers, family values and manuscript references. Private locks block gap exports and public receipts.

| Declaration | Meaning |
| --- | --- |
| `role`, `path`, `key` | A `source` or `artifact` with a unique row key. Supply TSV or CSV summaries, including exports from other analysis tools. |
| `before`, `where`, `identity` | Optional earlier file, row filters and stable identity columns. Omit `before` to reuse the same bytes for both editions. |
| `assembly`, `key: allele` | Site-only VCF or gzip VCF projected to allele, ID, QUAL and FILTER on GRCh37 or GRCh38. Public input rejects sample columns. Split multiallelic records and normalize upstream. |
| `check_bh`, `family` | Provide `pvalue` and `padj` plus a file with one tested identifier per line. Both tables must match the declared family. An omitted test also missing from the declaration requires independent source review. |
| `claims` | Use `[table, row, column]` selectors inside comparisons, inclusive `between`, string `in`, `labels`, `all`, `any`, `not` and evidence `merge`. See the target dossier for exact argument order. |
| `posterior`, `meta`, `agreement`, `loo` | Independent supplied Bayes factors and prior, inverse-variance fixed effects with I-squared, strict sign agreement and supplied leave-one-out summaries. The originating analysis must justify independence and omission coverage. |
| `paper`, `bindings` | Supply both. Each entry names a claim, one-based line, cited row identifier and output label. The line and the claim must both refer to that record. |

Start from a [reviewed template](claim-packs.md#generate-a-linked-plan) or adapt the examples. The session reader limits graphs to 4,096 nodes, 16,384 edges, depth 64 and 2,048 paired claims. A gap report or a full graph statement must fit in 4 MiB. The source reader caps an individual object at 64 MiB and archived data at 256 MiB.

## Replay with Rust and WebAssembly

Build the [local verifier](browser-review.md#rebuild-and-test). On a trusted host, add `--native /absolute/path/to/decision.so` to a session command such as `bm gaps`. This loads executable code. Choose the library independently of all supplied evidence. Python still extracts the data and runs the planner. Rust independently checks the typed readings, four-valued graph and single-action scenarios. Native and browser replay both build the baseline graph once and apply changed premise states as an atomic batch. The wheel runs without a native extension.

The Rust CLI accepts a topologically ordered graph with `--graph`. The following probe produces `0 2 2 3 2` on separate lines. The last read confirms the hypothetical change was undone. States 0 through 3 mean undetermined, supported, falsified and conflicted.

```sh
printf 'leaf 0\nleaf 2\nmerge 0 1\nprobe 0 1 2\nread 2\n' | \
  rust/claim-engine/target/release/biomount-claim-engine --graph
```

`--benchmark-graph` reports synthetic build and propagation timings separately, including the number of nodes visited and a comparison with a full scan. Only changed nodes and their dependents are reevaluated in the resident graph. End-to-end replay includes reading sources, validating receipts and computing the plan.
