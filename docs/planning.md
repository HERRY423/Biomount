# Which observation should we check next?

Before an agent requests another data source, ask two questions. Does a previous decision already answer this question? If a measurement is missing, could the result actually change a decision? `bm triage` answers both for a locked study. `bm gaps` shows the counterfactuals behind the ranking.

The cache and preflight features below require the current checkout. Install it in a fresh environment with `python -m pip install -e .`. The published 0.4.0 wheel predates these commands.

## Try a preflight

Run this from the checkout. The [ten claims](../examples/planning/preflight/plan.json), [measurements](../examples/planning/preflight/measured.tsv), [model output](../examples/planning/preflight/predicted.tsv) and [costs](../examples/planning/preflight/policy.json) are synthetic. All commands work offline after installation.

```bash
work=$(mktemp -d)
cp examples/planning/preflight/* "$work/"
cd "$work"
bm lock --root . --plan plan.json > sealed.json
LOCK=$(python -c 'import json; print(json.load(open("sealed.json"))["sha256"])')
bm triage --locked biomount.lock --expect-lock "$LOCK" --policy policy.json \
  --cache evidence.sqlite --out first.json
PIN=$(python -c 'import json; print(json.load(open("first.json"))["snapshot_sha256"])')
bm triage --cache evidence.sqlite --snapshot "$PIN" --expect-lock "$LOCK" --query query.json
bm triage --cache evidence.sqlite --snapshot "$PIN" --expect-lock "$LOCK" --query negative.json
bm triage --cache evidence.sqlite --snapshot "$PIN" --policy policy.json --limit 2 --budget 300
bm gaps --locked biomount.lock --policy policy.json --html gaps.html --out gaps.json
bm gaps --locked biomount.lock --policy policy.json --verify gaps.json
```

| Result in `first.json` | What to do |
| --- | --- |
| `skip_settled` · 3 claims | Reuse the decisions for this edition. |
| `skip_inert` · 1 action | Skip the missing score on the failed branch. |
| `conflicts` · 1 claim | Send both polarity witnesses for adjudication. Lines 9 and 10 of `measured.tsv` report +1 and −1. |
| `review` · 1 entry | Keep this same dispute outside the automatic work queue. |
| `proceed` · 1 action | Look up the independent score. It offers one decision bit for 100 modeled tokens. |
| `defer` · 3 actions | Revisit after the next observation or a budget change. |

Counts mix claims and actions. A conflict can also require review. By default the list takes the highest scoring 10% of eligible actions, rounded up. With two slots and 300 tokens the example chooses the independent score and the two-record panel together. The 0.99 simulation prior leaves about 0.081 bits of uncertainty about the predicted score. Its experimental claim stays `undetermined`.

Each proposed check includes `targets`. The first example points to the `score` field of `DEMO:5` in `measured`. The panel has two targets and one price. Repeated thresholds on the same measurement share one target. Use each target's `source_sha256`, key and field to find the original record. For a projected conflict, `locations` carries both the source and projection digests. The line and receipt in `observations` refer to the archived projection.

For a conflict, inspect `witness_relation` before counting sources. The demo has `distinct_readings`. A single ClinVar aggregate conflict label supplies both polarities from the same field and is marked `same_readings`. Recovering the individual submissions requires a separate review. Larger proofs may also have `overlapping_readings`.

The host decides whether to run a check. No provider, model or ordering service is called. Stop on an error. Treat `review`, `defer`, a cache miss and a truncated section as unresolved. Recompute after adding evidence. The list is a greedy ranking under the current priors, so several selected actions may still have overlapping benefits.

## Reuse a frozen edition

Keep both digests outside the SQLite file. A recipient needs a trusted snapshot pin. Supply the trusted lock digest as well to bind the snapshot to the intended study. The demo obtains both locally because the same person created the data. A pin supplied by the cache itself cannot establish its own trust.

- **L1** checks a typed predicate on the same entity, field and edition. The key binds the evaluator, raw source context and canonical comparison. A verified Merkle path binds the field to the snapshot. The answer carries the original receipt and predicate IDs.
- **L2** checks the strongest upper and lower bounds. The [compound query](../examples/planning/preflight/query.json) follows from `padj < 0.001` and `log2fc > 2`. The [reverse example](../examples/planning/preflight/negative.json) follows from a failed `padj < 0.05`. At equal cutoffs, `x <= a` leaves `x < a` undecided. Missing, disputed and retracted evidence cannot provide a numeric implication.
- **L3** compares authenticated pages of 64 truth states and updates only changed leaves and their reverse dependencies. Opening a new index still rechecks raw bytes, identities, source declarations and lock contents. Unchanged rows receive fresh edition receipts. An unchanged verdict can accompany different source bytes.

A query is `[operator, [table, row, column], literal]`. Use a linked table name or a session handle such as `@e1`. Tool results use a handle followed by path components. Compose predicates with `all`, `any`, `not` and `merge`. Every input must have a definite answer for a `skip`. A frozen query never reaches back into a source directory. Live verification and signing continue to reconstruct the original evidence.

For a worker that will query many different entities in one snapshot, call `cache.preload(pin, expect_lock=lock)` once. This verifies the entire field index against the pinned Merkle root, checks each proof and loads the numeric bounds into Rust when enabled. Subsequent queries check the SQLite generation and reuse the verified fields in memory. A database write invalidates that copy. Queries then return to on-demand verification until the next preload.

Preloading trades setup time and memory for lower latency across entities. It covers one index with up to 65,536 fields and 64 MiB of encoded field data. Decoded objects require more memory. Ordinary lookups use a small working set and have no preload requirement.

For a second edition pass `--previous "$PIN"` when indexing its new lock in the same cache. A long-running Python worker can retain the graph between trusted snapshots.

```python
import biomount as bm

with bm.evidence_cache("evidence.sqlite", readonly=True) as cache:
    with cache.watch(first_pin, expect_lock=first_lock) as watch:
        delta = watch.advance(next_pin, expect_lock=next_lock)
        print(delta["visited"], delta["events"])
    answer = cache.query(next_pin, ["<", ["measured", "DEMO:1", "padj"], 0.05])
    selected = cache.triage(next_pin, policy, limit=2, budget=300)
```

Start a fresh watch if the study name, graph, source selectors, assembly or evidence roles change. A local cache contains the public observations needed for planning. Protect its directory, keep original inputs and rebuild a damaged index from the trusted lock. New locks use a versioned evaluator and executable conformance vectors. The reader digest binds that contract. Known historical readers still require byte-for-byte reconstruction of their original lock.

## Give an agent two read-only tools

```sh
bm serve --evidence-cache evidence.sqlite --expect-snapshot "$PIN" --expect-lock "$LOCK"
```

This stdio workspace exposes only `evidence_query` and `evidence_triage`. Call the first with `{"expression":["<",["measured","DEMO:1","padj"],0.05]}` and the second with `{"limit":1}`. Pass the contents of `policy.json` in the optional `policy` property for the demo costs. The client receives a short text summary and structured details with the pins. Paths, executables and edition selection belong to the host. Use an independent [receiver](agent-handoff.md) to authorize a handoff.

Triage previews up to ten entries per section. For each name in `truncated`, pass its `next_pages` entry as `cursor` with the same policy and budget. Append only that section and continue until it has no next page. Other arrays on continuation pages are empty. The counts, selection limit and cost apply once to the entire plan. Never sum costs across pages. If one witness exceeds the response limit, inspect the full local CLI result.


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

The identifier settles `identity` and `dossier` in either direction. If it fails, `joint` also fails. With equal odds the expected weight is 4 + 3 + 0.5. The eligibility check already failed, so optional metadata cannot change `masked`. The least expensive set that settles all five open claims across the modeled outcomes costs five units. Adjudication stays in the review queue. The archive identifier and independent measurement are eligible for the value ranking.

## Check every missing adjustment in a real table

The [RNA exercise](../examples/planning/rna.py) reads all 982 rows from the pinned nf-core DESeq2 output. It leaves the 22 missing adjusted probabilities untouched. For each affected row it asks four illustrative questions about a reported positive effect with `padj < 0.05`. Three require a log2 fold change above 0.5, 1 or 2. The fourth requires a change above 1 and `baseMean > 100`.

```sh
python -m examples.planning.rna --out rna-review
bm lock --root rna-review --plan plan.json
bm gaps --locked rna-review/biomount.lock --html rna-review/gaps.html
bm triage --locked rna-review/biomount.lock --limit 22
```

Under these rules 15 of 88 claims are open. Seven missing fields could change at least one result. The other 15 fields sit behind failed effect conditions. `ENSMUSG00000023978` could settle four claims. `ENSMUSG00000056055` and `ENSMUSG00000025386` tie at three each. A direct table scan checks each score independently. The claims overlap, so these counts measure the number of review decisions affected. They provide no estimate of biological value, recoverability or sample size. In this table the seven potentially useful rows also lack a raw p-value. Triage holds all seven for review and skips the 15 inert fields. These missing values alone cannot identify a Cook’s distance outlier. Review upstream diagnostics before commissioning further work.

## Read or change the assumptions

A physical action represents a measurement. Duplicate predicates, alternate column names that resolve to the same field and different thresholds on the same reading share one cost. The raw source and row filters matter, even when two projections contain identical bytes. The `members`, `outcomes` and `probabilities` arrays give the complete model for each action.

- `weights` maps claim names to nonnegative priorities. Weight zero removes the score contribution while retaining the claim in the shared plan.
- `actions` maps a node ID, a one-based leaf reference such as `identity#1`, or a declared group name to a `label`, `cost` and `kind` (`data`, `review` or `measurement`). Set `cost_unit` to `tokens`, `usd` or `units` for the whole policy. Free checks with positive gain come first.
- Costs and priorities default to one. Feasible outcome vectors start with equal probability. Set `p_support` on a single binary test or supply `probabilities` in the displayed outcome order. A single binary adjudication assumes a conclusive result. To allow an unusable measurement, set `p_no_result` on its action. The other probabilities then apply when data arrive. For a joint panel use `null` in the outcome table instead.
- For a shared assay or linkage block, provide all `members` and the feasible joint `outcomes` in `groups`. Each outcome contains `states` in member order and `p`. A `null` outcome leaves that measurement unchanged. Include this case when a shared observation can be inconclusive. See the [panel example](../examples/planning/preflight/policy.json). Probabilities must sum to one. Zero-probability outcomes still participate in logical guarantees. An action cannot split a measurement or give a stricter threshold a positive result while denying a weaker one.
- Use `evidence_type` to distinguish `observational`, `experimental` and `in_silico_prior` tables. Attach a prior with `priors` in the recipe or `s.prior("claim#1", simulation["A"].probability, model="release-1")` in a session. A model probability changes expected gain only. A prior cannot be a predicate input, create a support bit or be rebound as a measured copy of the same source. The author remains responsible for the source classification and calibration. A policy-only `prior` needs `type: in_silico_prior`, `model` and `probabilities`.

### What the numbers mean

`information_bits` sums weighted per-claim information for comparison with earlier plans. `decision_bits` measures how much the action tells us about the **joint outcome** of its affected open claims, assuming all modeled actions eventually return. With equal weights this is mutual information in bits. With priorities 4 and 1 the utility is three times the gain for the higher priority claim plus the gain for both claims together. Repeating an identical decision adds no gain. Two nested thresholds with three equally probable outcomes give at most log₂(3) ≈ 1.585 bits.

The ranking conditions on which fields returned usable results. The `no_result_for` array records missing measurements for each outcome. For a binary check with `p_support` of 0.5 and `p_no_result` of 0.5, the probabilities are 0.25, 0.25 and 0.5. The raw outcome has 1.5 bits of entropy. Only 0.5 bits help distinguish the available answers. Failed checks keep their full cost and cannot guarantee resolution.

`top_by_value` ranks eligible actions by decision bits per cost. `top_by_information` omits the cost division. `top_by_resolution` is a separate, theoretical comparison by expected resolved weight per cost and can include a disputed reading. Only `proceed` applies the budget and screening rules.

- `inert_for` means that changing the action cannot alter the named root in **any** modeled context, including other checks staying unresolved. A `joint_only` action can matter after a second observation. Zero individual information alone never proves irrelevance.
- `goals` lists minimum-by-inclusion checks that guarantee a definite verdict when exactly those checks return. `guaranteed_plan` minimizes shared cost and also considers every superset. This distinction matters when adjudicating a conflict could reopen a decision. The mathematical minimum can include checks that still need human review.
- An ordered decision diagram keeps related measurements together and shares equivalent branches. A forward and reverse pass computes all individual action marginals. Structural limits bound graph expansions and the 1,024-candidate cover frontier. A deterministic stratified estimate, a single-action result, an unknown guarantee or a joint information lower bound is labeled explicitly. Uncertain sensitivities and incomplete joint scores require review. A sampled no-op never authorizes a skip.

The structure matters as much as the number of inputs. For a two-level conjunction of disjunctions or its dual, the planner can sometimes prove in advance that the exact diagram cannot fit. It looks for disjoint clauses crossing the middle of the action order. If every other clause can still be neutralized, each selected pair can expose three independent prefix states to the remaining inputs. Eleven such pairs require at least 177,147 distinct residual functions in that order. If the proof fails, the ordinary exact construction still runs.

When the exact budget runs out, the planner evaluates individual interventions and up to 4,096 joint draws in parallel using separate bit sets for support and refutation. Each draw respects grouped outcomes. Isolated interventions remain exact. Estimated sensitivities stay out of the automatic queue even if every sampled outcome agrees.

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
| `assembly`, `key: allele` | Site-only VCF or gzip VCF on GRCh37 or GRCh38. Use normalized alleles and explicit site or annotation fields. Public input rejects sample columns. |
| `check_bh`, `family` | Provide `pvalue` and `padj` plus a file with one tested identifier per line. Both tables must match the declared family. An omitted test also missing from the declaration requires independent source review. |
| `claims` | Use `[table, row, column]` selectors inside comparisons, inclusive `between`, string `in`, `labels`, `all`, `any`, `not` and evidence `merge`. See the target dossier for exact argument order. |
| `posterior`, `meta`, `agreement`, `loo` | Independent supplied Bayes factors and prior, inverse-variance fixed effects with I-squared, strict sign agreement and supplied leave-one-out summaries. The originating analysis must justify independence and omission coverage. |
| `paper`, `bindings` | Supply both. Each entry names a claim, one-based line, cited row identifier and output label. The line and the claim must both refer to that record. |

### Select fields from large sources

`bm lock --plan` automatically projects large delimited files, columnar tables, VCF and feature metadata. Set `"project": true` to project a smaller TSV or CSV. The reader preserves the key, selected fields, identity and filter columns, and `pvalue` when checking an available `padj` column. A receipt line identifies the compact table. Recover the original record with the source digest, key and column. The initial read and live replay hash the source before and after selection. The frozen cache needs neither scan.

| Local input | Table settings |
| --- | --- |
| TSV or CSV | Stream rows by explicit keys. Use a complete tested family for `check_bh`. Subset-only BH verification is rejected. |
| Parquet, Arrow IPC or Feather | Install `.[columnar]`. Use `"engine": "arrow"` for memory-mapped batches or `"engine": "duckdb"` for a local join on registered Arrow data. Decompression and the selected output can allocate memory. |
| Site-only VCF | Select raw `INFO` or a declared tag such as `INFO.AF`, `INFO.CLNSIG` or `INFO.CSQ.SYMBOL`. Number=A and Number=R respect the ALT index. Ambiguous allele assignments fail. For indexed BGZF install `.[tabix]`, keep the adjacent `.tbi` and set `"tabix": true`. Both digests enter the lock. |
| H5AD or Zarr | Install `.[omics]`. Select feature annotations under `var` using the index name or `_index`. The reader leaves `obs` and `X` closed. A local Zarr directory is pinned through its file manifest. |
| Lamin artifact | Use a versioned `lamin://owner/instance/artifact/UID` as `path`. In the same declaration set `"local": {"lamin://owner/instance/artifact/UID": {"path": "table.parquet", "sha256": "…"}}`. Provide the actual 64-digit digest. Resolve the artifact outside Biomount and stage it inside the study. |

Start from a [reviewed template](claim-packs.md#generate-a-linked-plan) or adapt the examples. Planning sessions allow 65,536 nodes, 262,144 edges, depth 64 and 32,768 claims within the lock, fact and expanded-dependency budgets. Selected data still fit in 64 MiB per archived object and 256 MiB per study. The unprojected Python `bind_table` API archives the full input. Use the linked plan for large files. Portable graph receipts retain 4,096 nodes, 16,384 edges and 2,048 paired claims. Split large reports or receipts into smaller studies before export.

## Replay with Rust and WebAssembly

Build the [local verifier](browser-review.md#rebuild-and-test). On a trusted host, add `--native /absolute/path/to/decision.so` to a session command such as `bm gaps`. This loads executable code. Choose the library independently of all supplied evidence. Rust executes the resident four-valued graph, indexed interval implications and single-root factor marginals. Python extracts the data, constructs factors, combines correlated decision vectors and manages the SQLite store. Omit the flag to use the Python implementation. Native and browser replay both build the baseline graph once and apply changed premise states as an atomic batch. The wheel runs without a native extension.

The Rust CLI accepts a topologically ordered graph with `--graph`. The following probe produces `0 2 2 3 2` on separate lines. The last read confirms the hypothetical change was undone. States 0 through 3 mean undetermined, supported, falsified and conflicted.

```sh
printf 'leaf 0\nleaf 2\nmerge 0 1\nprobe 0 1 2\nread 2\n' | \
  rust/claim-engine/target/release/biomount-claim-engine --graph
```

`--benchmark-graph` reports synthetic build and propagation timings separately, including the number of nodes visited and a comparison with a full scan. Only changed nodes and their dependents are reevaluated in the resident graph. End-to-end replay includes reading sources, validating receipts and computing the plan.


## Reproduce the measurements

Run `python -m benchmarks.preflight --cli` from the checkout. Add `--native /trusted/path/to/decision.so` to exercise Rust and `--large-files` with the columnar extra installed to generate million-row control tables in a temporary directory. The benchmark moves both synthetic study archives before testing read-only hits. It checks all 128 action gains and compares incremental and fresh snapshot digests.

Two controls use frozen public records. The [aggregate label panel](../examples/discovery/panel.py) compares a resident watch with the full paired replay, checks all 1,059 exact lookups and reassembles paged preflight results. The [RNA table](../examples/planning/rna.py) tests 982 printed adjustments against three cutoffs. Given only the proof of `padj < 0.001`, four rows imply support at 0.05 and 956 imply refutation at 0.0001. Every other changed-threshold query must miss. The 22 absent values remain open. These controls test logic and data handling. They do not validate a biological hypothesis.

First lookups, warm medians, process startup and index writes are reported separately. A synthetic token cost is a policy input. Measure actual calls, billed usage and outcomes in your host before making a savings claim.

For the nf-core control, `three_passes_including_setup` times three scans of the 982 entity IDs, one per cutoff, with the database already built. Each measurement includes opening a read-only connection, any preload, validating all 2,946 answers, hashing their proofs and closing the connection. The second pair of measurements reverses the order. All four runs must give the same proof digest.

Compare `L1` and `L2` for repeated queries with `L1_distinct_entities` and `L2_distinct_entities` for fresh field proofs. The `preload` section reports setup time and the same distinct-entity workload with an in-memory index. The benchmark compares each returned derivation digest with its on-demand counterpart. Try `--size 10000 --changed-percent 5 --spread` to scatter updates across the table. More pages may need inspection even though graph propagation stays local. For a short planning loop keep the MCP process or Python cache open.
