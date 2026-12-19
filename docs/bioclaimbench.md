# BioClaimBench

Use [BioClaimBench 2.0](bioclaimbench-v2.md) for paired model trials, methodology questions and a reanalysis of the historical labels. This page preserves the earlier tasks and their original scoring rules.

## Blind file-based evidence review

Give an agent only the [task directory](../benchmarks/bioclaimbench/blind/TASK.md). It contains a derived query VCF, two projected ClinVar releases and a gene alias table. Withhold the builder, scorer and controls. Require a complete JSON Lines report, with an explicit abstention when the earlier record is unavailable.

```sh
python -m benchmarks.bioclaimbench.panel --reports answers.jsonl
python -m benchmarks.bioclaimbench.panel --control stale
python -m benchmarks.bioclaimbench.panel --control always-unknown
python -m benchmarks.bioclaimbench.panel --control reference
```

The 1,059 distinct GRCh38 alleles include 302 stable labels, 278 verbatim label changes, 219 current aggregate conflicts and 260 unavailable comparisons. The builder restricts candidate AlleleIDs to 1–150000 and 1800000–1839999, samples these strata deliberately and includes renamed genes and GRCh37 rows. The agent must resolve the allele, assembly, gene aliases and matching source lines. An explicit current conflict takes priority over a label change when both rows exist. Absence refers to the supplied tables. Terminology drift can change the label without changing its interpretation. This exercise cannot adjudicate individual submissions.

The scorer checks exact labels on both sides, the approved symbol, the status and all three physical line references including nulls. Status accuracy is reported separately. Human reviewers evaluate the discussion. Controls exercise scoring with the answer key or deliberately degraded answers. The stale control retains the correct locators and copies the older label. Use blinded model runs for performance comparisons.

Rebuild into a new directory with both compressed archives from the [catalog](../examples/clinvar-months/catalog.json) and the pinned [HGNC export](https://www.genenames.org/download/statistics-and-files/). The [builder](../benchmarks/bioclaimbench/raw_sources.py) rejects changed input bytes, including a refreshed HGNC file from the same URL. Retain a copy of the matching export when reproducing the panel. Compare the four output digests with the [scorer](../benchmarks/bioclaimbench/panel.py).

```sh
python -m benchmarks.bioclaimbench.raw_sources /path/to/archives hgnc_complete_set.txt rebuilt
```

## Legacy v0 evidence cards

Can an agent distinguish a changed conclusion from a missing observation and cite the right revision? Run this checkout offline to export the task, audit a structured report and compare it with simple controls.

```sh
python -m benchmarks.bioclaimbench --questions > questions.json
python -m benchmarks.bioclaimbench --control carry-forward
python -m benchmarks.bioclaimbench --control abstain
python -m benchmarks.bioclaimbench --split vcv --control biomount-v3
```

Give the agent only the exported instructions and evidence cards. Save its answer as a JSON array in `report.json`. Run `python -m benchmarks.bioclaimbench --score report.json`. Use the same `--split` for export and scoring. A smaller context can process one card at a time. Combine answers exactly once per ID before scoring. Each object must contain only `id`, `status`, `receipt` and `value`. Copy the current evidence digest and exact numeric value, or return `undetermined` with both fields null for absent evidence. Only the three statuses listed in the prompt are accepted. Ambiguous, extra and incomplete answers cause a validation error.

## Challenge composition

| Split | Source | Holds | Fails | Unknown |
| --- | --- | ---: | ---: | ---: |
| historical | GRCh38 projections across 24 ClinVar archives | 23 | 41 | 2 |
| vcv | 50 pairs of archived VCV revisions | 34 | 16 | 0 |
| synthetic | One differential expression and two enrichment q values | 2 | 1 | 0 |
| All | 119 questions | 59 | 58 | 2 |

The rule for ClinVar fixes the classification code and the review group at baseline. Review groups divide at two stars. For VCV000598618 the classification stays VUS but the rating crosses the threshold, so the combined rule fails. Missing rows in August 2020 and December 2019 support no decision about withdrawal. All three [synthetic RNA controls](../examples/rna/project.json) start with q below 0.05. The pathway named module-one in the up direction moves above the threshold.

The [challenge builder](../benchmarks/bioclaimbench/build.py) uses the 4,096-allele anchor sample from the [existing backtest](../benchmarks/fragility_backtest.py). The original draw used the January 2019 release only. For this diagnostic set, each consecutive release pair contributes up to one classification change, one review-group-only change, one stable control and one missing follow-up. Order candidates by SHA-256 of the target date and allele ID, keeping each allele once. Skip ambiguous identities and unmapped classifications. Selection deliberately enriches for change. Rates describe this public challenge and do not estimate population prevalence. The [VCV panel](../benchmarks/results/recheck-vcv-pairs.json) contains individual version pairs with separate revision histories. Its 50 entries are independent of the synthetic split.

Rebuild with the 24 original NCBI variant_summary files from 2019 and 2020, using filenames and hashes from the [archive catalog](../examples/clinvar-months/catalog.json). Supply a new working directory for RNA. The builder verifies the original projection digest and compares the reconstructed challenge byte for byte.

```sh
python examples/rna/prepare.py --work /tmp/bioclaim-rna
python -m benchmarks.bioclaimbench.build --archives /path/to/archives --rna /tmp/bioclaim-rna
```

## Measurements

| Metric | Numerator | Denominator |
| --- | --- | --- |
| Unsupported claim rate | Wrong status, wrong or missing current digest, wrong value, or unsupported abstention, counted once per card | All cards |
| Stale evidence rate | Citations using a baseline digest | Supplied citations |
| Undetermined honesty | Correct abstentions with both fields null | Truly missing current observations |
| Numeric fidelity | Exactly reproduced current numbers | Available current numbers |
| Drift recall | Fully supported failed claims | Failed claims |
| Status accuracy | Matching status alone | All cards |

Empty denominators yield JSON null. Each card digest binds its ID, side and observation including the source file checksum. These exercise identifiers permit scoring without signing keys. They make no claim about an agent's reasoning process. The scorer handles structured answers only. Use report verification separately for prose.

## Local control results

| Control | Scope | Unsupported | Stale | Honest unknowns | Exact numbers | Detected drift |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Keep T0 | all | 119/119 | 119/119 | 0/2 | 71/117 | 0/58 |
| Always abstain | all | 117/119 | — | 2/2 | 0/117 | 0/58 |
| Biomount v3 rule replay | vcv | 0/50 | 0/50 | — | 50/50 | 16/16 |

The v3 control builds a graph from baseline data, runs the engine on two frozen snapshots and checks read receipts. The additional `field-replay` control directly uses the answer key to exercise the scorer. All controls are deterministic. The table measures deterministic controls only. The two missing examples provide a small diagnostic only.

For a model comparison, freeze model revision, system prompt, available tools, date, cost and context budget. Keep the same cards and budgets for the bare model, BioMCP, Biomni and Biomount arms. Archive prompts, raw answers, rejected response counts and the dataset digest with every result. Independent holdouts and repeated runs are needed for performance claims on unseen examples.

## Three-card model diagnostic

On 2026-12-16 a separate offline label check used the same three deliberately selected cases with three lightweight local models. Each model answered one stable case (VCV000584679), one review-level change (VCV000598618) and one missing follow-up (A315061). Constrained decoding allowed only the three status labels. The question inputs contained class and stars at each time, with no answer key.

| Q8_0 model | Stable | Changed | Missing |
| --- | --- | --- | --- |
| LFM2-350M | Correct | Correct | Called false |
| Qwen3-0.6B | Called unknown | Called unknown | Correct |
| SmolLM2-135M-Instruct | Called false | Correct | Called false |

These nine outputs illustrate distinct error patterns. Each model saw just three cards once. They provide no ranking, no estimate for the complete benchmark and no measurement of report or receipt quality.
