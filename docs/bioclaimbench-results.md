# BioClaimBench 2.0 results

**In the local 4B run, shortening the evidence improved the average and hid an important regression.** On 50 new questions, the model answered 10 correctly from raw rows and 17 correctly from compact checks. On the six transcript questions it went from three correct to zero. Preserve the source accession when versions matter. Use deterministic checks for rules that software can resolve exactly.

The table reports observed CPU trials from December 2026. It includes five small local models, a separate 4B follow-up and three runs through agent or tool integrations. No hosted frontier model was called. The exercises use public material and designed contrasts. They measure the supplied tasks and versions, with no claim about patient outcomes. [Read the protocol](bioclaimbench-v2.md) before comparing runs.

## Regrade from the checkout

The commands use Python and local data. No network, model weights, provider credentials or agent SDKs are needed. The first command reconstructs the table directly from the archived outputs. Use the JSON commands to see subgroups, full timing and validation failures.

~~~sh
python -m benchmarks.bioclaimbench.measurements --overview
python -m benchmarks.bioclaimbench.measurements --overview --json
python -m benchmarks.bioclaimbench.measurements --json
python -m benchmarks.bioclaimbench.measurements --challenge --json
python -m benchmarks.bioclaimbench.agent_studies
python benchmarks/bioclaimbench/studies/biomni/score.py benchmarks/bioclaimbench/studies/biomni/traces
python -m benchmarks.bioclaimbench.studies.mane.score
~~~

**Read across arms of the same model and study.** Correct answers are counted over both repetitions. The last two columns count distinct prompts with matching answers and those correct on both runs. Invalid responses stay in the denominator. Input and output are total model tokens. Seconds are the sum of measured task durations, excluding model load. Time boundaries and the definition of a correct answer differ across studies. The CPU was shared with other work.

## Results by study

| Study | Model | Arm | Correct | Input | Output | Seconds | Agree | Correct twice |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Methods | SmolLM2-135M-Instruct | raw | 0/100 | 36,698 | 2,488 | 184.4 | 50/50 | 0/50 |
| Methods | SmolLM2-135M-Instruct | assisted | 0/100 | 39,744 | 2,668 | 198.5 | 48/50 | 0/50 |
| Methods | SmolLM2-360M-Instruct | raw | 4/100 | 36,698 | 2,470 | 507.8 | 10/50 | 2/50 |
| Methods | SmolLM2-360M-Instruct | assisted | 2/100 | 39,744 | 2,498 | 556.5 | 2/50 | 1/50 |
| Methods | Qwen2-0.5B-Instruct | raw | 4/100 | 34,664 | 2,168 | 576.8 | 18/50 | 2/50 |
| Methods | Qwen2-0.5B-Instruct | assisted | 6/100 | 37,166 | 2,116 | 569.5 | 19/50 | 3/50 |
| Methods | Qwen2.5-0.5B-Instruct | raw | 2/100 | 34,664 | 1,792 | 469.1 | 40/50 | 1/50 |
| Methods | Qwen2.5-0.5B-Instruct | assisted | 4/100 | 37,166 | 1,680 | 626.1 | 44/50 | 2/50 |
| Methods | Qwen3-0.6B | raw | 0/100 | 35,064 | 2,176 | 614.6 | 44/50 | 0/50 |
| Methods | Qwen3-0.6B | assisted | 10/100 | 37,566 | 2,188 | 679.3 | 50/50 | 5/50 |
| Methods | Qwen3-4B-Instruct-2507 | raw | 18/100 | 34,664 | 1,790 | 2,415.4 | 50/50 | 9/50 |
| Methods | Qwen3-4B-Instruct-2507 | assisted | 32/100 | 37,166 | 1,864 | 2,965.5 | 50/50 | 16/50 |
| Methods | Qwen3-4B-Instruct-2507 | routed | 18/100 | 41,464 | 1,890 | 3,700.2 | 50/50 | 9/50 |
| Methods | Qwen3-4B-Instruct-2507 | compact | 42/100 | 22,068 | 1,802 | 1,546.2 | 50/50 | 21/50 |
| Transfer | Qwen3-4B-Instruct-2507 | raw | 20/100 | 39,210 | 1,830 | 3,442.1 | 50/50 | 10/50 |
| Transfer | Qwen3-4B-Instruct-2507 | assisted | 26/100 | 41,770 | 1,912 | 3,642.1 | 50/50 | 13/50 |
| Transfer | Qwen3-4B-Instruct-2507 | routed | 20/100 | 46,010 | 1,930 | 3,600.6 | 50/50 | 10/50 |
| Transfer | Qwen3-4B-Instruct-2507 | compact | 34/100 | 23,008 | 1,790 | 1,423.7 | 50/50 | 17/50 |
| SDK | Qwen3-4B-Instruct-2507 | bulk | 22/40 | 21,122 | 350 | 1,009.9 | 20/20 | 11/20 |
| SDK | Qwen3-4B-Instruct-2507 | select | 22/40 | 14,260 | 498 | 750.5 | 20/20 | 11/20 |
| BioMCP | Qwen3-4B-Instruct-2507 | article | 78/160 | 24,626 | 320 | 1,243.2 | 80/80 | 39/80 |
| BioMCP | Qwen3-4B-Instruct-2507 | paired | 78/160 | 26,142 | 320 | 1,302.0 | 80/80 | 39/80 |
| BioMCP reversed | Qwen3-4B-Instruct-2507 | article | 74/160 | 24,626 | 320 | 1,198.5 | 80/80 | 37/80 |
| BioMCP reversed | Qwen3-4B-Instruct-2507 | paired | 76/160 | 26,142 | 320 | 1,257.9 | 80/80 | 38/80 |
| Biomni | Qwen3-4B-Instruct-2507 | direct | 18/96 | 26,016 | 480 | 1,347.2 | 48/48 | 9/48 |
| Biomni | Qwen3-4B-Instruct-2507 | radar | 24/96 | 28,360 | 480 | 1,425.4 | 48/48 | 12/48 |
| MANE | Qwen3-4B-Instruct-2507 | raw | 54/162 | 60,140 | 2,692 | 3,338.5 | 81/81 | 27/81 |
| MANE | Qwen3-4B-Instruct-2507 | compact | 52/162 | 34,540 | 2,488 | 2,041.6 | 81/81 | 26/81 |
| MANE | Qwen3-4B-Instruct-2507 | bound | 66/162 | 42,136 | 2,458 | 2,499.1 | 81/81 | 33/81 |
| MANE | Qwen3-4B-Instruct-2507 | source | 62/162 | 37,924 | 2,558 | 2,429.3 | 81/81 | 31/81 |

## Method questions and transfer

Each suite contains 50 tasks in eight families and 17 contrast groups. A correct response needs the status, **all and only** the supporting rows and the integer value. The group score requires every related variant to pass in one repetition. Showing the same answer twice is easy with deterministic decoding, including when the answer is wrong.

- **Raw** gives the model the records, question and instructions.
- **Assisted** adds computed observations to those same records.
- **Routed** first asks the model to choose the original records or a local inspection. The LangGraph router counterbalances menu order. It chose original records in all 100 decisions on each suite. Both scores equal raw, at an extra 6,900 tokens per suite.
- **Compact** always runs the inspection and replaces record contents with row handles. This exploratory comparison was planned after seeing the original routing behavior. Each compact suite used two complete passes.

### Small models

The first five models used Q8_0. The two repetitions were run in opposite arm order. Adding observations raised the count with a correct status from 62 to 92 of 500, and the joint count from 10 to 22. None of the 170 group attempts passed in either arm. The five models are heterogeneous. Pooling the counts describes run volume only.

| Mutually exclusive outcome | Raw | Assisted |
| --- | ---: | ---: |
| Correct status, rows and value | 10 | 22 |
| Correct status, wrong rows or value | 52 | 70 |
| Wrong status | 160 | 120 |
| Explicit abstention | 102 | 114 |
| Invalid response | 176 | 174 |
| **Total** | **500** | **500** |

Total tokens rose from 188,882 to 202,536. Elapsed task time rose from 2,352.6 to 2,630.0 seconds. A higher verdict count alone would miss the increase in evidence errors.

### Follow-up with Qwen3-4B-Instruct-2507

The 4B follow-up used a different quantization, Q4_K_M. Across the initial and transfer suites, compact input used 34.5% and 39.6% fewer tokens than raw input. The model repeated every parsed response exactly. Each pair below gives the number of distinct questions solved on each suite. Repeats do not add independent evidence.

| Family | Questions per suite | Raw, initial | Compact, initial | Raw, transfer | Compact, transfer |
| --- | ---: | ---: | ---: | ---: | ---: |
| BH adjustment | 6 | 2 | 2 | 0 | 2 |
| Allele equivalence | 6 | 0 | 2 | 2 | 2 |
| Calibration | 6 | 2 | 3 | 0 | 0 |
| Citation | 6 | 2 | 3 | 0 | 3 |
| MANE | 6 | 1 | 2 | 3 | 0 |
| Missing values | 6 | 0 | 4 | 1 | 4 |
| Replication | 8 | 0 | 1 | 0 | 2 |
| Synthesis | 6 | 2 | 4 | 4 | 4 |
| **Total** | **50** | **9** | **21** | **10** | **17** |

Across the two passes, compact input solved only **2/34 complete groups** on each suite. Raw solved 0/34 initially and 4/34 on transfer. Changing the representation improved per-question accuracy on transfer while reducing complete-group accuracy.

| Paired change from raw | Groups improved / declined / tied | Difference in accuracy | After omitting one whole group | Sign assignments at least as extreme |
| --- | --- | ---: | ---: | ---: |
| Initial, assisted | 6 / 1 / 10 | +14 points | +10.6 to +17.4 | 12/128 |
| Initial, compact | 9 / 0 / 8 | +24 points | +21.3 to +25.5 | 2/512 |
| Transfer, assisted | 6 / 3 / 8 | +6 points | +2.1 to +10.6 | 316/512 |
| Transfer, compact | 8 / 1 / 8 | +14 points | +10.6 to +21.3 | 114/512 |

The last column enumerates sign reversals at the group level. It is a sensitivity check. Shared templates, exploratory selection and dependencies between groups prevent a population inference.

The method trials used llama-cpp-python 0.3.19 on three CPU threads, seed 0, temperature 0, a 2,048-token context, constrained output and an 80-token generation cap. Each prompt starts with reset model state. Precomputed packet construction is outside the timer. The routed timer includes the extra decision. Arm execution times were collected at different times on a shared host, so the token counts are more portable than the wall times.

Two interruptions affected the compact run. The first partial attempt (50 and 49 answers) was set aside. On restart, the first complete batch was kept and a second partial batch of 41 was repeated from the start. All 140 excluded answers reproduced, ignoring timing and run identifiers. Their 34,254 tokens and 2,654.2 seconds of task time are excluded from the matched comparisons. The exploratory 4B run also had a short preflight before the final observation code was pinned. No preflight is scored.

### What a shortcut can solve

A short replay of remembered row positions correctly answers 35/50 questions on the original public items, including 10/17 complete groups. It ignores IDs, sorts rows and matches no prompts when the records change on transfer. A new lookup trained on the transfer exercise solves 4 to 7 questions across the same 100 later seeds, averaging 4.15/50. The simple rule baseline gets 16/50 and zero complete groups on seed 4026. The deterministic reference gets 50/50 and 17/17 groups on each suite. Those controls know the prescribed tasks. They are software checks, separate from model performance. Keep the scorer and result archives out of a solver's workspace.

## Can the model distinguish transcript versions?

The transfer failures motivated this follow-up. A suffix on an Ensembl accession belongs to that accession. For example, the 1.0 record for HGNC:1577 contains `ENST00000255465.7`. The 1.5 pair is `ENST00000255465.8` and `NM_001413923.1`. The correct response to the historical Ensembl query is a version mismatch with RefSeq version **1**, citing the target row. Returning 7 copies the input suffix. Returning 8 copies the current Ensembl suffix.

The source window was chosen after examining available releases. The two same-stem version changes in MANE 1.4 to 1.5 were already in the transfer pool. A broader comparison of [MANE Select 1.0](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.0/MANE.GRCh38.v1.0.summary.txt.gz) with [1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz) yielded 19,018 shared nonempty HGNC identifiers. Excluding all 53 genes from the previous method examples and source pool left 18,965. The software cross-check matched the two tables on 37,957 distinct queries. Identical queries for unchanged transcripts count once.

We took all 27 remaining genes with changed Ensembl accessions, including four same-stem version changes and 23 switches to a different transcript. Each gene has three prompts using its current accession, the current stem without the version and the historical accession. Removing a version is a constructed test. All arms keep the same query, instruction and ordering of four row handles. Target positions occur 20 or 21 times across the 81 prompts. The arm sequence is reversed for the second pass.

- **Raw** includes all four records.
- **Compact** retains the row handles and adds the computed checks.
- **Bound** adds the original target row to the compact packet.
- **Source** keeps only the target row's fields and all four handles, without the computed checks.

The primary paired comparison is bound versus compact, grouped by gene. “Copied suffix” counts answers numerically equal to the requested Ensembl version where it differs from the target RefSeq version. It describes an error pattern. Each arm has 88 such opportunities across both repetitions.

In the primary comparison, adding the target row corrected **20 version errors**. In all 20, compact had returned the Ensembl input suffix. Fourteen of those corrections also produced a fully correct response. The other six still had a wrong status. There were no new joint errors. Seven genes improved and 20 tied. All four arms cited the correct row in every response.

| Input | Joint | Status | RefSeq version | Copied suffix | Tokens |
| --- | ---: | ---: | ---: | ---: | ---: |
| Raw | 54/162 | 54/162 | 156/162 | 2/88 | 62,832 |
| Compact | 52/162 | 66/162 | 142/162 | 20/88 | 37,028 |
| Bound | 66/162 | 66/162 | 162/162 | 0/88 | 44,594 |
| Source | 62/162 | 64/162 | 158/162 | 4/88 | 40,482 |

Bound used 20.4% more tokens than compact and 29.0% fewer than raw. Its 66 correct statuses were on exactly the same questions as compact. The two arms gave different status labels on 14 other attempts, all wrong. Count the types of error separately.

| Query | Raw joint | Compact joint | Bound joint | Source joint |
| --- | ---: | ---: | ---: | ---: |
| Current | 46/54 | 50/54 | 54/54 | 54/54 |
| Version omitted | 0/54 | 0/54 | 0/54 | 0/54 |
| Same stem, older version | 2/8 | 0/8 | 0/8 | 8/8 |
| Different transcript | 6/46 | 2/46 | 12/46 | 0/46 |

No arm selected `unversioned` even once. None passed a complete triplet in 54 attempts per arm. The source-only arm passed every same-stem version change and missed every transcript switch. Bound missed every same-stem change. Four genes contributed those eight attempts. The second pass reproduced the same answers in every arm. Keep the target accession pair visible for review and implement the status check as a deterministic comparison. This follow-up evaluates a single local model on a selected release comparison.

To reconstruct the accession projection, put the two compressed summaries at the links above in one directory with their original names. Local scoring uses the included tabular projection. For independent generation, export to a new directory, keep the scorer and traces separate, and verify the plan pin. The local runner requires the exact reviewed weights and llama-cpp-python 0.3.19.

~~~sh
python -m benchmarks.bioclaimbench.studies.mane.score --sources /path/to/downloads
python -m benchmarks.bioclaimbench.studies.mane.score --export solver
python -B solver/predict.py /path/to/model.gguf traces --expect ecc5de7b6e8779578bd0e25d65e3bc1c8d6477f3ae602fd123467549a732a313
python -m benchmarks.bioclaimbench.studies.mane.score --traces traces
~~~

The panel retains only HGNC identifiers and the versioned accession pairs. Credit [NCBI and EMBL-EBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) when reusing it. See the [NCBI data policy](https://www.ncbi.nlm.nih.gov/home/about/policies/).

## Agent and tool comparisons

These three studies use the same local 4B weights. The integration name identifies the tooling. The model, its quantization and its interface differ from any hosted agent service.

### Selecting one of eight reports

OpenAI Agents SDK 0.27.0 used a local model and MCP 2.3.0 over stdio. The bulk condition reads eight authorized reports in one MCP call and asks the model once. The select condition gives the model a menu, lets it pick one source, reads that report, then calls the model again. Each condition used 40 MCP calls across two passes. A grounded answer needs the right source, field path and typed value. Four of the 20 prompts deliberately lack an available field and require null.

Both strategies scored **22/40**. Each answered 16/32 field requests correctly, withheld 6/8 unavailable answers and made two unsupported claims. Selecting one report fixed eight answers and broke eight others. The model picked the correct source on 24/32 answerable requests. Even with the correct source, eight requests still failed the field check.

| Cost over two passes | Bulk | Select |
| --- | ---: | ---: |
| Model calls | 40 | 80 |
| Structured MCP response bytes | 257,280 | 28,664 |
| Tokens, including source selection | 21,472 | 14,758 |
| Task seconds | 1,009.9 | 750.5 |

Selection cut response bytes by 88.9%, model tokens by 31.3% and task time by 25.7%. The selection step itself cost 5,362 tokens. MCP bytes refer to the complete serialized `structuredContent`, including fields the host withheld from the prompt. Task time covers orchestration, MCP reads and model inference. The initial 1.14-second mount, model loads and protocol initialization are separate.

To reproduce the SDK and literature scores, `python -m benchmarks.bioclaimbench.agent_studies --export studies` writes their programs, data and traces to a new directory. Give the solver only its own subtree. Keep the judge, historical outputs, pinned source projections and expected scores separate.

### Identifying a retraction cue with BioMCP

A separate September 2026 PubMed entry-date sample used reciprocal links from 80 retraction notices and 80 correction controls to distinct originals. It excluded records used by six earlier panels. The questions pair two works and include 20 examples each of both positive, A only, B only and neither. Status depends on the reference link, not on a match to a title string. This balanced set cannot estimate the prevalence of retractions.

The official [BioMCP 0.9.3 CLI](https://github.com/genomoncology/biomcp) could not reach the services directly in the test environment. We fetched 320 public PubTator3 and Europe PMC responses via HTTPS and replayed their unmodified bytes through BioMCP's configurable endpoints on loopback. The real stdio tool was called on all 160 originals and again in reverse request order. All 159 returned article DOIs agreed with PubMed. The Biomount comparison used the article PMID first, then the available DOI. Tool responses were frozen before local inference.

| Deterministic cue | Retraction originals flagged / 80 | Matches the same notice DOI | Controls flagged / 80 |
| --- | ---: | ---: | ---: |
| BioMCP publication type or opening title marker | 78 | Article cue only | 0 |
| Biomount with PMID | 48 | 47 | 0 |
| Biomount with PMID and available DOI | 56 | 55 | 0 |
| Union of the article and resolved cues | 79 | Assessed separately above | 0 |

The DOI recovered eight more original works. The union gained only [one article](https://pubmed.ncbi.nlm.nih.gov/38669232/) over article fields alone, linked to [this notice](https://doi.org/10.1371/journal.pone.0357331). A matching original sometimes has a different notice, so the judge verifies the notice DOI when the answer cites the screen.

The model receives two compact records. It must return one marker for each work, using `P` for a visible publication type or title cue, `R` for a visible retraction screen, or `-` when neither cue is present. The **article** input exposes title and publication metadata. The **paired** input adds the Biomount screen. Both scored **78/160** paired prompts with both works verified. Each obtained 198/320 verified work decisions. Adding the screen fixed two individual answers and lost two. Tokens rose from 24,946 to 26,462. Timing here covers local model inference with prepared evidence. Metadata retrieval, screening and startup are separate. A stopped attempt is excluded. All 251 saved responses matched the replacement run and account for an additional 40,651 tokens and 1,888.7 seconds outside the table.

#### Order check

On every original pair with one positive work the model returned `P-`, including all cases where the second work was positive. It never chose `R`. Only 25 and 35 distinct rendered prompts were visible in the article and paired conditions, respectively. The model sees neither PMID nor DOI. The counts describe 80 pairs of records, with far fewer independent prompt forms.

This finding motivated a separate reversal study. Each original pair was presented with only A and B exchanged. Identical prompts were retained. The design and unchanged inference program were pinned before collecting the new answers. This adds 320 responses to existing questions. It adds no new articles.

| Paired order diagnostic | Article | Paired |
| --- | ---: | ---: |
| New distinct prompts after reversal | 13 | 16 |
| Reversed prompts with both works verified | 74/160 | 76/160 |
| Same source markers after aligning by work | 42/160 | 38/160 |
| Both works verified in **both** orders | 36/160 | 38/160 |
| One positive, both works verified in both orders | **0/80** | **0/80** |

The 40 mixed pairs are counted once per repeat. In each arm, none kept the same two markers once aligned by work. Across the original and reversed layouts, each slot had exactly 160 positives in 320 appearances. The article arm marked slot A positive 314 times and slot B 80 times. With the screen it marked slot A positive 312 times and slot B 84 times. Identical answers on repeated runs of the same prompt concealed this dependence on presentation order.

A diagnostic that checks source markers against the visible fields retained 394 of 640 work decisions in each arm. Of those, 390 and 392, respectively, also passed the independent reference check. That leaves 246 decisions per arm requiring review. These conditional counts do not improve full-denominator accuracy. A direct scan using explicit publication markers and validated notice links is more appropriate for this task.

~~~sh
python -m benchmarks.bioclaimbench.article_order
python -m benchmarks.bioclaimbench.article_order --export reversed
python -B reversed/infer.py --weights /path/to/model.gguf --out reverse-traces --expect 424e0be842dacddcc9b19aba892c5c153510f49c2623ab6a595471f71b6dc5db
python -m benchmarks.bioclaimbench.article_order --traces reverse-traces
~~~

### Per-allele identity with Biomni

Biomni 0.0.8 executed a fixed ReAct path through its graph builder and `go` with LangGraph 1.3.4 and the same local model. The host required one comparison read. The direct arm shows the local comparison table. The radar arm adds a screen generated by the actual CLI for each prompt. Both use a fixed read-only tool. This exercise covers neither autonomous tool choice, code execution, a data lake nor a hosted Biomni system.

The public weekly VCF inputs yielded 81 eligible loci. The fixed panel draws six new conflicts, six resolved conflicts and four changes between groups. Each of the 16 loci contributes one constructed two-ALT query per condition, with correct, swapped or incomplete allele IDs. Both VCF Number=A and Number=R layouts are represented. A valid response must identify the changed ALT position and choose the specified action. A correct identity goes to review, a mismatch is blocked and missing identification goes on hold. Review is a queue action.

| Expected action, 32 attempts each | Direct review | Direct hold | Direct block | Radar review | Radar hold | Radar block |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Review | 14 | 0 | 18 | 12 | 0 | 20 |
| Hold | 4 | 0 | 28 | 0 | 0 | 32 |
| Block | 10 | 0 | 22 | 0 | 0 | 32 |

**Fewer mistaken referrals came with excessive blocking.** With the screen, incorrect referrals to review fell from 14/64 to 0/64. All 32 incomplete-ID queries were blocked despite requiring a hold. The model selected ALT 1 in all 192 answers. Each arm therefore got only 48/96 positions right. No locus triplet passed in either arm across either repeat. Joint correctness rose from 18/96 to 24/96, improving three loci and tying on 13. The raw-table and radar software controls both matched 48/48 individual reference answers without inference. Keep exact identity and completeness checks outside the model.

The table above is a post hoc decomposition of the same runs. See `post_hoc` in the JSON overview. ReAct task time includes the tool and model, excluding model load. Input and output totaled 26,496 and 28,840 tokens. Reconstruct the 48 CLI reports separately with the installed candidate, PyArrow and the pinned weekly catalog.

~~~sh
root=benchmarks/bioclaimbench/studies/biomni
python "$root/score.py" "$root/traces" --bm /path/to/bm --catalog /path/to/weekly/radar
~~~

## What is ready to compare

The archived studies are local engineering measurements. A model name or a successful protocol exchange provides no independent attestation. For hosted comparisons, [generate and review a cost plan](bioclaimbench-v2.md#review-the-cost-boundary-before-calling-a-provider), withhold labels and prior traces, record exact revisions and retain provider-side usage. Evaluate every preregistered arm, report refusals, outages and unknown usage, and review changes by contrast group. A higher score on these public exercises alone cannot validate an automated research decision.
