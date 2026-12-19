# BioClaimBench 2.0

Can a reviewer spot a consequential change, cite exactly the supporting rows and calculate a checkable quantity? Three exercises separate these questions from lookup speed and model cost. The [original panel and v0 cards](bioclaimbench.md) remain available for historical comparison.

[Regrade the local trials](bioclaimbench-results.md) or inspect token usage, task time and the effect of preserving source rows.

## Recheck historical labels

```sh
python -m benchmarks.bioclaimbench.v2 audit
python -m benchmarks.bioclaimbench.v2 controls
python -m benchmarks.bioclaimbench.v2 export history-inputs --track history
```

The original panel contains 1,059 queries. Among the 278 queries previously marked changed, 145 stay in the same broad band and two have a terminology-only change. Together that is 147/278, or 52.9% of the changed subset. Keep those distinctions in the evidence. They should not trigger a cross-band alert.

| Frozen cases | Count | Handling |
| --- | ---: | --- |
| Shift between broad pathogenic, uncertain and benign bands | 34 | Compare the two classifications |
| New conflict | 105 | Inspect competing submissions |
| Conflict to a broad band | 34 | Revisit the earlier dispute |
| Classification availability or other compound change | 48 + 15 | Separate findings with original labels |
| Same band or terminology only | 145 + 2 | Keep in the label audit |
| Continuing conflict | 113 | Retain its history |
| Stable | 300 | Negative control |
| Missing comparison | 260 | Leave the comparison open |
| REF equals ALT | 3 | Invalid allele identity, outside the coordinate denominator |

The text shortcut and the kernel control both receive the correct source joins to isolate their label logic. They recover 701 and 1,059 complete historical reports respectively. A separate end-to-end check opens the query VCF, runs the public scanner and only then loads the reference answers. It finds the 236 expected findings, with exact identifiers, labels and line references. These checks use the same underlying releases. They measure software behavior on this panel.

Give only `history-inputs` to a solver. Follow its `TASK.md` to submit `python -m benchmarks.bioclaimbench.v2 score results.jsonl --track history`.

## Run a paired method trial

```sh
mkdir packets
python -m benchmarks.bioclaimbench.v2 export packets/raw.jsonl --seed 4025
python -m benchmarks.bioclaimbench.v2 export packets/assisted.jsonl --seed 4025 --assisted
```

There are 50 tasks in 17 contrast groups. The default seed fixes order, opaque identifiers, row order and case-specific details. The public generator and scoring code expose the task design. Use an isolated runner with only the two exports, a fixed executable and approved model assets. Choose and record a fresh seed before a new trial. New seeds alone cannot rule out prior exposure to public templates.

| Question | What changes between related cases |
| --- | --- |
| Why is the adjusted probability missing? | Recorded Cook or independent filter flags, missing raw p, zero mean and incompatible diagnostics |
| Was BH applied consistently? | Rounded probabilities, tied tests, an altered result or a missing family member |
| Do cells provide independent replication? | Donor overlap within arms, pairing across arms and an aliased blocked design |
| Are two variants equivalent? | Assembly, REF consistency, enclosed repeats and flanking context |
| Is the transcript current? | Version, accession or HGNC assignment against MANE Select |
| Is the cited work affected? | Original identifiers, a notice DOI, a BibTeX key or comment and mixed records |
| Do measurements agree? | Matching entity, context, thresholds and opposing evidence |
| Does a reported score contribute points? | Transcript, consequence, missing score and calibration boundary |

The [generator](../benchmarks/bioclaimbench/method_cases.py) uses pinned DESeq2 rows, public MANE and Retraction Watch records and controlled edits including synthetic variants and study designs. The contrasts are engineering tests. They do not estimate the prevalence of these errors in papers. The assisted arm adds deterministic [kernel observations](../benchmarks/bioclaimbench/kernel_observations.py) computed from that packet. Some observations resolve a subquestion directly. This measures use of those outputs with the same evidence. The optional routing trial tests a separate decision about whether to ask for help.

A complete answer needs the verdict, all and only the correct witness rows and the exact integer. An abstention has empty witnesses and zero value. Missing, duplicate and foreign IDs invalidate submissions. The software control solves 50/50. Retaining its correct verdicts while discarding the witnesses and setting values to zero solves 4/50 and no whole contrast group. For a single file run `python -m benchmarks.bioclaimbench.v2 score answers.jsonl --seed 4025`.

A [short rule-based solver](../benchmarks/bioclaimbench/shortcut.py) sees the raw packets and uses some plausible shortcuts. For example, it assumes a matching inventory means BH is correct and calls two missing probabilities a Cook outlier. It solves **27/50** tasks but only **2/17** complete groups. A group counts only if every related case is correct. A heuristic can still learn these public patterns. Report both scores.

### Check whether memorized answers transfer

Changing a seed did little to protect the first exercise. A [lookup control](../benchmarks/bioclaimbench/challenge.py) removes opaque IDs, sorts rows and copies a previous verdict, integer and witness positions when the question matches. Trained on seed 4025, it solves **35/50** on every original seed from 4026 through 4125. It attempts 38 questions and solves 10 whole groups. No model is involved.

The [second exercise](../benchmarks/bioclaimbench/challenge.py) keeps the eight scoring rules but changes records, targets and relationships. For example, two notices refer to the same [original article](https://doi.org/10.1159/000443123). Citing the article requires both rows. Citing the notice alone requires neither. Another task replaces a test ID while leaving the BH family size unchanged. The [source pool](../benchmarks/bioclaimbench/challenge_sources.json) contains 50 paired MANE entries and 38 Crossref notices. Controlled study designs, measurements and interventions supply the rest. Reference answers use the interventions and exact arithmetic, outside the kernel solver.

| Control | Original, seed 4025 | Transfer, seed 4026 |
| --- | ---: | ---: |
| Rules on raw evidence | 27/50 · 2/17 groups | 16/50 · 0/17 groups |
| Correct verdicts, no witnesses, value zero | 4/50 · 0/17 | 3/50 · 0/17 |
| Software applying the published methods | 50/50 · 17/17 | 50/50 · 17/17 |

Across the same 100 later seeds the original lookup attempts **zero** transfer tasks. A lookup trained on the second exercise itself averages 4.15 correct, ranging from four to seven per 50. The new cases frustrate this particular shortcut. The rubrics and generator are public, so the experiment cannot exclude training contamination or a different shortcut.

```sh
python -m benchmarks.bioclaimbench.v2 transfer --seed 4025 > reuse.json
python -m benchmarks.bioclaimbench.v2 controls --challenge --seed 4026
mkdir transfer
python -m benchmarks.bioclaimbench.v2 export transfer/raw.jsonl --challenge --seed 4026
python -m benchmarks.bioclaimbench.v2 export transfer/assisted.jsonl --challenge --seed 4026 --assisted
```

Use `--challenge --seed 4026` again with `v2 score` or `trials`. The solver only needs the exported files. Retain the seed, scorer and source pool separately. To check the pool against the two original MANE summaries and verified December 11 notice projection, run `python -m benchmarks.bioclaimbench.challenge_sources downloads projections`.

### Local GGUF runner

Copy [local_gguf.py](../benchmarks/bioclaimbench/local_gguf.py) alone to the solver environment with the packets. The tested environment uses `llama-cpp-python==0.3.19` on CPU. Supply compatible ChatML weights and an independent SHA-256. The script refuses to overwrite a trial directory.

```sh
python local_gguf.py packets model.gguf --name "$MODEL" --sha256 "$WEIGHTS_SHA256" \
  --threads 3 --repeats 2 --out traces
```

The runner uses temperature 0, seed 0, a 2,048-token context, a limit of 80 generated tokens, short row aliases and the same constrained JSON grammar in both arms. Use `--qwen3` only for the Qwen3 template that needs its thinking block explicitly closed. The script logs the actual raw response, including malformed abstentions. Each repetition loads a fresh model for each arm and resets its state between tasks. Arm order reverses on alternate repetitions.

### Let the model choose the evidence source

For an optional third arm, copy [graph_trial.py](../benchmarks/bioclaimbench/graph_trial.py) and [kernel_observations.py](../benchmarks/bioclaimbench/kernel_observations.py) alongside the runner. Install a matching Biomount build with LangGraph. Keep the references, software solver and scorer outside the runner. The tested versions are listed with the measurements below.

```sh
python graph_trial.py packets model.gguf --name "$MODEL" --sha256 "$WEIGHTS_SHA256" \
  --threads 3 --repeats 2 --out paired --graph-out decisions
```

The first prompt contains only the task family, number of records and a two-option menu. Its order depends on the opaque task ID. The chosen branch either shows the original records or runs the local check and replaces raw fields with its observations and row handles. The model still has to submit an answer. This compact representation differs from the full assisted arm, which retains all original fields. Changes can therefore reflect both tool selection and context length. An invalid choice ends the attempt and counts as a failure.

The judge reconstructs the menu, tool result, final prompt and parsed answer. Run `python -m benchmarks.bioclaimbench.trials paired --graph decisions`. Inspect `routing` for choices, decision tokens, tool time, consistency between repetitions and matched differences against both arms. The routed totals already include the choice, live checks and final response. Route-specific scores describe the tasks selected by this model. They cannot establish the effect of switching the same tasks between branches.

### Isolate the cost of asking for a tool

The [fixed-tool control](../benchmarks/bioclaimbench/compact_trial.py) always uses the same inspected packet as the routing arm. It skips the menu. The input comes from `raw.jsonl`. Original row fields are replaced by opaque row handles, while the instructions, query and computed observations stay visible. With two input directories this runs original, transfer, transfer, original. Keep the two trial directories used above.

```sh
python compact_trial.py packets model.gguf --also transfer --name "$MODEL" \
  --sha256 "$WEIGHTS_SHA256" --threads 3 --out compact
python -m benchmarks.bioclaimbench.trials paired --graph decisions --compact compact/primary
python -m benchmarks.bioclaimbench.trials transfer-paired --graph transfer-decisions \
  --compact compact/alternate --challenge --seed 4026
```

Use `transfer-paired` and `transfer-decisions` for a second run of `graph_trial.py` with the transfer packets. The judge reconstructs the compact data independently from the raw export. It checks the code pins, packet and trace digests and reports projection time separately.

**What can the model learn from the tool alone?** The [observation control](../tests/test_bioclaimbench_challenge.py) even hides the query and instructions. Given only the task family, opaque handles and computed observations, the method-specific decoder can recover 50/50 answers and 17/17 groups on each exercise. Assisted performance measures how well a model reads and applies those outputs. An improvement alone cannot establish independent scientific reasoning. If a deterministic decision rule is available and validated for the task, compare it directly.

### Review the cost boundary before calling a provider

On the solver host, put [external_trial.py](../benchmarks/bioclaimbench/external_trial.py) and [provider_adapter.py](../benchmarks/bioclaimbench/provider_adapter.py) next to the two exported packets. The optional adapter uses the standard library. It has no default model or credential. Review the code before pinning it. Supply the requested model ID as `MODEL` and the exact version the service returns as `REVISION`. A service that only echoes a moving alias cannot establish a stable model snapshot.

| Prefix | Fixed interface | Dedicated environment variable |
| --- | --- | --- |
| `openai:` | [Responses](https://developers.openai.com/api/reference/resources/responses/methods/create) | `BM_BENCH_OPENAI_KEY` |
| `anthropic:` | [Messages](https://platform.claude.com/docs/en/api/overview) | `BM_BENCH_ANTHROPIC_KEY` |
| `gemini:` | [GenerateContent](https://ai.google.dev/api/generate-content) | `BM_BENCH_GEMINI_KEY` |
| `deepseek:` | [Chat completions](https://api-docs.deepseek.com/api/create-chat-completion) | `BM_BENCH_DEEPSEEK_KEY` |

This Bash example reads and hashes both prompt streams locally. No provider key is needed to inspect the plan. Use the corresponding prefix for each provider.

```bash
PIN=$(python -I -c 'import hashlib,pathlib; print(hashlib.sha256(pathlib.Path("provider_adapter.py").read_bytes()).hexdigest())')
trial=(python -I external_trial.py packets --adapter provider_adapter.py --adapter-sha256 "$PIN"
       --model "openai:$MODEL" --revision "$REVISION" --engine https-json --repeats 2)
"${trial[@]}" --plan > trial-plan.json
```

Check `max_adapter_calls`, both input digests and the code pins. At 50 tasks, two arms and two repetitions, this plan permits **200 requests per model**. The adapter requests at most 1,024 output tokens per call. The provider applies its own limits, fees and data handling terms. Restrict the key's budget separately. Keep the reviewed `plan_sha256` as `PLAN`.

The following command **sends the exported questions to the provider and can incur charges**. Set only the dedicated key for the intended service, through the solver host's secret manager, after authorizing the cost and the data transfer. Keep study records and answer keys off this host.

```bash
"${trial[@]}" --expect-plan "$PLAN" --out traces
```

The bundled adapter requires a checked plan. It makes one HTTPS request per packet, disables redirects, starts each question with fresh state and requests no tools. Its standard output contains answer text and reported usage. Input counts include the separate Anthropic cache fields. Gemini output counts include thought tokens. Reasoning text is excluded. An incomplete usage record leaves the aggregate cost unknown. Review the independent judge's recomputed `plan_sha256` against your copy.

A setup error such as a missing trial key, wrong model revision, rejected request or invalid usage total stops the run. An incomplete trial cannot be scored. A single transport failure or server error counts as a failed attempt and is never retried automatically. Offline fixtures cover all four HTTP contracts. The local CPU results below do not use provider responses.

### Connect another model or agent

Copy [external_trial.py](../benchmarks/bioclaimbench/external_trial.py) to a clean runner. Supply a trusted Python adapter, identified by its SHA-256. Keep credentials, the judge and answer files outside the packet directory. A provider adapter can make chargeable requests. Review its code, settings, tool access and network permissions before use. Python isolated mode still executes trusted adapter code with the host account's permissions.

```sh
python external_trial.py packets --adapter provider.py --adapter-sha256 "$ADAPTER_SHA256" \
  --model "$MODEL" --revision "$REVISION" --engine "$SDK_OR_AGENT_VERSION" \
  --out traces --timeout 120 --repeats 2
```

The adapter receives the model and revision in `sys.argv[1:]` and one canonical packet on standard input. It must send that packet unchanged as the user prompt, keep instructions and decoding settings identical between arms and start with fresh state. Emit exactly one UTF-8 JSON object on standard output. Reserve exit code 78 for a permanent configuration failure that stops the entire run.

| Field | Content |
| --- | --- |
| `revision` | Actual model revision, which must equal the declared revision |
| `raw` | Original response text, including any invalid output |
| `input_tokens`, `output_tokens` | Total measured input and output tokens across the request including any agent steps, or `null` if unavailable |

For an agent, pin the agent version and its backing model separately. Treat tool costs outside model token usage as separate records. The runner caps the adapter response at 128 KiB. Oversized or malformed envelopes, timeouts and transport failures count against the denominator. The host records elapsed time including adapter launch. Raw model prompts and internal agent calls after handoff require independent provider logs for verification.

### Verify runs and read the result

Bring only the trace directories back to the judge. Run the scorer at the same source revision and seed used to export the tasks.

```sh
python -m benchmarks.bioclaimbench.trials traces --seed 4025 > comparison.json
```

The verifier reconstructs both packet streams and re-parses raw outputs. It checks the runner digest, configuration, prompt digests, model revision, task coverage and at least two complete paired repetitions. A repeated run ID or copied trace fails verification. Keep the adapter and its independent digest for review. The logs describe observed execution and do not attest to the identity of an external service.

- **Accuracy** means joint correctness of verdict, witnesses and value. Read per-family and complete-group results alongside the total. `failure_counts` separates malformed output from explicit abstention.
- **Tokens** are the measured counts for all attempts. Missing usage makes the corresponding aggregate null. Check `usage_coverage`.
- **Time** includes prompt handling and inference. Model loads are separate in local runs. The logs exclude generation of precomputed assistance. Compare matched environments and do not infer end-to-end savings from these times alone.
- **Reproducibility** requires the same parsed answer across repeats, including the witnesses. A repeated wrong answer can agree. Check `reproducibly_correct` as well. Error records never count as agreement.
- **Pairing** reports gains and losses on the first pass and the difference across matched attempts. `leave_one_group_out` drops each whole contrast group in turn. It is a sensitivity range. Repeated answers to the same 50 tasks are dependent.
- **Group sensitivity** counts groups that improved, declined or tied and gives each group equal weight. For a second check, reverse the sign of each nonzero group effect in all possible combinations. Count the assignments where the absolute net change equals or exceeds the observed one. A repeat stays with its task. This is a descriptive comparison. A statistical test would also require exchangeable arms and independent groups. These public exercises share templates and do not establish either assumption.

## Check one million public sites

Stage the November and December 2026 ClinVar `variant_summary` archives with the [recorded digests](../scripts/radar_sources.json). No study data is needed.

```sh
python -m benchmarks.bioclaimbench.clinical_scale scale --sources downloads
python -m benchmarks.bioclaimbench.clinical_scale scale
```

This second projection reads the raw tables independently of the shard compiler. It keeps the first million eligible GRCh38 coordinates in source order from a fixed 1.2 million-coordinate prefix. It rejects repeated coordinates in either release, changed allele or gene identities and labels outside a short explicit codebook. The exported VCF conceals identifiers and classifications. Verification checks the control digest, decoded VCF digest, source line, location, identifiers and both labels. Add `--native ./radar.so` to measure the [Rust lookup](radar.md).

The frozen subset contains 22 broad shifts, 273 new conflicts and 90 conflict-to-tier changes. Both backends recover all 385, with zero alerts among 869,663 stable labels, 941 same-band changes and 129,011 continuing conflicts. The result applies to this paired projection. It excludes ambiguous and unavailable comparisons.

Build the two [optional native libraries](radar.md#check-a-different-catalog) to compare Python, single-key native search and batch filtering. The benchmark runs all six orders, preserves each timing, checks both libraries by digest and compares every field of the review except the backend flag. Drop `--native` to compare just Python and the batch implementation.

```sh
python -m benchmarks.bioclaimbench.clinical_scale scale --native ./radar.so \
  --compare-batch rust/claim-engine/sites/target/release/libbiomount_radar.so
```

On a shared x86-64 Linux CPU with Python 3.12.14 and the bundled index, the 18 scans produced the same complete review. Median wall times were 3.52 s for Python, 3.14 s for single-key Rust and 0.41 s for the optional batch reader. All six batch scans took 0.40–0.44 s. This times a local scan with a potentially warm OS cache. The measurement excludes program launch, package installation and initial construction of the evaluation data. The test VCF contains only site coordinates and literal alleles. An annotated or sample-level VCF can have a different cost.

A separate test used the first 100,000 unmodified GRCh38 rows of the December 15 ClinVar VCF, recompressed with their original headers. Of 99,922 literal alleles, 20 had a change in the weekly catalog. Another 78 rows were outside scope. Six fresh command launches per backend in alternating order took a median of 4.08 s for Python and 0.67 s for the optional native filter. Full reports agreed after removing the backend flag. This timing includes process startup and loading the Parquet reader. It uses a different dataset, time window and measurement boundary from the million-site test.

## Compare nine consecutive releases

How often does a first-to-last comparison miss an intervening change? Freeze one million GRCh38 sites using **only** April 2026, then follow them through December. Selection takes the first eligible sites in file order from a fixed prefix of 1.2 million distinct coordinates after checking for later duplicates in the same file. It never requires a future match. This cohort differs from the November comparison above. In the November–December interval the April cohort yields 384 alerts and the November cohort yields 385.

Stage the nine [original archives](../benchmarks/bioclaimbench/monthly_sources.json) in `downloads`. The first command creates the frozen baseline, nine compact label vectors, a review table and nine small pairwise catalogs. The second repeats the analysis from the cached vectors without network access.

```sh
python -m benchmarks.bioclaimbench.monthly timeline --sources downloads \
  --returns returns.tsv --catalogs months
python -m benchmarks.bioclaimbench.monthly timeline
```

| Unit | Count | Interpretation |
| --- | ---: | --- |
| Baseline sites | 1,000,000 | Fixed in April |
| At least one gap | 583 | Never infer a transition through a missing or incomparable observation |
| Comparable in all nine releases | 999,417 | One continuous identity per site |
| Continuous sites with a band or conflict change | 12,567 | 12,461 have different endpoint bands and 106 return to the starting band |
| Return paths involving a conflict | 102 | Subset of the 106 returns |
| Observable transitions | 12,722 | Each change between consecutive releases counts once |

Comparing April directly with December gives 12,464 endpoint alerts. Three are on paths with an intervening gap. Requiring continuous observation removes those three and recovers 106 other sites. An endpoint comparison alone cannot distinguish these two effects.

The `months/returns.vcf` positive control contains the 106 sites selected for a return. It carries no VCV IDs or labels. The following two commands yield 0 and 32 alerts respectively. Across all eight adjacent comparisons there are 216 changes on those 106 sites. Selection makes this a regression test. Use the full baseline to measure prevalence within the frozen cohort.

```sh
bm radar months/returns.vcf --shards months/2026-04_to_2026-12 \
  --expect e59d16a408c46a3b95537c6e2fbd31cacf31d96b7afe73950a2c2f14a9ff34a8
bm radar months/returns.vcf --shards months/2026-09_to_2026-10 \
  --expect a6fe6488e6693051b30c56e55b5dad1e7840bc8df10622c3a5887e8e244a5907
```

The digests above refer to the checked gzip artifacts. For an independent rebuild with different compression bytes, review the resulting `months/catalogs.json` before selecting the digest. A second reader can test a [full two-build catalog](radar.md#follow-a-site-across-months) in one pass. The checker requires every expected line, allele, accession, label, gap and date to agree. It also checks for extra hits.

```sh
python -m benchmarks.bioclaimbench.monthly timeline --history history --expect "$MANIFEST_SHA256"
bm radar months/returns.vcf --shards history --expect "$MANIFEST_SHA256"
```

The inputs are monthly aggregate snapshots. Condition-specific interpretation requires reviewing the source submissions. File order, the chosen reference build and the restricted label vocabulary all affect the counts.

### Audit every eligible baseline site in both assemblies

The [independent reader](../benchmarks/bioclaimbench/verify_series.py) uses the Python standard library to reread nine public archives. It never imports the production parser or catalog compiler. It enrolls all eligible April locations, removes duplicates, builds an identifier-free VCF per assembly and computes expected histories directly from the source fields. A separate installed `bm` process sees only the VCF and the catalog. The comparison checks every result against the expected line, assembly, literal allele, VCV, AlleleID, HGNC ID, ordered labels and first gap. The [reference digests](../benchmarks/bioclaimbench/series_reference.json) cover both decompressed inputs and expected outputs.

```sh
python -I benchmarks/bioclaimbench/verify_series.py audit-cohort history \
  --archives downloads --expect "$MANIFEST_SHA256" --bm bm
python -I benchmarks/bioclaimbench/verify_series.py audit-cohort history \
  --expect "$MANIFEST_SHA256" --bm bm --native /absolute/path/to/libbiomount_radar.so
```

Use a new scratch path for the first run. The optional second run reuses the verified cohort. The two backends returned identical audit reports.

| Assembly | Eligible April coordinates | Band shifts | New conflict | Conflict to band | Returned to initial band | First gap | No alert |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GRCh37 | 4,139,397 | 2,500 | 23,778 | 1,484 | 139 | 1,017 | 4,110,479 |
| GRCh38 | 4,139,142 | 2,500 | 23,780 | 1,484 | 139 | 1,016 | 4,110,223 |

The same **139 VCVs** return to their initial band in both assemblies, with matching identity and label histories. Of these, 133 involve a conflict. There are 282 transitions on the 139 paths, including 216 in the original 106-site control. Counting both builds as independent cases would double-count those records. The two implementations share a documented eligibility rule and source data. This is a software agreement check, with no independent clinical adjudication.

## Replay eight weekly intervals

```sh
python -m benchmarks.bioclaimbench.notice_replay --download
```

This optional run reads about 610 MB of public Crossref Retraction Watch exports from [nine pinned commits](../benchmarks/bioclaimbench/notice_sources.json). Use `--sources directory` for previously downloaded CSV files or `--projections directory` for verified offline projections. The replay checks every indexed alias and tests whether obsolete aliases disappeared. Between 2026-10-16 and 2026-12-11 there were 1,317 first observations, four returns, 35 revisions and seven removals from the indexed set. Notice 66501 changed from retraction to reinstatement in the December 4 snapshot. Snapshot dates describe observation times. The underlying event can be older. This retrospective covers one source. A live, signed five-source service needs its own publication history.

## Check a cited work against PubMed

A match to a retraction notice should point to the affected paper. Test the installed command and the paper pack on the same citation lines. The input includes only identifiers from the original work or the notice. The executable never receives the reciprocal links used for grading.

```sh
python -m benchmarks.bioclaimbench.notice_links --bm /path/to/bm --month 02
```

[Six pinned panels](../benchmarks/bioclaimbench/notice_links.py) contain public PubMed identifiers, publication-type markers, links and entry dates. Each covers one month in 2026 by [Date of Entry](https://pubmed.ncbi.nlm.nih.gov/help/#date-search). Select `Retraction Notice` and `Published Erratum` separately. A positive pair requires both `Retraction of` and `Retraction in`. An erratum control requires the reverse link as well. Exclude controls whose original has any retraction publication type or relationship. Report notices lacking a target PMID separately. Keep originals without DOIs.

A **cue** is an explicit retraction on the original line. **Exact** also requires the notice DOI to agree with PubMed. Two aliases on one line count once. One notice about 32 articles produces 32 pairs. A review of the direction, history or temporary nature of an update gets no retraction credit.

| Panel in trial order | Pairs | Watch alone, exact | Current, PMID cues | Current, both cues | Current, exact | Erratum controls flagged |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| October, development | 416 | 151 | 279 | 325 | 324 | 0 / 2,271 |
| March and November, original holdouts | 1,025 | 204 | 596 | 690 | 674 | 0 / 4,397 |
| July, identifier check | 582 | 241 | 403 | 445 | 440 | 0 / 2,234 |
| May, direction check | 419 | 150 | 271 | 289 | 285 | 0 / 2,226 |
| February, final check | 333 | 125 | 195 | 249 | 244 | 0 / 2,318 |

### What each change contributed

- **Publisher updates** added 6,723 DOI links to the December 11 Watch export, with a further 56 pairs left for direction review. On the original holdouts the initial publisher supplement raised exact matches from 204 to 675.
- **Identifier matching** added 2,399 PMID lookups from [PMC ID mappings](https://ftp.ncbi.nlm.nih.gov/pub/pmc/PMC-ids.csv.gz). It required unique mappings in both directions and excluded conflicts with the listed original. In July, PMID-only cues rose from 242 to 403, including 160 additional exact matches. Combining identifiers already captured these matches.
- **Direction checks** followed a [reversed relationship found in July](radar.md#follow-a-citation-to-its-notice). The checks retain the pair for review. They cost one exact hit in March, two in May and one in February. We retained earlier scores and used May as a separate check.
- **Temporary removals** explain the one erratum control flagged in May. [The original work](https://pubmed.ncbi.nlm.nih.gov/41534798/) and [its erratum](https://pubmed.ncbi.nlm.nih.gov/42171540/) have distinct DOIs. Watch record 75206 uses the same DOI on both sides and specifies `Temporary Removal` among the reasons. Checking this exact field removed that cue without changing the retraction-pair scores. February was selected before this last rule was tested. It contained no eligible control affected by the rule, so it cannot establish a lower error rate for temporary removals.

The current catalog reproduced **1,967 exact notice links** across all 2,775 pairs. Another 31 had a cue with a different or unverified notice, and 777 had no cue. This sum mixes development, retrospective and confirmation panels. The sources can share deposits. Agreement on publication metadata cannot establish the validity of an article. The 13,446 eligible erratum pairs are a targeted control group. The absence of retraction cues there does not estimate performance in a general bibliography.

Check the notice side separately. In February, Watch listed [PMID 41730980](https://pubmed.ncbi.nlm.nih.gov/41730980/) as both the original and the notice. PubMed links the notice to [PMID 25644821](https://pubmed.ncbi.nlm.nih.gov/25644821/). A subsequent audit found 1,342 rows with shared numeric PMIDs in each of the December 11 and 17 Watch snapshots, covering 1,054 distinct identifiers. Five rows had a reciprocal PubMed link to a different original with the listed article DOI. That audit left all scores unchanged. A shared identifier alone does not establish a wrong assignment.

### Resolve a shared article and notice ID

The [independent identifier audit](../benchmarks/bioclaimbench/notice_identity.py)
can recover either side of a disputed link. Try the original and the
notice separately. Both find Watch record 72205. The source row uses
the notice PMID for both works.

~~~sh
python -m benchmarks.bioclaimbench.notice_identity --pmid 25644821
python -m benchmarks.bioclaimbench.notice_identity --pmid 41730980
python -m benchmarks.bioclaimbench.notice_identity --tsv shared-review.tsv
~~~

The [protocol](../benchmarks/bioclaimbench/identifier-plan.json) was
fixed after the initial five discrepancies. It leaves the catalog and
the scored comparison intact. The 1,342 shared-ID rows are identical
in both snapshots. Of those, 454 give distinct article and notice
DOIs, representing just 183 ordered pairs. One pair occurs 254 times.

For each group of up to ten distinct DOI strings, PubMed ESearch
used quoted `[AID]` terms joined by `OR`. ESummary then supplied typed
DOIs for the returned identifiers and the shared PMIDs. Only exact
case-normalized matches qualified. The offline audit reconstructs
every group and checks the returned identifiers against those fields.

| Check | Result |
| --- | ---: |
| Distinct DOIs with exactly one matching PMID | 189 of 353 |
| Watch rows with one such match for each DOI | 27 of 454 |
| Shared PMID points to the article, confirmed by reciprocal retraction links | 10 rows |
| Shared PMID points to the notice under the same test | 5 rows |
| Role unresolved by this test | 1,327 of 1,342 rows |

In the TSV, `shared_doi_match` checks only the DOI on the shared PMID.
`reciprocal_role` requires two distinct exact identifiers and both link
directions. The role describes which record the shared number identifies.
The publication category remains the one deposited in Watch. A missing
search match leaves the question open. Confirm the publisher's record
before changing a citation.

### Check the effect of large notices

[Paired comparison](../benchmarks/bioclaimbench/compare_notices.py) runs the five installed versions on the same lines. Use separately pinned executable paths in a trusted sandbox. The historical versions are evaluation controls. The Watch input is the December 11 identifier projection from the retrospective replay. Keep it outside solver inputs.

```sh
python -m benchmarks.bioclaimbench.compare_notices \
  --before "$WATCH" --doi "$PUBLISHER" --mapped "$MAPPED" \
  --reviewed "$DIRECTION" --context "$CURRENT" \
  --projection 2026-12-11.jsonl.gz > paired-context.json
python -m benchmarks.bioclaimbench.notice_sensitivity paired-context.json
```

The [weighting check](../benchmarks/bioclaimbench/notice_sensitivity.py) verifies each pair and digest before averaging gains. In February, 293 notices covered 333 originals. The largest notice covered 32. Exact agreement improved by 35.74 percentage points per pair against Watch alone, or 30.03 points when each notice had equal weight. Leaving out one notice at a time gave 28.90 to 36.73 points per pair. Use this range to check sensitivity to individual notices.

### Does a later weekly snapshot find more articles?

The [December check](../benchmarks/bioclaimbench/notice-calendar-plan.json) fixed two local catalogs and the comparison windows before querying PubMed. Both catalogs include publisher updates retrieved on December 18. Their Watch inputs end on December 11 and 17 respectively. Comparing them measures the effect of a later Watch snapshot with the publisher supplement held fixed. It cannot establish what a user would have seen on December 11.

The [frozen PubMed projection](../benchmarks/bioclaimbench/pubmed-2026-12-17.json.gz) has 224 retraction notices and 1,522 errata by Date of Entry. Of 220 forward retraction links, one lacked a PMID. The remaining 219 had reciprocal links, covering 218 distinct originals. Excluding 27 erratum pairs with retraction markers on the original left 1,595 controls. Radar and the paper pack agreed on all 10,619 query lines for each catalog.

| PubMed entry | Pairs | Bundled, exact | Weekly, exact | Gained | Lost | Weekly, other notice | Weekly, no cue | Erratum pairs flagged |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dec 1–11 | 161 | 81 | 84 | 3 | 0 | 1 | 76 | 0/1,070 |
| Dec 12–17 | 58 | 35 | 35 | 0 | 0 | 0 | 23 | 0/525 |

The three new exact matches were [PMID 29130936](https://pubmed.ncbi.nlm.nih.gov/29130936/), [PMID 26721447](https://pubmed.ncbi.nlm.nih.gov/26721447/) and [PMID 34331923](https://pubmed.ncbi.nlm.nih.gov/34331923/). [PMID 36045415](https://pubmed.ncbi.nlm.nih.gov/36045415/) has two reciprocal links. Its citation yielded [one notice](https://doi.org/10.1186/s12917-026-06175-3) and missed [the other](https://doi.org/10.1186/s12917-026-06171-7). Crediting the article once would hide this gap.

~~~sh
python -m benchmarks.bioclaimbench.notice_calendar --tsv december.tsv
~~~

The [offline scorer](../benchmarks/bioclaimbench/notice_calendar.py) also checks 906 reciprocal pairs with entry dates from October 17 through December 17. For each pair it looks up the original PMID or DOI and the matching notice DOI in raw Watch retraction records. A mixed history or temporary removal can appear in the raw count while requiring separate review in the client. This comparison does not include publisher supplements.

| Follow-up | Pairs with enough observations | Too late to compare | Present on the first Friday | Present at follow-up |
| --- | ---: | ---: | ---: | ---: |
| Same day | 848 | 58 | 5 | 5 |
| 7 days | 761 | 145 | 5 | 18 |
| 28 days | 411 | 495 | 4 | 15 |

First Friday means the Friday on or after entry. Compare columns within each row. Longer windows have fewer eligible pairs. The December 17 Thursday capture is useful for checking presence but cannot provide a final full week. Two pairs already appeared in Watch before PubMed entry. These are database observation dates, and a missed link may reflect identifier differences, coverage or delay.

With the offline review bundle, the original catalog reads and ten dated projections can be checked again. Install the reviewed wheel with PyArrow, keep the checkout outside the evidence directory, and set `REVIEW` to the extracted bundle.

~~~sh
python -m benchmarks.bioclaimbench.notice_calendar \
  --bm "$(command -v bm)" --weekly "$REVIEW/examples/weekly/radar" \
  --projections "$REVIEW/evidence/projections"
~~~
