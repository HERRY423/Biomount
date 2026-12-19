# Review upstream evidence with a Claim Pack

Run a public case from a checkout or from a wheel that includes the native packs. The file registry, source digests, licenses and five offline examples ship with this build. The released 0.4.0 wheel predates them.

```sh
python -m biomount pack list
python -m biomount pack run protein/af3-design --demo --out confidence.json --summary
python -m biomount pack run protein/af3-design --demo --check confidence.json --summary
```

The example reads a published AlphaFold 3 confidence file. Its ipTM is 0.87 and its largest off-diagonal pair-minimum PAE is 0.89 Å. Both checks pass. Open `confidence.json` to see why the published 865 nM observation stays out of the binding verdict. One protein in the prediction has 62 residues. Its reference counterpart has 70.

Run any of the following with `bm pack run NAME --demo`. The command verifies the bundled example bytes, runs the policy and checks the result against a reviewed receipt digest. Remove `--demo` to supply your own files.

| Native pack | Finding in its public example |
| --- | --- |
| `acmg/clingen-svi-bayesian` | One gnomAD v4 allele fails the screen. The other 21 lack sufficient evidence. |
| `rnaseq/nf-core-de` | All 982 gene IDs match the independently rebuilt inventory. BH passes on 960 rows. Disabling Cook filtering restores all 22 missing raw p-values. |
| `protein/af3-design` | Prediction confidence passes. A different component leaves binding undetermined. |
| `paper/live-shield` | One retraction and one reinstatement point to different original works. |
| `target/evidence-graph` | Three checks pass. The median Chronos effect across all 1,178 models in DepMap 24Q4 is −0.20591, above the −0.5 cutoff. |

`bm pack lint NAME` prints the policy and its replay result. `bm pack install NAME --out policy.json` saves a local data-only copy. Add `--installed policy.json` on later runs to require the same policy. `--set FIELD=VALUE` changes an allowed setting for that run. Keep the resulting receipt private. It binds all file digests, the policy, the settings and the result. `--check` recomputes it. The command exits with 2 on an invalid input or mismatch. A valid review of a failed condition succeeds as a command. Read `result.status` or use `--summary` to decide what to do with the finding.

## Allele and population evidence

```sh
bm pack run acmg/clingen-svi-bayesian annotated.vcf.gz \
  --source population=population.vcf.gz --source criteria=evidence.tsv \
  --set assembly=GRCh38 --out allele-review.json
```

Use one primary VCF with declared INFO fields. An optional second VCF can supply gnomAD frequencies for the same build, position, REF and ALT. The reader separates alternate alleles and retains AF, CLNSIG, VEP CSQ, REVEL and supported FAF95 maxima. It checks declared cardinality and uses VEP allele numbers when available. An ambiguous edit fails closed. The screen uses the largest available FAF95 from supported fields, with separate defaults of 0.001 for FAF95 and 0.05 for observed AF. Missing values stay missing.

We checked the first 203 complete BGZF blocks of the [1000 Genomes Phase 3 sites file](https://www.internationalgenome.org/data-portal/data-collection/phase-3). The prefix contained 89,199 complete records. We set aside 53 rows containing symbolic alleles before running the screen. The remaining 89,146 rows included 511 multiallelic sites. Across nine batches and one compressed file, all 89,675 ALT frequencies matched their original positions and the published allele counts within the printed precision. The [small regression fixture](../tests/upstream/1000G-phase3-NOTICE) retains four blocks. These checks cover a contiguous chromosome 1 sample. They measure data preservation and say nothing about clinical sensitivity.

### Check a real population match

```sh
bm pack run acmg/clingen-svi-bayesian tests/upstream/clinvar_20261215_grch38_window.vcf \
  --source population=tests/upstream/gnomad-genomes.1.vcf --out matched.json
```

The [NCBI control](../tests/upstream/NCBI-TERMS) contains all 55 ClinVar records in the GRCh38 interval spanned by 22 gnomAD v4 records. Matching on position alone gives 32 pairs with 14 different alleles. Matching on rs ID gives 21 pairs with six mismatches and three missed matches. Full identity gives 18 exact pairs, 15 with FAF95. At position 55,039,907, [VCV000927151](https://www.ncbi.nlm.nih.gov/clinvar/variation/927151/) and [VCV003071132](https://www.ncbi.nlm.nih.gov/clinvar/variation/3071132/) share rs1479030404. Only G>A has a population record here. G>T retains a missing frequency.

Seven records carry the ClinVar dispute flag. One of them also exceeds the frequency threshold. The detailed receipt preserves both flags, while the mutually exclusive summary counts that row once as a failed screen. The gnomAD site summary `revel_max` cannot by itself assign a score to a specific transcript. This comparison supplies no posterior.

### Review the score

An optional curated table has unique `evidence_id` values and columns `allele`, `criterion` and `independence_group`. Copy the exact allele key such as `GRCh38:1-110064634-G-A` from a first run. The reader rejects duplicate criteria and repeated declared independence groups for a site. A reviewer must establish actual independence, applicability and phenotype relevance.

The [scoring table](../biomount/_evidence/svi_adapter.py) uses [Tavtigian et al.](https://pubmed.ncbi.nlm.nih.gov/32720330/) point weights and [Pejaver et al., Table 2](https://pubmed.ncbi.nlm.nih.gov/36413997/) REVEL intervals. PP3/BP4 are reserved for the selected missense annotation. Multiple transcripts require one qualifying MANE Select annotation. The illustrative multiplier is `350 ** (points / 8)`, with prior 0.1 by default. Mixed directions, clinical disputes, incomplete inputs and failed frequency or filter checks suppress the posterior. Status describes this configured research screen. Clinical classification requires expert assessment.

### How much does transcript selection matter?

The [fixed comparison](../benchmarks/bioclaimbench/vep-plan.json) drew ten missense SNVs in each of six reporting strata from the first 100,000 GRCh38 records of the December 15, 2026 ClinVar weekly file. It spans 47 genes on chromosome 1. The strata set the sampling quotas. They do not serve as independent truth for a predictor that may share evidence with ClinVar.

| Ensembl release 116 lookup | Exact allele | Selected transcript with REVEL | Wrong point weights using the largest score in the response |
| --- | ---: | ---: | ---: |
| By rs identifier | 57/60 | 45/57 | 11/57 |
| By explicit allele, exploratory repeat | 60/60 | 48/60 | 9/60 |

For three rs identifiers the returned alternate was different. The [second lookup](../benchmarks/bioclaimbench/vep-sensitivity.json) recovered all three and retained the MANE results for all 57 shared alleles. Even after matching the allele, nine records had a score on another transcript while the selected transcript lacked one. No posterior was emitted in this panel because population evidence was absent.

In the separate PCSK9 example, all 14 scored substitutions had reciprocal versioned Ensembl and RefSeq annotations. The independently retrieved scores equalled the gnomAD maxima. The population VCF alone contributed zero transcript scores. Two insertions had equivalent edited sequences with offsets of 4 and 13 bases. These were checked separately and excluded from SNV scoring. The gnomAD VEP header describes 46 columns while scored rows contain 48. The reference check reads only the leading fields through MANE Select.

See the [aggregate results](../benchmarks/bioclaimbench/vep-review.json) and [offline comparator](../benchmarks/bioclaimbench/vep_review.py). Run `python -m benchmarks.bioclaimbench.vep_review tests/upstream/gnomad-genomes.1.vcf clinvar_20261215.vcf.gz --requests` to list the public Ensembl requests. Save each response under the listed name and replace `--requests` with `--responses DIR --bm /path/to/bm` to repeat the comparison. The comparator derives CSQ rows from VEP JSON and checks reference bases against the sequence endpoint. It reruns the offline pack with reversed, repeated, site-only and deliberately inconsistent annotations. Live answers can change across releases. No per-transcript API responses are bundled.

## Differential expression and donor identity

```sh
bm pack run rnaseq/nf-core-de results.tsv --source family=feature-ids.txt \
  --source design=cells.h5ad --source samples=sample-sheet.csv \
  --set donor=donor --set condition=condition --set model=independent
```

Start with the unmodified nf-core differentialabundance DESeq2 table. The reader accepts `gene_id`, `gene`, `gene_name`, `feature_id` or `Geneid` as a unique key. For the original checkout example run `bm pack run rnaseq/nf-core-de tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv`. Supply the independent complete family as one ID per line with no header to check inventory equality. Benjamini–Hochberg uses the reverse cumulative minimum over eligible tests and propagates rounding uncertainty from the displayed probabilities.

| Observed fields | Interpretation |
| --- | --- |
| Zero `baseMean` and both probabilities absent | Zero mean |
| Both absent with `cook_outlier` or `cooksOutlier` true | Reported Cook exclusion |
| Both absent without an identifying diagnostic | Cause unresolved |
| Raw p present and adjusted p absent | Look for an independent filtering flag or a matched refit. Otherwise the adjustment universe remains unresolved. |

### Tell Cook filtering from independent filtering

In the R session with your trusted fitted DESeq2 object, use the [export helper](../biomount/deseq2_diagnostics.R) with the original contrast and filtering alpha. It uses the standard Wald contrast, default Cook cutoff, base mean filter and BH adjustment. It requires `digest` and an uncompressed results table. The output contains gene IDs and statistics. Protect it with the results.

```r
source("biomount/deseq2_diagnostics.R")
biomount_deseq2_diagnostics(dds, c("condition", "treated", "control"),
                            "results.tsv", "diagnostics.tsv", alpha = 0.1)
```

```sh
bm radar results.tsv --diagnostics diagnostics.tsv
bm pack run rnaseq/nf-core-de results.tsv --source diagnostics=diagnostics.tsv \
  --source family=feature-ids.txt --out checked.json
```

Biomount checks the table digest, every gene ID, original probabilities, printed precision and BH both with and without independent filtering. `cook_outlier_replayed` requires a restored raw p-value and a Cook distance above the cutoff. `independent_filter_replayed` requires a restored adjusted p-value and a mean below the filter threshold. Inline flags alone produce `*_reported`. Review the fit provenance separately. A sidecar and a table from the same writer can be replaced together. The pack's `alpha` setting selects directions to count. Supply the original filtering alpha to the R helper even if your reporting threshold differs.

The nf-core example uses a six-sample pipeline test with simulated transcript lengths. The [reproduction script](../scripts/verify_nf_core_de.R) checks the pinned matrix, sample sheet, contrast, lengths and unmodified results. It rebuilds `~ 0 + treatment` with DESeq2 1.34.0 and ashr 2.2.54. All 982 IDs and five printed columns match. The 22 exclusions have Cook distances above 18. The original table alone leaves all 22 unresolved. To regenerate both files in that [pinned environment](../.github/workflows/native-parity.yml), run from the repository root.

```sh
Rscript --vanilla scripts/verify_nf_core_de.R nf-core-replay
bm radar tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv \
  --diagnostics nf-core-replay/nf-core-diagnostics.tsv
```

The [paired airway check](../tests/native-ci/filtering.sh) uses all 63,677 rows from four paired cell lines with `~ cell + dex`. In DESeq2 1.46.0, 18,018 tests retained adjusted probabilities, 15,451 recovered them only with independent filtering disabled and 30,208 rows had zero mean. Each excluded row is checked by ID and line against R.

The same check refits those eight libraries with `~ dex`, deliberately ignoring the four pairs. Both tables pass BH validation. With the sample sheet and declared model, the pack flags `unmodeled_pairing` for the second fit. Of 17,968 genes with adjusted probabilities in both fits, 1,636 change sides at 0.1. Another 30 are selected in one fit and lack an adjusted probability in the other. These counts measure sensitivity to the model specification. They do not identify true positives.

| Airway fit | Has adjusted p | Cook exclusions | Independent filter | Adjusted p < 0.1 |
| --- | ---: | ---: | ---: | ---: |
| Paired by cell line | 18,018 | 0 | 15,451 | 4,820 |
| Pairing ignored | 18,585 | 51 | 14,833 | 3,384 |

To rerun the design screen in the output directory of the check, use the original column names.

```sh
bm pack run rnaseq/nf-core-de results.tsv --source family=family.txt \
  --source diagnostics=diagnostics.tsv --source design=design.tsv \
  --set donor=cell --set condition=dex --set model=donor_blocked \
  --set require_design=true --set alpha=0.1 --summary
```

### Check the observation unit

An H5AD file is enough to check replication before fitting a model. Install `python -m pip install '.[h5]'` from the checkout. The adapter reads observation metadata in modern groups or a legacy compound table, including the selected category dictionaries. It hashes the full file for replay and leaves the expression array unopened.

```sh
bm pack run rnaseq/nf-core-de tests/upstream/SRR28679759_filtered_matrix.h5ad --summary
bm pack run rnaseq/nf-core-de kang_2018.h5ad \
  --set donor=replicate --set condition=label --set model=independent --summary
```

The first input is an unmodified nf-core scrnaseq output. It has 7,373 cells and one sample. Without donor and condition labels it returns `undetermined`. If the file has `sample`, join a sheet with exactly one row per observed sample using `--source samples=...`. The command never guesses which column denotes an individual.

For the second command, use the [H5AD distributed by scverse](https://exampledata.scverse.org/pertpy/kang_2018.h5ad) for [Kang et al.](https://doi.org/10.1038/nbt.4042). All 24,673 observations map to single cells in the [author's GEO table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/GSE96583_batch2.total.tsne.df.tsv.gz). The two exports use different barcode suffixes. Using the bare barcode would merge 234 pairs across conditions, 207 of them across different donors. Keeping the condition yields unique matches. The donor mapping derived from the 12,315 controls holds for all 12,358 observations in the second condition.

There are eight donors in both arms. Each donor and condition accounts for 461 to 2,738 cells. Changing the model declaration leaves those observations intact.

| Declared model on this H5AD | Result | What to check |
| --- | --- | --- |
| `independent` | Falsified | Cells repeat within donor and condition. Donors also occur in both arms. |
| `pseudobulk` | Falsified | The file still contains cell rows. Inspect the actual aggregated design and its pairing. |
| `donor_blocked` | Undetermined | The arms are connected. The declaration alone leaves within-donor, within-condition dependence unresolved. |

To repeat the [comparison](../benchmarks/bioclaimbench/donor_review.py), put both original files under their original names in one directory. The [recorded report](../benchmarks/bioclaimbench/donor-review.json) contains the input digests and aggregate counts. The GEO export includes 3,169 doublets, 1,217 ambiguous calls and six additional singlets absent from the H5AD. The two files represent the same study.

```sh
python -m benchmarks.bioclaimbench.donor_review "$DIRECTORY" --bm "$(command -v bm)"
```

Design-only runs always leave the test family and adjusted probabilities unverified. To audit a fitted result, give its full table as the main input and use `--source design=...` for an H5AD or a design table with an observation ID, donor and condition. `--set require_design=true` makes missing design evidence explicit. Model fitting stays in the upstream workflow.

## Prediction confidence and affinity

```sh
bm pack run protein/af3-design summary_confidences.json \
  --source model=job_request.json --source binding=assays.tsv \
  --set min_iptm=0.8 --set max_pae=5
```

The primary file can also be a Boltz confidence JSON. Global and weakest available chain-pair ipTM are checked separately. For AlphaFold 3 the PAE statistic is the maximum of the reported off-diagonal chain-pair minima. This statistic alone cannot characterize the whole interface. Boltz PDE and PAE are different quantities. For a separate PAE observation pass `--source pae=pae.json` with `summary_sha256` and `interface_pae_angstrom`. A reported clash or low pLDDT can also fail confidence.

To audit the same molecules across prediction and assay, pass a single unmodified AlphaFold Server protein job with `sequence` and `count` for each chain. Alternatively supply a reviewed TSV with `component_id`, `summary_sha256`, `job_sha256` and `component`, one row per copy. Use the SHA-256 of decompressed input bytes for each file. Protein identifiers are `protein:<length>:<sha256>` over the uppercase one-letter sequence with no whitespace. For ligands use `ligand:<sha256>` over the same independently reviewed, fully specified chemical representation in both inventories. Identity depends on that representation and the supplied records. Review any modifications, preparation and conditions before combining measurements.

| Assay columns | How Biomount uses them |
| --- | --- |
| `assay_id`, `summary_sha256`, `unit`, `relation`, `kd` | Each observation needs its own ID, the summary digest and a positive exact value with relation `=` in M, mM, uM, µM, nM or pM. An old five-column table displays converted values with `missing_identity`. |
| `endpoint`, `job_sha256`, `reference` | Supply `Kd`, the matching job digest and an independent measurement reference. Ki, IC50, bounds and mismatched file digests are rejected. |
| `components`, `identity` | List comma-separated component identifiers from the assay record, including repeated copies, in any order. Only `assayed` observations with matching components count. Set `reference` for a comparison using a reference structure. |

Matched replicates on both sides of the default 100 nM cutoff produce conflicting binding evidence. An empty set of matches leaves binding undetermined. The [demo measurement](https://doi.org/10.1073/pnas.0605652103) is the 865 ± 78 nM value in Table 1 for NBP4(3–82) and IGF1. The [1WQJ reference](https://www.rcsb.org/structure/1WQJ) identifies two chains of 80 and 70 residues. The prediction job contains 80 and 62. The receipt keeps the number with `component_mismatch`. Even a perfect reference match would need evidence about the actual assayed material.

### When the structure name agrees but the molecules differ

The [identity panel](../tests/af3-identities.json) pairs 16 real [AlphaFold Server summaries and job digests](https://github.com/luwei0917/AlphaFold3_PPI/tree/41d8f499109b3001b909e6e0cb7e1dd7c9900107/SSIPe_AF3_WT_results) with canonical polymer digests from RCSB PDB. The 14 deliberately selected mismatches all pass the confidence checks. The original job files and the reviewed digest inventories give identical results for the audited fields. The panel contains no raw sequences.

Both predicted polymer digests agree with the two entities in [1LFD](https://www.rcsb.org/structure/1LFD). The predicted ipTM of 0.62 misses the confidence threshold. Independently, [Vetter et al., Section 2](https://doi.org/10.1016/S0014-5793%2899%2900555-4) used full-length Ras for the biochemical comparison. The [deposited chain](https://data.rcsb.org/rest/v1/core/polymer_entity/1LFD/2) has only 167 residues. The test supplies no affinity for this pair. This leaves binding undetermined even with both structural identifiers resolved.

For [1A4Y](https://www.rcsb.org/structure/1A4Y) the prediction passes with ipTM 0.92 and both canonical polymer digests match. The [original measurement](https://pubmed.ncbi.nlm.nih.gov/2706246/) reports Ki. Even when the negative control deliberately marks this record as directly assayed, the pack rejects the endpoint and emits no binding verdict from it. This panel exercises mismatches and abstentions. It does not establish sensitivity to confirmed binding.

Only three pairs carry published reference measurements. The [original study](https://doi.org/10.1073/pnas.0900947106) reports two values below the default cutoff. The corresponding models each contain one 84-residue component where the measured domain has 85 residues. The check keeps both observations visible and leaves affinity undetermined.

| Structure | Predicted lengths | Deposited lengths | Reported Kd |
| --- | ---: | ---: | ---: |
| [1WQJ](https://www.rcsb.org/structure/1WQJ) | 62, 80 | 70, 80 | [865 ± 78 nM](https://doi.org/10.1073/pnas.0605652103) |
| [3EQS](https://www.rcsb.org/structure/3EQS) | 11, 84 | 12, 85 | 3.3 nM |
| [3EQY](https://www.rcsb.org/structure/3EQY) | 12, 84 | 12, 85 | 8.9 nM |

The comparison uses the complete digest multiset. Lengths help explain a mismatch. Canonical polymer digests alone cannot establish assay identity, modification state or sample quality. Run `python -m pytest -q tests/test_native_packs.py -k identity_panel` to confirm that even a contradictory `assayed` flag cannot override a mismatch.

## Citation and identifier changes

```sh
bm pack run paper/live-shield references.bib manuscript.qmd --out citations.json
```

The claim is “this text has at least one review candidate.” A hit supports that claim. No match leaves it undetermined. Inspect the type, line and action before editing a paper. This pack accepts the [catalog and window options](radar.md) of `bm radar`.

Look up the original work by both DOI and PMID when possible. A `notice_direction` result points to two publisher pages. Open both before attributing an update to a specific article. A `notice_history` result keeps a retraction and reinstatement together. A `temporary_removal` flag calls for a check of the publisher's timeline. See [how the catalog connects citations and notices](radar.md#follow-a-citation-to-its-notice) for source dates and a paired coverage check.

## Quantitative target evidence

```sh
bm pack run target/evidence-graph association.parquet \
  --source gtex=gtex.gct.gz --source chronos=CRISPRGeneEffect.csv --source models=Model.csv \
  --source uniprot=uniprot.dat.gz --set gene=ENSG00000213281 \
  --set disease=EFO_0000222 --set protein=P01111 --set tissue=Liver
```

Select one direct overall association in an Open Targets Parquet shard or JSON Lines export. Install `.[columnar]` for Parquet. The reader joins UniProtKB flat text or JSON to one human Ensembl gene and Entrez ID, checks the symbol in a GTEx median TPM GCT 1.2 file and computes the median observed Chronos gene effect for the matching column. Review all model and missing counts. The example preserves one column, `NRAS (4893)`, for **every model** in [DepMap 24Q4 Public](https://doi.org/10.25452/figshare.plus.27993248.v1). All 1,178 rows have a value. The 11-row portal fixture remains a regression test for missing observations.

The optional `models` file connects each `ModelID` to one `PatientID`. A mixed, incomplete or duplicate mapping fails the review. The primary check still applies `min_models` and `max_effect` to the measured model panel. To check whether repeated sampling changes that result, the reader takes the median within each observed patient group and then the median across groups. No identifiers appear in the result. The command summary and mounted screen return `patient_weighting_agrees` for a mapped panel. A value of `false` means the two medians fall on different sides of the cutoff. A null value means there were too few measured models for the primary decision.

Here 41 of 1,129 groups have multiple measured models. The equally weighted group median is −0.20536. Both miss the −0.5 cutoff. This all-model panel pools lineages. The separate GTEx tissue and Open Targets disease settings do not select a cancer cohort. Use a documented cohort if that is the question.

To exercise the warning, use the same five files with a cutoff deliberately placed between the two medians. From a checkout, run the following in a subshell.

```sh
(
  cd biomount/data/pack-controls || exit 1
  bm --mode offline pack run target/evidence-graph association.jsonl \
    --source gtex=expression.gct --source chronos=CRISPRGeneEffect-NRAS.csv \
    --source models=model-groups.csv --source uniprot=protein.dat \
    --set gene=ENSG00000213281 --set disease=EFO_0000222 --set protein=P01111 \
    --set tissue=Liver --set max_effect=-0.2056 --summary
)
```

The model check passes and `patient_weighting_agrees` is false. The example illustrates why a team should decide how to weight repeated samples before examining effects. The pinned demo keeps the original −0.5 threshold.

The packaged model map uses local group numbers in order of appearance. To verify the projection, stage the original [CRISPRGeneEffect.csv](https://ndownloader.figshare.com/files/51064667) and [Model.csv](https://ndownloader.figshare.com/files/51065297) from the same release alongside the other files below.

The other three example rows retain the public identifiers and measured values needed for the join. [Source hashes](../biomount/data/pack-controls/sources.json) identify their parent files. Run `python scripts/pack_controls.py downloads` to regenerate the projections in memory and compare them with the installed examples. Use `association.parquet`, `gtex.gct.gz` and `uniprot.dat.gz` under `downloads`. The same check rebuilds the protein control using `fold_ssipe_1wqj_job_request.json` plus RCSB [entity 1](https://data.rcsb.org/rest/v1/core/polymer_entity/1WQJ/1) and [entity 2](https://data.rcsb.org/rest/v1/core/polymer_entity/1WQJ/2) saved as `1wqj-1.json` and `1wqj-2.json`. It checks the canonical sequence digests and uses the published Table 1 value transcribed in the script.

## Replay an earlier graph

The [review-stars pack](../packs/clinvar/review-stars/1.0.0.json) checks two statements about a single BRAF record. ClinVar VCV000598618 moved from revision 1 to revision 10. The review level rose from one star to two. The claim “below two” failed. “At least one” still held.

From a checkout, run the following commands with fresh output paths.

```sh
bm pack lint clinvar/review-stars
bm pack install clinvar/review-stars --out review-stars.json \
  --sha256 e9301dd731a861947c3fd210c94ec732858ce977c4fd5a9795fec53d826050da
bm init pair
bm claim --baseline pair/baseline --current pair/current --rules review-stars.json --out evaluation
```

For this historical pack each command checks the [local registry](../packs/registry.json), verifies the pack bytes, validates the field list and v3 graph, then evaluates both pinned evidence inputs. It checks the resulting proof and read receipts against every expected claim status. A missing field or unresolved outcome blocks installation. Success writes only the reviewed v3 graph into a **new file**. Keep the JSON printed by install to link its pack SHA-256 and rules SHA-256 to your run.

The reader selects the packaged registry or its checkout equivalent. To select a different reviewed registry, pass `--registry /path/to/packs/registry.json`. Choose an independent SHA-256 pin when receiving material from another party. Anyone replacing both registry and pack could otherwise change the declared expectations. A passing check establishes agreement with a specific fixture pair. New cohorts and releases need their own evaluation.

## Use another row

The [registry](../packs/registry.json) contains five native policies, five classic graphs and five linked plans. The classic graphs include the two historical ClinVar packs `clinvar/review-stars` and `clinvar/uncertain`. The remaining three ship with small synthetic before and after tables that exercise the rules.

| Pack | Inputs to supply |
| --- | --- |
| `rnaseq/upregulated` | Gene ID, reported adjusted probability and log fold change |
| `rnaseq/robust-de` | Gene ID, reported effect and adjusted values, edgeR, donor count and leave-one-out summaries |
| `variant/frequency-filter` | Variant key, reported frequency, allele number and filter status |

Run `bm pack install rnaseq/upregulated --out up.json` in the checkout. Replace the two `--test` arguments in the [table example](workflows.md) with `--rules /absolute/path/to/up.json` and bind the claim as `upregulated` instead of `result`. The lock binds `@row` to the requested key value. Inspect the exact field names and cutoffs in the installed graph. The checks compare supplied summaries. The workflow producing those summaries remains responsible for the model, donor independence and leave-one-out fits.

## Generate a linked plan

Run `bm pack install target/validation-dossier --row Target-A --out plan.json` in the checkout. Review the generated private [plan](planning.md) and the example columns in the pack's `controls`. Supply `evidence.tsv` with `item_id` and the referenced fields. For a BH check supply `family.txt` with every tested identifier, one per line. Move the inputs and recipe to a fresh directory and run `bm lock --root DIRECTORY --plan plan.json`. Check permissions and consent before choosing a public plan.

| Linked template | What the control checks |
| --- | --- |
| `acmg/clingen-bayesian` | A declared prior and supplied independent likelihood ratios. Clinical interpretation needs separately calibrated evidence and expert review. |
| `rnaseq/donor-review` | A declared BH family, sign agreement, reported donor count and supplied omission summaries |
| `target/validation-dossier` | Completeness and status flags of supplied target records |
| `paper/retraction-shield` | Supplied citation, identifier and variant status flags |
| `protein/design-evidence` | Ranges and completeness of reported prediction metrics and validation records |

These templates run positive and negative synthetic controls through the linked reader before installation. Thresholds are examples. Supply dated source records and justify the cutoffs for your study. The templates do no external lookup, clinical grading or model fitting.

## Contribute a rule

1. Start with an explicit record, selector, field and threshold. Choose a public, redistributable pair of historic revisions. Document the provider, both revisions, extraction and licensing. Keep all patient data and credentials out of the submission.
2. Place a data-only JSON object at `packs/NAMESPACE/NAME/MAJOR.MINOR.PATCH.json`. Use the example's seven keys, sorted distinct fields, accountable maintainer handles, two ordered snapshot IDs, and an expected status for every claim ID. Give the baseline and current observations independent review. Include a counterexample and stable control where available.
3. Register the exact file's SHA-256 and version. Preserve LF line endings. The reviewer supplies `--fixture DIRECTORY` containing `baseline/` and `current/` for other public studies. Omitting it selects the package's digest-pinned BRAF exercise. Paths and executable hooks in a pack are rejected.
4. Adapt the [CI template](../packs/claim-pack-ci.yml) with the reviewed name and independent pin. Keep changes to old versions out of the PR. Ask a project reviewer outside the author group to check the selected records, test coverage, scientific wording and provenance before accepting a change. The template is available for local adoption.

## Version and retirement policy

Change the major version for threshold changes, different selectors, renamed outputs or altered decisions. Additive independent claims use a minor release. A patch can correct documentation or contact information while preserving the graph. Keep each released file immutable and update the registry pointer for new installs. Preserve the old registry revision for replay. Setting `deprecated` to true keeps lint available and blocks fresh installs. Record the reason and a supported successor in the change. The registry is local and data-only.
