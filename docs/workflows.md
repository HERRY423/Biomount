# Carry evidence through a workflow

Check an existing nf-core or Bioconductor result with one portable lock. A comparison can use the result table directly, with optional snapshot evidence and manuscript bindings.

For multiple sources, a VCF, results and manuscript lines in one `biomount.lock`, use the [linked study walkthrough](planning.md#bind-sources-artifacts-and-the-manuscript).

## Check a real differential expression table

From the checkout with Biomount installed, run this example in a fresh directory. The [upstream fixture registry](../tests/upstream/sources.tsv) pins the nf-core test output and license. The example records a partial profile declaration from the fixture description. It replays the reported cells without rerunning the pipeline.

```bash
work=$(mktemp -d)
cp tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv "$work/result.tsv"
cd "$work"
printf '%s\n' '{"profile":"docker,test"}' > params.json
printf '%s\n' 'The selected row for ENSMUSG00000076613 is recorded in the review table.' > paper.md
bm lock --workflow nf-core/differentialabundance \
  --revision 9a84f4bf1e581425c0fcb7edcec772998265eeb1 --params params.json \
  --table result.tsv --key gene_id --row ENSMUSG00000076613 --taxon 10090 \
  --test padj '<' 0.05 --test log2FoldChange '>' 1 --public-table \
  --paper paper.md --bind result 1 ENSMUSG00000076613 fig1
bm publish --locked biomount.lock --out crate
bm publish --locked biomount.lock --verify crate
```

Expect one `still_holds` claim. For a separate proof use `bm claim --locked biomount.lock --out proof`. Inspect the manuscript link with `bm trace --locked biomount.lock`. Both sides use the same table for a single-file check. For a comparison between runs add `--before previous.tsv` and keep the row key, column meanings and measurement context consistent. A missing selected value such as `NA` produces `undetermined`. An absent or duplicate row fails selection. Add `--bh-family` only for a complete family as described below. Without it the check uses the reported adjusted value.

- Combine up to 128 typed tests on one unique row. Supply a JSON number for arithmetic or a string for a literal. The default claim is `result`. Use `--claim-id` to rename it or replace the tests with `--rules graph.json` from a [Claim Pack](claim-packs.md).
- Add `--with-study` to merge the standard public snapshot pair and `review.claim` in this directory. Use distinct claim IDs. Add optional `--paper` and repeated `--bind CLAIM LINE REFERENCE OUTPUT` to check line references. A figure name is a declared label.
- Keep the parameters file, tables, references, trace and manuscript under the lock directory. Use plain local paths. The [v2 lock](../schemas/lock-v2.schema.json) stores the selected values and rule graph. Protect the lock as carefully as the table. Each locked command rebuilds the selection from the named files and checks the lock bytes. Use `bm lock --check --expect SHA256` or `--expect-lock SHA256` from an independent channel to detect replacement of the entire directory.
- The default redacts the proof and blocks crate export. Use `--public-table` only after checking the selected rows, identifiers, labels and rules for disclosure. The local `publish` command writes a directory. It makes no upload.

## Legacy input contracts

The following sections cover standalone reference locks and existing workflow integrations. Return to the repository root before running them.

## A replayable reference lock

From the checkout, run this small offline example against a pinned public ClinVar VCF. The example declares a Sarek version for testing. Supply the actual version and parameters from your own workflow in production.

```bash
work=$(mktemp -d)
printf '%s\n' '{"clinvar_vcf":"clinvar_20261208_papu.vcf.gz","genome":"GRCh38"}' > "$work/params.json"
args=(--workflow nf-core/sarek --revision 3.5.1 --params "$work/params.json" \
      --root tests/upstream --out "$work/workflow.lock")
bm lock "${args[@]}"
bm lock "${args[@]}" --check
```

Pass an independently trusted SHA-256 with `--check --expect HEX` to detect replacement of both the lock and its inputs. Use a separate output path from the study's `biomount.lock`. Replay workflow locks with the same workflow command and `--check`. Use the unified command above to pass table evidence to `--locked`.

The reader accepts one JSON object up to 4 MiB. It binds the exact parameter bytes by digest. It records release labels and hashes each declared local file, including relative filenames inside extracted caches. Paths in parameters must stay under `--root` and use plain names without links. Examples include `vep_cache`, `vep_cache_version`, `clinvar_vcf`, `gnomad_vcf`, `gencode_gtf`, `gtf` and `fasta`. Use pre-staged local exports for remote references. Unsupported parameters have no reference semantics. An optional `--trace FILE` adds a Nextflow trace digest, task status counts and retry information. The trace describes a run and leaves attribution to individual claims open.

## Bind one upstream result

Use `--table FILE --key COLUMN --row ID --column FIELD --claim-id LABEL` with the same workflow arguments. Select a tab-separated output or a comma-separated file ending in `.csv`. The adapter requires a unique key throughout the table, exact headers and a present value. It records the table digest, row digest and original text. Add `--equals LITERAL` for a strict comparison.

| Workflow | Example contract | Optional check |
| --- | --- | --- |
| `nf-core/rnaseq` | Gene abundance matrix, gene ID and a sample column | `--taxon 10090` for mouse Ensembl gene IDs |
| `nf-core/differentialabundance` | Tested DESeq2 family with `pvalue` and `padj` | `--bh-family ids.txt` |
| `nf-core/sarek` | Flat annotation export with a unique allele key | `--assembly GRCh38` |
| `nf-core/raredisease` | Flat prioritization table with a unique allele key | `--assembly GRCh37` |

Use the exact keys produced by your workflow version. A multi-transcript result with repeated allele keys needs an explicit upstream selection or a unique composite column. Keep the original VCF and VEP cache pinned separately. A standalone binding records a local label. Add typed tests in the unified workflow to evaluate it with the [v3 engine](claims-v3.md).

- Supply an independent list of all tested IDs, one per line, for Benjamini–Hochberg verification. The adapter checks set equality and recomputes the adjusted probabilities for one family. Use only results with the same family and adjustment method. Filtered rows, missing values and rounded adjusted values can fail this strict check.
- For a genomic SPDI or `chrom-pos-ref-alt` row, `--assembly` requires local reference support. The adapter derives a GA4GH VRS 2.0 allele ID, contextual SPDI and refget sequence identifier. It fails when local normalization is unavailable. Raw VCF coordinates alone do not establish identity.
- For unversioned gene IDs, `--taxon` checks namespace syntax and records a Bioregistry resolver URL. Supported taxa are human (9606), mouse (10090), zebrafish (7955) and Arabidopsis (3702). Supported identifiers include HGNC, Ensembl gene, MGI, ZFIN gene and TAIR locus IDs. For an explicit gene-to-protein crosswalk, select the `uniprot_ids` column. Each pipe-separated UniProt accession becomes a CURIE bound to that table. Database membership, aliases, mapping accuracy and orthology require independent evidence.

Protect locks like the original inputs. A selected row, field or value can identify a sample.

## Seal a plan after a successful run

Install the plugin below and enable it in the pipeline configuration. Select a fresh study root with the [recipe](planning.md#write-a-recipe), local reference paths and any manuscript. Declare result paths relative to that root. Results must exist at workflow completion. The observer takes the workflow name and revision from the manifest and forwards supported reference parameters and labels. It checks the recipe and reference digests before running and again before sealing the results.

```bash
unset BM_LOCK_EXPECT BM_LOCK_OUT
export BM_LOCK_ROOT="$PWD" BM_LOCK_PLAN=plan.json
nextflow run main.nf && bm lock "$BM_LOCK_ROOT" --check
```

The plugin handles the `nf-core/sarek`, `nf-core/raredisease`, `nf-core/rnaseq`, `nf-core/differentialabundance` and `nf-core/scrnaseq` manifests. Declare the precise output files you use. The [contract test](../integrations/workflows/check-plan.sh) uses five manifest names with one small DSL2 flow and precomputed public files. It also checks failed runs and changed references. Run it with `bash integrations/workflows/check-plan.sh`. Full upstream pipeline runs and plugin registration remain separate work.

## Local Nextflow plugin and module

Install the [development plugin](../integrations/workflows/nf-biomount/Plugin.groovy) against the full Nextflow 25.10.4 distribution in a fresh home. Place this checkout's `bm` on PATH.

```bash
export NXF_HOME=$(mktemp -d)
sh integrations/workflows/nf-biomount/install.sh "$(command -v nextflow)"
export BM_LOCK_ROOT="$PWD" BM_LOCK_OUT="$PWD/workflow.lock"
```

For reference-only operation leave `BM_LOCK_PLAN` unset. Declare `plugins { id 'nf-biomount@0.1.0' }` in the Nextflow configuration. At session creation the plugin forwards only supported reference parameters over stdin and uses the pipeline manifest name and version. It requires at least one local reference. On replay set `BM_LOCK_EXPECT` to the trusted lock digest. Check the Nextflow exit code. A mismatched pin aborts the session. The plugin observes configuration at startup. A later parameter change or alternate runtime file needs separate evidence.

Include [UTILS_BIOMOUNT](../integrations/workflows/subworkflows/utils_biomount/main.nf) at the end of a flow. Pass a channel containing the baseline directory, current directory and JSON graph as one tuple, plus a Boolean for local crate export. [BIOMOUNT_VERIFY](../integrations/workflows/modules/biomount/verify/main.nf) runs an uncached evaluation and a second pass over its output. For public evidence, enable crate export to also build and verify a [BCR and RO-Crate](bcr.md). The crate covers the claim comparison. The reference lock stays separate. Preserve both artifacts. These are local prototypes awaiting upstream review.

## Reproduce the engine check

With the optional tools installed, run `bash integrations/workflows/check.sh` from the checkout on Linux. The [check](../integrations/workflows/check.sh) uses a minimal DSL2 flow, an example manifest, a public ClinVar VCF and two historical snapshots. It exercises the plugin with correct and incorrect pins, compares Nextflow and [Snakemake](../integrations/workflows/Snakefile) summaries byte for byte, replays the proof and renders all four statuses with [MultiQC custom content](../integrations/workflows/summary_mqc.py). A successful replay can contain false or unknown claims. Use the summary to decide your release policy.

The local check uses Nextflow 25.10.4, Snakemake 9.13.7, MultiQC 1.32 and miniwdl 1.13.1. The [WDL 1.2 task](../integrations/workflows/verify.wdl) receives a static check. Its runtime requires directory inputs and a runner with Biomount installed. Full nf-core pipelines, cloud runners and community registration need separate validation.
