# Carry evidence through a workflow

Pin the local references a workflow declared, bind a claim label to one exact result cell, and replay a graph against two verified snapshots. Keep running your existing analysis in nf-core or Bioconductor.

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

Pass an independently trusted SHA-256 with `--check --expect HEX` to detect replacement of both the lock and its inputs. Use a separate output path from the study's `biomount.lock`. Replay workflow locks with the same workflow command and `--check`. The study option `--locked` expects a pair of snapshots and rules.

The reader accepts one JSON object up to 4 MiB. It binds the exact parameter bytes by digest. It records release labels and hashes each declared local file, including relative filenames inside extracted caches. Paths in parameters must stay under `--root` and use plain names without links. Examples include `vep_cache`, `vep_cache_version`, `clinvar_vcf`, `gnomad_vcf`, `gencode_gtf`, `gtf` and `fasta`. Use pre-staged local exports for remote references. Unsupported parameters have no reference semantics. An optional `--trace FILE` adds a Nextflow trace digest, task status counts and retry information. The trace describes a run and leaves attribution to individual claims open.

## Bind one upstream result

Use `--table FILE --key COLUMN --row ID --column FIELD --claim-id LABEL` with the same workflow arguments. Select a tab-separated output or a comma-separated file ending in `.csv`. The adapter requires a unique key throughout the table, exact headers and a present value. It records the table digest, row digest and original text. Add `--equals LITERAL` for a strict comparison.

| Workflow | Example contract | Optional check |
| --- | --- | --- |
| `nf-core/rnaseq` | Gene abundance matrix, gene ID and a sample column | `--taxon 10090` for mouse Ensembl gene IDs |
| `nf-core/differentialabundance` | Tested DESeq2 family with `pvalue` and `padj` | `--bh-family ids.txt` |
| `nf-core/sarek` | Flat annotation export with a unique allele key | `--assembly GRCh38` |
| `nf-core/raredisease` | Flat prioritization table with a unique allele key | `--assembly GRCh37` |

Use the exact keys produced by your workflow version. A multi-transcript result with repeated allele keys needs an explicit upstream selection or a unique composite column. Keep the original VCF and VEP cache pinned separately. External cell bindings are local evidence labels. The [v3 evaluator](claims-v3.md) still requires its typed snapshot records for a machine-grounded verdict.

- Supply an independent list of all tested IDs, one per line, for Benjamini–Hochberg verification. The adapter checks set equality and recomputes the adjusted probabilities for one family. Use only results with the same family and adjustment method. Filtered rows, missing values and rounded adjusted values can fail this strict check.
- For a genomic SPDI or `chrom-pos-ref-alt` row, `--assembly` requires local reference support. The adapter derives a GA4GH VRS 2.0 allele ID, contextual SPDI and refget sequence identifier. It fails when local normalization is unavailable. Raw VCF coordinates alone do not establish identity.
- For unversioned gene IDs, `--taxon` checks namespace syntax and records a Bioregistry resolver URL. Supported taxa are human (9606), mouse (10090), zebrafish (7955) and Arabidopsis (3702). Supported identifiers include HGNC, Ensembl gene, MGI, ZFIN gene and TAIR locus IDs. For an explicit gene-to-protein crosswalk, select the `uniprot_ids` column. Each pipe-separated UniProt accession becomes a CURIE bound to that table. Database membership, aliases, mapping accuracy and orthology require independent evidence.

Protect locks like the original inputs. A selected row, field or value can identify a sample.

## Local Nextflow plugin and module

Install the [development plugin](../integrations/workflows/nf-biomount/Plugin.groovy) against the full Nextflow 25.10.4 distribution in a fresh home. Place this checkout's `bm` on PATH.

```bash
export NXF_HOME=$(mktemp -d)
sh integrations/workflows/nf-biomount/install.sh "$(command -v nextflow)"
export BM_LOCK_ROOT="$PWD" BM_LOCK_OUT="$PWD/workflow.lock"
```

Declare `plugins { id 'nf-biomount@0.1.0' }` in the Nextflow configuration. At session creation the plugin forwards only supported reference parameters over stdin and uses the pipeline manifest name and version. It requires at least one local reference. On replay set `BM_LOCK_EXPECT` to the trusted lock digest. Check the Nextflow exit code. A mismatched pin aborts the session. The plugin observes configuration at startup. A later parameter change or alternate runtime file needs separate evidence.

Include [UTILS_BIOMOUNT](../integrations/workflows/subworkflows/utils_biomount/main.nf) at the end of a flow. Pass a channel containing the baseline directory, current directory and JSON graph as one tuple, plus a Boolean for local crate export. [BIOMOUNT_VERIFY](../integrations/workflows/modules/biomount/verify/main.nf) runs an uncached evaluation and a second pass over its output. For public evidence, enable crate export to also build and verify a [BCR and RO-Crate](bcr.md). The crate covers the claim comparison. The reference lock stays separate. Preserve both artifacts. These are local prototypes awaiting upstream review.

## Reproduce the engine check

With the optional tools installed, run `bash integrations/workflows/check.sh` from the checkout on Linux. The [check](../integrations/workflows/check.sh) uses a minimal DSL2 flow, an example manifest, a public ClinVar VCF and two historical snapshots. It exercises the plugin with correct and incorrect pins, compares Nextflow and [Snakemake](../integrations/workflows/Snakefile) summaries byte for byte, replays the proof and renders all four statuses with [MultiQC custom content](../integrations/workflows/summary_mqc.py). A successful replay can contain false or unknown claims. Use the summary to decide your release policy.

The local check uses Nextflow 25.10.4, Snakemake 9.13.7, MultiQC 1.32 and miniwdl 1.13.1. The [WDL 1.2 task](../integrations/workflows/verify.wdl) receives a static check. Its runtime requires directory inputs and a runner with Biomount installed. Full nf-core pipelines, cloud runners and community registration need separate validation.
