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

Supply a manifest name such as `nf-core/rnaseq` or `example-lab/study.v2`. The adapter stores this `owner/workflow` label as provenance. It never fetches code or opens a path from it. Declare the precise output files you use. The [contract test](../integrations/workflows/check-plan.sh) uses seven manifest names with one small DSL2 flow and precomputed public files. It checks five established nf-core names, one additional nf-core name, a lab name, a changed reference and a failed run. Run it with `bash integrations/workflows/check-plan.sh`. These exercises cover the adapter contract. Full upstream pipeline runs and plugin registration remain separate work.

## Local Nextflow plugin and module

Install the [development plugin](../integrations/workflows/nf-biomount/README.md) against the full Nextflow 25.10.4 distribution in a fresh home. Place this checkout's `bm` on PATH.

With Java 21 and Gradle 8.14, build the plugin archive with `gradle -p integrations/workflows/nf-biomount assemble`. To test the distribution pass the ZIP and its independently checked SHA-256 as the two arguments to `check-plan.sh`. The [workflow tests](../.github/workflows/spatial-workflows.yml) use the same ZIP with Nextflow 25.10.4 and the Nextflow 26.10.8 strict parser. Both versions passed the seven manifest cases locally. A failed workflow and a reference changed during the run each returned a nonzero exit code and left no lock.

With nf-test 0.9.5, `bash integrations/workflows/check-module.sh` exercises the [module](../integrations/workflows/modules/biomount/verify/main.nf) offline. Both versions passed the proof and metadata check, optional export, a disabled step with no proof, and rejection of altered evidence. For direct downstream table review, use [`rnaseq/nf-core-de`](claim-packs.md).

The module emits a software version topic and retains the YAML file for the local subworkflow. Local nf-core/tools 4.2.2 checks of the module, metadata and tests passed 39 checks. Two container checks remain open pending published Docker and Singularity images. The YAML output triggers one migration warning. Nextflow 26 also warns about the `when` clause required by this version of the nf-core module linter.

### Run the actual module in a local image

Use the [candidate Dockerfile](package-channels.md) and a reviewed local image ID. On Linux, use an unprivileged account with a local Docker socket and an executable Nextflow distribution. The [check](../integrations/workflows/check-image.py) runs the module with and without export and tests a copy with one altered evidence file. It rejects a failed run unless it sees the expected digest error and no output. The container uses the caller's numeric UID and GID, a read-only root filesystem, a private temporary filesystem, no network and one task-directory mount.

~~~sh
python integrations/workflows/check-image.py "$IMAGE_ID" --nextflow /path/to/nextflow
~~~

For a cluster where Apptainer runs without root privileges, convert the reviewed local image once. The archive and SIF below are temporary local files. Save the expected SIF digest independently before sharing it with another host. Conversion embeds metadata, so independently built archives can have different digests.

~~~sh
folder=$(mktemp -d)
docker save -o "$folder/biomount.tar" "$IMAGE_ID"
apptainer build --disable-cache "$folder/biomount.sif" "docker-archive://$folder/biomount.tar"
sha256sum "$folder/biomount.sif"
python integrations/workflows/check-image.py "sha256:$SIF_SHA256" --sif "$folder/biomount.sif" --nextflow /path/to/nextflow
~~~

Set `SIF_SHA256` to the verified hexadecimal digest. The test expects a local SIF, a simple temporary path and Apptainer with isolated networking available. It disables automatic mounts, binds only the staged task directory and checks the generated launcher. The Docker socket is unnecessary for SIF replay. Apptainer 1.6.1 passed both Nextflow versions locally, including the strict parser on version 26. Set `NXF_SYNTAX_PARSER=v2` for that run.

The checkout regenerates the public snapshots and compares against the host command on those exact bytes. An implementation change can alter a new snapshot ID. For fixed input replay, `--fixture /path/to/inputs.zip` accepts the 425-file archive identified in the script. On the archived data, Nextflow 25.10.4 and 26.10.8 produced byte-identical summaries and matching statement digests. Both rejected the altered file. These local runs do not exercise an nf-core registry installation.

### Enable the local plugin

```bash
export NXF_HOME=$(mktemp -d)
sh integrations/workflows/nf-biomount/install.sh "$(command -v nextflow)"
export BM_LOCK_ROOT="$PWD" BM_LOCK_OUT="$PWD/workflow.lock"
```

For reference-only operation leave `BM_LOCK_PLAN` unset. Declare `plugins { id 'nf-biomount@0.1.0' }` in the Nextflow configuration. At session creation the plugin forwards only supported reference parameters over stdin and uses the pipeline manifest name and version. It requires at least one local reference. On replay set `BM_LOCK_EXPECT` to the trusted lock digest. Check the Nextflow exit code. A mismatched pin aborts the session. The plugin observes configuration at startup. A later parameter change or alternate runtime file needs separate evidence.

Include [UTILS_BIOMOUNT](../integrations/workflows/subworkflows/utils_biomount/main.nf) at the end of a flow. Pass a channel containing the baseline directory, current directory and JSON graph as one tuple, plus a Boolean for local crate export. [BIOMOUNT_VERIFY](../integrations/workflows/modules/biomount/verify/main.nf) runs an uncached evaluation and a second pass over its output. For public evidence, enable crate export to also build and verify a [BCR and RO-Crate](bcr.md). The crate covers the claim comparison. The reference lock stays separate. Preserve both artifacts. These are local prototypes awaiting upstream review.

## Reproduce the engine check

With the optional tools installed, run `bash integrations/workflows/check.sh` from the checkout on Linux. The [check](../integrations/workflows/check.sh) uses a minimal DSL2 flow, an example manifest, a public ClinVar VCF and two historical snapshots. It exercises the plugin with correct and incorrect pins, compares Nextflow and [Snakemake](../integrations/workflows/Snakefile) summaries byte for byte, replays the proof and renders all four statuses with [MultiQC custom content](../integrations/workflows/summary_mqc.py). A successful replay can contain false or unknown claims. Use the summary to decide your release policy.

The check script finishes with a static check of the [WDL 1.2 task](../integrations/workflows/verify.wdl). To run the task, use a runner that supports directory inputs, exposes the three declared environment variables and has the same `bm` executable on its path.

In the December 2026 local exercise, Nextflow 25.10.4 and Snakemake 9.13.7 produced the same 285-byte summary. MultiQC 1.35 rendered it. A separate miniwdl 1.16.0 run used a local test backend restricted to this task's exact command. It produced the same summary and its proof passed independent CLI replay. The four statuses each occurred once. Changing the current evidence file invalidated replay. A separate Docker test streamed the same 425 input files to an unprivileged process with no network, a read-only root and no host mounts. It reproduced the summary and rejected the changed evidence. Full nf-core pipelines, managed cloud runners and community registration need separate validation.
