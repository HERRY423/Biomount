---
name: biomount-basics
description: How to query biological databases through the biomount filesystem (tools, resources, PENDING retries, jq/TSV recipes). Read first.
---
# Using the biomount mount

Assume the mount is at `$BIO` (for example `export BIO=$HOME/bio`).

Do not run `grep -r` on `resources/bio/gene/`. For a whole-catalog filter, use
`resources/bio/index/*.tsv`. For one gene, open `resources/bio/gene/<SYM>/record.json`.

## 1. Discover

Start with `ls "$BIO/resources/bio"`. A project mount exposes
`project/<name>/evidence.json`, which maps its selected genes, variants, proteins
and literature networks to their records. A frozen mount exposes `snapshot/<id>/evidence.json`
and `snapshot/<id>/manifest.json`. The manifest maps evidence records to raw
response files and pins the SOP digests. Use the protein evidence file to check
the SHA-256 of the complete FASTA bytes. For a copied snapshot directory, run
`biomount verify DIRECTORY --expect ID` using the ID supplied by the producer.
For independent rebuilds use `biomount verify FIRST --compare SECOND`. Inspect
`evidence_equal` for measured observations and `execution_equal` for the
capture environment, data versions and analysis parameters. Each laboratory
can retain its own audit key.

For a project with a literature network, open `literature/<network>/network.json`
or call `literature_network` for one ranking. Inspect its seeds, upstream method,
filters and captured row count. Use `literature_paper` to check a DOI or PMID and
publication status. In `literature_path`, follow `edges[].citing` to `edges[].cited`
for citation direction. The adjacent BibTeX and RIS files cover the available
entries, with missing papers listed in the network record's `publication_gaps`.

The general-purpose live mount also supports these discovery commands.

```bash
ls $BIO/tools                       # one executable per query
$BIO/search variant                 # offline search over names + descriptions
$BIO/tools/variant_annotate --help  # schema, options, examples
cat $BIO/resources/bio/about/README.md
```

## 2. Call

Named options or one JSON object (positional or on stdin):

```bash
$BIO/tools/gene_lookup --gene TP53
$BIO/tools/gene_lookup '{"gene":"BRCA2","build":"GRCh37"}'
echo '{"query":"BRCA1[gene] AND \"clinsig pathogenic\"[Properties]","max":5}' | $BIO/tools/clinvar_search
```

* Default output is one compact JSON line; add `--pretty` to indent.
* List-like tools accept `--format tsv` (header row, `;` joins multi-values).
* Sequences (`protein_sequence`, `region_sequence`) print FASTA.
* A non-zero exit status means invalid input, not found, upstream error or PENDING.

## 3. PENDING and the 5-second rule

mcpfs aborts any request after 5 s. Slow upstreams (Ensembl VEP, gnomAD, large UniProt
entries) therefore answer with `BIOMOUNT_PENDING`. The query keeps running in the
server and its result is cached. Re-run the identical command a few seconds later,
or let the wrapper do it:

```bash
scripts/bioretry $BIO/tools/gnomad_variant --variant 17-7674220-C-T
```

Batch work: submit the whole batch once (it becomes PENDING), then re-run it. Up to
200 variants fit in a single `variant_annotate` call.

## 4. Provenance

Structured query results have `.provenance.sources[]` with the public request URL,
method, retrieval time, cache status and response SHA-256. Use `--with_provenance`
with a TSV or FASTA query to save the original `.text` together with `.provenance`.
Cached answers expire after 7 days by default (`BIOMOUNT_CACHE_TTL_DAYS`).

## 5. jq recipes

```bash
# MANE Select transcript of a gene
$BIO/tools/gene_lookup --gene EGFR | jq -r '.mane[] | select(.type=="MANE_Select") | .refseq_transcript'
# Pathogenic ClinVar records as a table
$BIO/tools/clinvar_search --query 'MLH1[gene] AND "clinsig pathogenic"[Properties]' --max 50 --format tsv
# Best-resolution structure
$BIO/tools/structure_search --protein P00533 --max 1 | jq -r '.pdb[0].pdb_id'
```

## 6. Limits

Online queries send identifiers and variant coordinates to their providers. Start the
server with `BIOMOUNT_PRIVACY=local` for local gene identities, reference sequence
and explicitly selected frozen evidence. Treat `BIOMOUNT_LOCAL_MISS` as missing coverage.
In a snapshot read the embedded schema and rubric under `skills/variant-annotation/references/`.

## 7. Compare versions and cite delivered evidence

On a workspace mount, read `resources/bio/workspace/<id>/diff/report.md` and
`diff/not_comparable.tsv` before using a changed observation. The corresponding
records and release locks are under `snapshots/baseline/` and `snapshots/current/`.
For a research claim use `biomount evidence read` with a baseline snapshot,
a session read set and an exact JSON Pointer, then register the claim with
`biomount evidence cite`. Workflows consume those citations using
`biomount workflow plan`. A `review` step requires evidence or an identity check
before its dependent analyses can run.

## 8. Check a report against an operator-selected comparison

Use `bm watch --demo --text` to see how coverage gaps are reported. To verify
claims, connect to a workspace that the operator started with `--report-rules`.
Call `list_claims` with `{}`, then pass each `nextCursor` as `cursor` until the
response has no next page. Use `evaluate_claims` for the complete rule decisions.
Treat `draft_claim` as a proposed condition for human review. If `watch_check`
is available, examine its observation date, scope and gaps separately.
Call `report_template` with `{}` for all premises.
Check the rules digests match and pass its `template` to `verify_report`.
Check the verified report's evaluation ID against the rule decisions. A `biomount.claim.v3` graph
can contain disjunctions and negations. Read each evaluated claim's status
and retain any unresolved evidence. Keep interpretation separate.
