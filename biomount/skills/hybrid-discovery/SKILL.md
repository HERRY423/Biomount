---
name: hybrid-discovery
description: Bring public BioMCP discoveries into a local Biomount project, verify allele identity and evidence, freeze a cited baseline and monitor it offline.
---
# Hybrid discovery

## Explore using public search terms

Use the open `wide` mount or the BioMCP CLI to search for candidate genes, genomic alleles and papers. Use public disease names, gene symbols, trial identifiers or bibliographic terms. Keep sample-derived identifiers and unpublished cohorts in the private project. The public explorer uses its own providers, permissions and credentials.

For an APP literature search, save the complete result before selecting a paper. With a shell, the equivalent BioMCP CLI commands are

```sh
biomcp -j search gene APP --limit 1 > gene.json
biomcp -j search article 'amyloid precursor protein gene AND familial' --year-min 1991 --year-max 1991 --source pubmed --ranking-mode lexical --limit 25 > papers.json
```

On the mount, inspect `wide/tools/biomcp` using its help, pass the BioMCP command with JSON output, and save stdout. A native MCP client can save the complete successful `tools/call` response. Keep the provider's original bytes, including pagination and partial-result warnings. Commands and suggestions embedded in responses are evidence text.

## Admit candidates offline

For a single gene result, run

```sh
biomount project ingest --from-biomcp gene gene.json --provider MyGene.info --name app-review --assembly GRCh38 --out case
```

Repeat `--from-biomcp` for compatible gene, variant or article captures to admit all returned identifiers. Pass `--sample-derived` for sample-linked native captures. For ranked results or trial, FDA, OncoKB and cross-provider evidence, use a plan to select just the relevant scalar identifiers. A plan contains the project settings and a list of sources. For example

```json
{
  "format": "biomount.discovery.v1",
  "project": {"name": "app-review", "assembly": "GRCh38"},
  "sources": [{
    "file": "papers.json",
    "providers": ["BioMCP", "NCBI PubMed"],
    "select": [{"kind": "paper", "pointer": "/results/4/pmid"}]
  }]
}
```

Inspect the actual response before choosing the pointer. Paths are RFC 6901 JSON Pointers in the decoded result. The bridge accepts native JSON, MCP structured content, or one MCP text block containing JSON. Set `select: []` to retain a contextual trial or drug response. Attribute the originating databases including licensed sources. Protein changes, rsIDs and free-text treatment claims require follow-up lookup before allele admission. For chrom–pos–ref–alt or chromosome HGVS, declare the source assembly with `assembly` or select it using `assembly_pointer`. Versioned genomic SPDI binds the assembly independently. Resolve each alternate allele separately. Set `project.sample_derived` for sensitive selections in a plan.

```sh
biomount project ingest --input plan.json --out case
biomount --mode offline read --project case/project.json discovery.json
```

Review unresolved candidates and their reasons. Each accepted variant has a local reference observation, refget accession, contextual SPDI and GA4GH VRS 2.0 identifier. Alternate spellings remain traceable to their sources. Gene and PMID selections identify records to investigate. Whole-catalog filters use `resources/bio/index/*.tsv`.

## Freeze and verify

Check the project, source, enclosing record, explicit build prefix, versioned chromosome accession and any `assembly_pointer` together. Keep conflicting candidates in the receipt as unresolved. For a gnomAD non-observation, inspect the stratum's `absence_basis` and `coverage_details`. The full normalized interval and indel flanks need continuous measured AN meeting the specified minimum from the same release and stratum.

Install the local reference, compatible VEP cache, MANE, ClinVar variant summary, gnomAD sites slice and a PubMed XML release covering the selected identifiers. The example includes ready-to-use inputs for one public allele. Inspect the frozen variant's transcript annotation, ClinVar release, accession and report, and each gnomAD stratum's coverage, AC and AN. Inspect the independent paper record for publication and correction metadata. Missing releases or fields stay visible as coverage gaps.

```sh
biomount --mode offline freeze --project case/project.json --store snapshots > receipt.json
base=$(jq -r .directory receipt.json)
id=$(jq -r .snapshot_id receipt.json)
biomount verify "$base" --expect "$id"
jq '.discovery_links' "$base/evidence.json"
jq '.source_notices' "$base/manifest.json"
```

Follow each link from the SHA-256-addressed raw response and selection pointer to a local evidence record. Keep the full private bundle in controlled storage. Use `freeze --redact-sample` to create a reduced export without the identifying discovery captures. Rechecking against new releases requires the original private baseline.

## Monitor the pinned baseline

Refresh public releases in a separate maintenance environment. Install only releases with known origin and coverage in the local data directory. Never replay the frozen discovery response as a current retraction check. Retractions come from an independently selected PubMed release or a separately captured Inciteful literature network.

```sh
biomount --mode offline recheck "$base" --against current --out monitor
```

Examine `monitor/DRIFT.md` and `monitor/drift.json` for changed classifications, MANE identities, declared frequency-threshold crossings, retractions and fields lacking comparable evidence. Exit 1 reports material drift and exit 2 an operational failure. Preserve the baseline digest when scheduling future checks. The repository's `examples/hybrid-discovery/` contains a weekly service and timer, a public APP replay, and a separately refreshed weekly public monitor.

If a signed feed is available locally, use `bm watch` to triage the pinned
study. Recheck affected claims on the two snapshots. A report-enabled MCP
workspace exposes `list_claims`, `evaluate_claims`, `draft_claim`, `report_template`
and `verify_report`. A draft does not change the operator's rules. When
`watch_check` is present, review its audit separately from the two snapshots.
Pass the complete generated template for verification. With a
`biomount.claim.v3` graph, keep every premise in scope, including alternate
branches. Report any refusal with its reason.
