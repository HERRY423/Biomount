ABOUT = """# biomount — biological databases as a filesystem

Mounted with openai/mcpfs this server gives you:

| Path | What it is |
| --- | --- |
| `tools/<name>` | one executable per database query; `--help` shows the schema |
| `tools/rna_qc` | inspect RNA study QC, then use rna_expression, scrna_cells, scrna_composition, rna_differential and pathway_enrichment |
| `resources/bio/project/<PROJECT>/transcriptome/<STUDY>/summary.md` | read the design, donor coverage, counts, differential results and pathway tables |
| `tools/spatial_qc` | start here for a local Visium section, then use spatial_spots, spatial_neighbors, spatial_expression and spatial_autocorrelation |
| `search` | offline substring search over tool / resource / skill names and descriptions |
| `resources/bio/gene/<SYMBOL>/summary.md` | human-readable gene dossier (curated panel) |
| `resources/bio/gene/<SYMBOL>/record.json` | the same dossier as JSON |
| `resources/bio/panel/genes.tsv` | the genes projected in this mount |
| `resources/bio/about/releases.json` | live upstream release / last-update stamps |
| `resources/bio/about/status.json` | configuration, cache size and per-upstream queues, latency and errors |
| `skills/<name>/SKILL.md` | analysis SOPs, SHA-256 verified by mcpfs on open |

## Conventions

* Local releases are pinned for this session by default. Compare `release_selection.datasets` and
  `release_selection.available_datasets` in `about/status.json`, then remount to switch versions.
  With `--live`, files opened at different times can come from different releases.
* JSON output by default (pipe to `jq`); `--format tsv` for list-like tools.
* Structured query results carry `provenance`. Use `--with_provenance` to save TSV or FASTA and its provenance in one JSON object.
* Reads and tool calls default to 5 s in mcpfs. The patched client supports
  MCPFS_REQUEST_IDLE_MS and MCPFS_REQUEST_MAX_MS. Slow upstreams may return
  `BIOMOUNT_PENDING`: the query keeps running in the background and is cached, so
  re-run the same command after the reported retry_after_s, or wrap it with `scripts/bioretry`.
* Results are cached on disk (default 7 days) in `~/.cache/biomount`.
* Set `BIOMOUNT_PRIVACY=local` on the server to disable HTTP and its cache. Local misses are final for the selected knowledge base.
* `variant_normalize` returns reference-verified contextual SPDI and VRS 2.0. Frozen variant audits include a submission schema and rubric in the variant-annotation skill.
* For the gnomAD variant tool, GRCh37 selects gnomad_r2_1 and GRCh38 selects gnomad_r4 by default.
  Check reference_assembly, gnomad_dataset and provenance.data_versions on exported evidence.

Not for clinical decision-making without independent verification.
"""
