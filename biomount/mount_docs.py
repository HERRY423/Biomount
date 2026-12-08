ABOUT = """# biomount — biological databases as a filesystem

Mounted with openai/mcpfs this server gives you:

| Path | What it is |
| --- | --- |
| `tools/<name>` | one executable per database query; `--help` shows the schema |
| `search` | offline substring search over tool / resource / skill names and descriptions |
| `resources/bio/gene/<SYMBOL>/summary.md` | human-readable gene dossier (curated panel) |
| `resources/bio/gene/<SYMBOL>/record.json` | the same dossier as JSON |
| `resources/bio/panel/genes.tsv` | the genes projected in this mount |
| `resources/bio/about/releases.json` | live upstream release / last-update stamps |
| `resources/bio/about/status.json` | configuration, cache size and per-upstream queues, latency and errors |
| `skills/<name>/SKILL.md` | analysis SOPs, SHA-256 verified by mcpfs on open |

## Conventions

* JSON output by default (pipe to `jq`); `--format tsv` for list-like tools.
* Structured query results carry `provenance`. Use `--with_provenance` to save TSV or FASTA and its provenance in one JSON object.
* mcpfs aborts requests after 5 s. Slow upstreams (VEP, gnomAD) answer
  `BIOMOUNT_PENDING`: the query keeps running in the background and is cached, so
  re-run the same command after the reported retry_after_s, or wrap it with `scripts/bioretry`.
* Results are cached on disk (default 7 days) in `~/.cache/biomount`.
* Set `BIOMOUNT_PRIVACY=local` on the server to disable HTTP and its cache. Local misses are final for the selected knowledge base.
* `variant_normalize` returns reference-verified contextual SPDI and VRS 2.0. Frozen variant audits include a submission schema and rubric in the variant-annotation skill.
* For the gnomAD variant tool, GRCh37 selects gnomad_r2_1 and GRCh38 selects gnomad_r4 by default.
  Check reference_assembly, gnomad_dataset and provenance.data_versions on exported evidence.

Not for clinical decision-making without independent verification.
"""
