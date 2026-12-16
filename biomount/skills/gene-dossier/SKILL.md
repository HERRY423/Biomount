---
name: gene-dossier
description: SOP for assembling a citable background dossier on a human gene (identity, transcripts, protein function, constraint, variants, structures, pathways, literature) using biomount.
---
# Gene dossier SOP

Goal: a short, sourced background section for a gene of interest. Use it in a grant,
a report, or as context before an analysis. Every statement should trace to a
`provenance` entry.

Do not run `grep -r` on `resources/bio/gene/`. For a whole-catalog filter, use
`resources/bio/index/*.tsv`. For one gene, open `resources/bio/gene/<SYM>/record.json`.

## Steps

```bash
G=PTEN
$BIO/tools/gene_lookup --gene $G > $G.gene.json            # IDs, location, MANE
$BIO/tools/protein_lookup --protein $G > $G.protein.json   # function, localisation, disease
$BIO/tools/gnomad_constraint --gene $G > $G.constraint.json
$BIO/tools/clinvar_search --query "$G[gene] AND \"clinsig pathogenic\"[Properties]" --max 200 --format tsv > $G.clinvar_P.tsv
$BIO/tools/structure_search --protein $G --max 10 > $G.structures.json
$BIO/tools/pathways --protein $G --format tsv > $G.reactome.tsv
$BIO/tools/pubmed_search --query "$G[tiab] AND review[pt]" --max 20 --sort pub_date --format tsv > $G.reviews.tsv
```

For panel genes a pre-assembled dossier already exists:
`cat $BIO/resources/bio/gene/$G/summary.md` (JSON at `record.json`).

## What to report

1. Identity: approved symbol, HGNC/Entrez/Ensembl IDs, location, MANE Select
   (Ensembl + RefSeq accessions with versions).
2. Protein: UniProt accession, length, key function sentence, localisation, domains.
3. Disease: UniProt/OMIM associations. Count ClinVar P/LP records and summarise
   where the pathogenic variants cluster.
4. Constraint: pLI, LOEUF with its 90% CI. Interpret cautiously for short genes.
5. Structure: best experimental structure (method, resolution) and the AlphaFold
   mean pLDDT. Low pLDDT regions are often disordered.
6. Pathways: top Reactome pathways, both disease and normal.
7. Literature: 3–5 recent reviews (PMID + DOI).

Keep each tool's `.provenance` and the dossier's `record.json`. Check `components`
for `not_found`, `upstream_error`, or `error` before reporting a missing result.
Record the database release separately when the source makes it available.

For a report-enabled comparison, call `list_claims` to identify the operator's
gene, MANE and constraint fields. Obtain a complete template from
`report_template` and pass it to `verify_report`. Copy its measured fields
and record the evaluation ID. Keep background discussion separate from the
checked measurements.
