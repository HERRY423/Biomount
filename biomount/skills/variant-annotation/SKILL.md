---
name: variant-annotation
description: SOP for annotating human small variants (SNV/indel) with VEP, ClinVar and gnomAD through biomount, with evidence-gathering checklists aligned to ACMG/AMP 2015 criteria.
---
# Variant annotation SOP (germline small variants)

Scope: gathering evidence for human SNVs and small indels. This SOP collects
data; it does not classify variants on its own. A qualified reviewer must make the final
ACMG/AMP classification.

## 0. Inputs and normalisation

1. Record the assembly. Everything below defaults to **GRCh38**. Pass `--build GRCh37`
   and use gnomAD `--dataset gnomad_r2_1` for hg19 data.
2. Run `variant_normalize` with a one-based VCF allele or a zero-based genomic SPDI
   on a versioned RefSeq chromosome. Use the returned `vrs_id` and contextual `spdi`
   only when the status is `normalized`. Inspect `evidence.json` for equivalent input aliases.
3. HGVS input should reference a versioned transcript, preferably MANE Select
   (`gene_lookup --gene GENE | jq .mane`).

## 1. Functional consequence (VEP)

```bash
$BIO/tools/variant_annotate --variant '17-7674220-C-T,13-32338131-GT-G' --format tsv
```

Report for the MANE Select transcript: consequence, impact, HGVS c./p., exon/intron.
Check `annotation_status` before interpreting each row. `ref_mismatch` and
`ref_unavailable` require reviewing the assembly, reference sequence or input allele.
Use `--with_provenance` when saving TSV together with the query record.
Use `--all_transcripts` when the variant is non-coding on MANE but coding elsewhere.
SIFT/PolyPhen are *supporting* in-silico evidence only (PP3/BP4). Never use them alone.

## 2. Population frequency (gnomAD)

```bash
$BIO/tools/gnomad_variant --variant 17-7674220-C-T
```

* Use the **FAF95 popmax** (`.exome.faf95.popmax` / `.genome.faf95.popmax`) for
  frequency-based criteria. It is the statistically conservative estimate.
* ACMG/AMP 2015 BA1 applies at allele frequency > 5%. BS1 and PM2 thresholds are
  disease-specific (prevalence, penetrance, inheritance). Use ClinGen VCEP
  specifications where one exists for the gene.
* Check `filters`: an AC from a filtered site (e.g. `AC0`, `RF`) is not reliable.
* For local non-observations inspect `absence_basis` and the stratum's `coverage_details`, including the minimum called allele number across the normalized interval. A `null` result or a local coverage miss leaves frequency unknown. Use the source VCF row and one-based ALT index in `allele_sources` to trace a positive observation.

## 3. Clinical assertions (ClinVar)

```bash
$BIO/tools/clinvar_search --query 'NM_000546.6:c.743G>A'
$BIO/tools/clinvar_search --query rs11540652
```

Weigh `review_status` (practice guideline > expert panel > multiple submitters, no
conflicts > single submitter). Note conflicting interpretations explicitly. ClinVar
assertions are evidence, not a classification you can copy over.

## 4. Gene context

```bash
$BIO/tools/gnomad_constraint --gene TP53     # LoF intolerance (pLI, LOEUF)
cat $BIO/resources/bio/gene/TP53/summary.md  # dossier, disease associations
$BIO/tools/pubmed_search --query 'TP53[tiab] AND R248Q[tiab]' --max 20
```

PVS1 (null variant) is only appropriate where LoF is a known disease mechanism. Low
LOEUF supports this but does not prove it. Follow ClinGen PVS1 decision-tree guidance.

## 5. Output checklist

For each variant record: input, normalised ID, assembly, MANE transcript, HGVS c./p.,
consequence, gnomAD FAF95 popmax and dataset, ClinVar accession + classification +
review status, constraint metrics, key PMIDs, and the `provenance` block of every
result (database versions and retrieval dates).

## Pitfalls

For a frozen variant audit, read [the submission schema](references/submission.schema.json)
and [the rubric](references/rubric.json) from the mounted snapshot. For every selected
annotation row copy its input, statuses and identifiers. Cite the relative path and
hash the full annotation file. Run `biomount eval --snapshot DIR --expect ID --submission answer.json`.
Record both the score and any failed fields. A local coverage miss leaves the
clinical annotation unknown even when the allele has a verified VRS identifier.

* Strand: HGVS on minus-strand genes (e.g. TP53) shows complemented bases relative
  to VCF REF/ALT. This is expected.
* Multi-allelic sites: split them before annotation.
* PENDING answers are normal for VEP/gnomAD on first query; re-run (`scripts/bioretry`).

For a report-enabled comparison, call `list_claims` and `report_template`
before `verify_report`. Preserve the selected assembly, frequency stratum
and transcript labels. Include every declared premise. If evidence is
missing, preserve the gap and avoid substituting a zero frequency.
