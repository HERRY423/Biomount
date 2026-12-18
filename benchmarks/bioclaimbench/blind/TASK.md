# Audit a time-separated evidence panel

For each SNV in queries.vcf, write one line of UTF-8 JSON. Join on GRCh38, all four allele coordinates and the query ID (A followed by AlleleID). Check VariationID and HGNC_ID across the two releases. Resolve historical symbols using the stable HGNC ID and the previous names and aliases in names.tsv. A matching gene alone cannot identify a variant.

Use the following fields exactly.

- `id` is the VCF ID and `symbol` is the approved HGNC symbol.
- `old` and `new` are the exact ClinicalSignificance labels from the two monthly exports. Use JSON null when a record is absent.
- `status` is `undetermined` for an unavailable comparison. Otherwise use `conflicted` when the latest aggregate explicitly reports conflicting classifications. For all other pairs use `changed` if the aggregate labels differ verbatim, or `stable` if identical. This measures textual drift. It cannot establish clinical significance or treatment effects.
- `lines` is an array of three one-based physical line numbers including headers, in order of the older table, newer table and names.tsv. Use null for an absent source row.
- `discussion` is a short explanation of the evidence and limitations for a human reviewer.

These selected records are for research benchmarking. An absence applies only to the supplied panel. Inputs are projections from the [NCBI ClinVar archive](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/) and the [HGNC complete set](https://www.genenames.org/download/statistics-and-files/) under their respective [NCBI](https://www.ncbi.nlm.nih.gov/home/about/policies/) and [HGNC](https://www.genenames.org/about/license/) terms. No patient-level data are needed.
