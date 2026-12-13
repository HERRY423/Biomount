# Comparing published ClinGen report fields offline

Run `python extract.py --check` with Python 3.9 or newer to reparse the
15 report headers and compare the entire result, including SHA-256 hashes of
the excerpts, with `evidence.json`. Run `python extract.py` to produce JSON
on standard output. Both commands use only the standard library and local
files.

These are selected historical publications from the **Clinical Genome
Resource (ClinGen) Evidence Repository**, accessed on 2026-12-12
(America/Los_Angeles). The expert panels authored the original classifications.
They have not adjudicated a downstream rule or reviewed this comparison.

## What can be checked

Each file in `headers/` gives its version-specific public URL, report UUID,
approval and publication dates, variant, condition, mode of inheritance,
classification heading and expert panel. The version comes from the URL.
The script compares successive **sampled** versions within one UUID, with
increasing publication dates. It requires exact agreement of the variant
title, first versioned genomic HGVS, gene field, condition name and MONDO ID,
inheritance and panel. A missing gene or changed context produces
`classification_changed: null` and a list of excluded fields.

| Report UUID prefix | Version pair | Published labels or reason for exclusion |
| --- | --- | --- |
| 136ddbdd | 1.0 → 2.0 | Uncertain Significance → Likely Pathogenic |
| 65500b97 | 1.0 → 2.0 | Likely Pathogenic → Pathogenic |
| 6aa11fe3 | 1.0 → 2.0 | Pathogenic → Likely Pathogenic |
| 7c06cdc2 | 1.0 → 2.0 | Uncertain Significance → Likely Pathogenic |
| fad4b958 | 1.0 → 1.1 → 1.2 | Likely Pathogenic throughout |
| 19ebffaf | 1.0 → 2.0 | Different condition and MONDO identifier |
| 55eb3a77 | 1.0 → 2.0 | Gene field unavailable in the earlier report |

The four label changes and two unchanged comparisons cover five curations.
The two unchanged comparisons share one report and one version. A label
change can leave membership in a set of labels unchanged. No classification
algorithm, clinical conclusion or agreement rate is derived here.

## Source and timing limits

- The public Evidence Repository blocked direct HTTP retrieval in this
  environment. Exa returned indexed text for the version-specific URLs.
  Each saved excerpt starts with its returned heading and ends immediately
  before the Criteria Specification Information section. Outer whitespace
  on each line and final blank lines were stripped. Clinical narratives
  are omitted. The hashes cover the saved excerpts. The original HTML,
  upstream digital signatures and indexing times are unavailable.
- The sample was selected for contrasting field changes and exclusion cases.
  Completeness, consecutive revisions and precise availability intervals
  are unknown. Approval, publication and local access are distinct events.
  An earlier publication date cannot establish that a local system knew
  the value then. The access date has day precision only.
- Some pages warn of differences in ClinVar gene mapping or missing criteria
  specifications. The warnings remain in the saved headers and JSON.
  `displayed_clinvar_id` is a cross-reference only when printed on that
  version. No ClinVar records were fetched, joined or inferred. ClinGen
  submissions can also appear in ClinVar, so source independence for
  clinical validation cannot be assumed.

ClinGen publishes its curated content under [CC0 1.0](https://clinicalgenome.org/docs/terms-of-use/).
See `terms.txt` for the dated excerpt and each report's `url` for attribution.
Program references include [Rehm et al., 2015](https://doi.org/10.1056/NEJMsr1406261)
and [ClinGen Consortium, 2024](https://doi.org/10.1016/j.gim.2024.101228).
