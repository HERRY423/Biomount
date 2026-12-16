# What the Observatory compares across four public sources

Place the four files for each observation in one directory. The [parser](../biomount/_feeds/observatory_sources.py) detects gzip by its header and also accepts uncompressed data. Tables use UTF-8 with an optional byte order mark. It streams a key and selected public fields for each record. Duplicate keys within a source and observation stop the import. See [weekly publication and verification](observatory-publishing.md) for the release workflow.

| File | Source and stable key | Fields compared |
| --- | --- | --- |
| `clinvar.xml.gz` | [NCBI ClinVar VCV](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/) accession without a version, e.g. `VCV000018088` | VariationID, revision, record type and status, germline classification and review stars, two submitter counts and summaries of other classifications |
| `mane.txt.gz` | [NCBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) RefSeq nucleotide transcript accession without a version | HGNC ID, symbol, versioned RefSeq and Ensembl transcripts and MANE status. Multiple transcripts per gene and noncoding transcripts are retained. |
| `hgnc.tsv` | [HGNC complete set](https://www.genenames.org/download/archive/) ID in `HGNC:<digits>` form | Symbol, status and available Ensembl gene ID. Renamed genes keep the same key. |
| `retractions.csv` | [Crossref Retraction Watch](https://www.crossref.org/documentation/retrieve-metadata/retraction-watch/) `Record ID` | DOI, PMID and date for the paper and the notice, plus event type. Corrections, expressions of concern, reinstatements and retractions remain distinct. |

## How to read a ClinVar comparison

NCBI’s [weekly XSD 2.6](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xsd_public/ClinVar_VCV_weekly.xsd) uses the root `ClinVarVariationRelease`, while the filename uses `ClinVarVCVRelease`. The parser accepts both root names, `ClinVarResult-Set` and a single `VariationArchive`. It checks `Accession` against `VariationID` and compares `Version`. Single records and EFetch responses are suitable only for spot checks.

- The parser reads only the direct `Classifications` child of `ClassifiedRecord` or `IncludedRecord`. The container is required, but each of its four classification types is optional. Records with only somatic impact, oncogenicity, `NoClassification` or an empty container and a variant remain in scope. Without a germline summary, the germline label, review status and stars are `null`. Component allele, RCV and individual SCV records cannot fill those gaps.
- `vcv_submitters` counts submitters for the entire VCV from `VariationArchive@NumberOfSubmitters`. `germline_submitters` comes only from the direct `Classifications/GermlineClassification@NumberOfSubmitters`. Each absent value stays `null`. The [review star table](../biomount/data/clinvar-review-stars.v1.tsv) maps known statuses to stars. An unknown status yields `null` stars.
- Some older `InterpretedRecord` and `IncludedRecord` structures use `Interpretations/Interpretation`. The parser takes a unique `Clinical significance` interpretation and its review status. It leaves an unreported germline submitter count empty. Compatibility with complete historical releases across years remains untested.
- With `allele_projection`, the manifest covers a direct `SimpleAllele` tied to this VariationID, primary chromosome VCF representations, verifiable CanonicalSPDI and selected genomic and MANE HGVS values. Compound records never inherit component coordinates. Somatic clinical impact and oncogenicity each retain their own review status. A combined call such as `Oncogenic/Likely oncogenic` retains both terms and is separate from germline pathogenicity. An included allele can explicitly report `no classification for the single variant` on either axis. That wording carries no standalone tumor classification. An absent axis and unfamiliar text remain distinguishable. Older manifests replay with their original fields. Full XML, case data, individual submissions and comments stay out of the changes.
- Publishers can use `bm data observatory build --reference-windows` with both observations and complete local RefGet chromosomes. Only chromosomes with verified sequence digests can supply windows. The window covers the full normalized interval and stopping bases, up to 2,000 bases. The reader recomputes VRS. Without a window, only an exact single-base coordinate match can yield a coordinate lead. Excess length, uncertain sequence or incomplete extension leaves a coverage gap. The `reference_windows` flag indicates that the process ran. Check coverage for each chromosome separately.
- The [probe generator](../scripts/assembly_probes.py) with `--download` reads 25 pairs of public 1,000-base segments at the same UCSC hg19 and hg38 coordinates. It picks the first unambiguous difference per 100 bases. The packaged table contains 250 one-based sites pinned by SHA-256. Routine checks use only this local table. A conflicting overlap stops the check. Agreement at a probe or lack of overlap cannot establish the assembly for the whole genome. Confirm the input build before supplying `--assembly`.

## Table requirements and failure handling

- MANE summary files need `symbol`, `HGNC_ID`, `RefSeq_nuc`, `Ensembl_nuc` and `MANE_status`. The key excludes genomic position. A change of base RefSeq accession produces two one-sided records. If several rows share a base accession in one observation, the build stops for review.
- HGNC requires `hgnc_id`, `symbol`, `name` and `status`. The parser uses `name` only to identify the header. A missing `ensembl_gene_id` is `null`.
- Retraction Watch requires `Record ID`, `OriginalPaperDOI`, `OriginalPaperPubMedID`, `RetractionNature` and `RetractionDate`. CSV may contain quoted commas and newlines and the official export’s trailing empty column after `Notes`. Records without a DOI or PMID retain their internal key. Dates use year, month and day. The parser lowercases DOIs and strips common resolver prefixes. Titles, authors, affiliations, reasons and notes stay out of the changes.

An unrecognized classification, review status, event label or malformed optional identifier may appear as a `sha256:` digest. Use that digest only to detect change. Invalid required keys, conflicting headers, incorrect row widths, malformed XML, empty input or damaged gzip invalidate the whole import. Python’s CSV parser limits field length. Wait for the full input to be read before using any result.

## What has been checked

[Offline tests](../tests/test_observatory_sources.py) use repository samples and synthetic edge cases. An independent check on 2026-12-15 compared three complete public tables. The compressed merge and SQLite paths agreed row by row on 45,633 HGNC rows, 19,437 MANE 1.5 rows and 74,615 Crossref rows. The Crossref count includes multiple notice types.

On 2026-12-16 UTC a local check read the complete NCBI VCV release dated
2026-12-08 (modified December 9). The 6,114,549,836 compressed bytes passed
the provider MD5, gzip checks and the previously recorded SHA-256
`0191a6f60c8b35ac6e1e0ea46b2cb1eac28100475d26cebbd41a27b598de3260`.
The validation run split complete XML elements into batches for the same
record projector and validator. All 4,714,721 keys and all eleven fields
shared with the previous projection agreed. Direct literal placements
were present in 4,619,467 records. Another measure, the 80,116 records
with at least one interval needing a full reference, can overlap that count.

The same collection contained 45,633 HGNC rows, 19,437 MANE rows and
74,684 Crossref notices. Of these notices, 74,601 were already present
on December 14. Both observations used byte-identical ClinVar XML.
The comparison therefore tests preservation of existing fields and
recovery of older notices. It gives no estimate of clinical drift.

**Validation still pending.** A hosted pair spanning two distinct weekly
ClinVar releases still requires collection, review and publisher signatures.
Row counts alone can miss truncation at a record boundary. Check upstream
sizes, checksums and release identifiers as well.

## Check an offline Parquet release

Install the columnar extra in a trusted environment. Obtain a release separately
from study data. Choose one example according to the trust material you have.
For the first, set `ID` to the independently verified release digest. For the last,
set `PUBLISHER` to the expected SSH principal.

~~~bash
bm --mode offline watch study.vcf.gz --assembly GRCh38 --observatory release --expect "$ID" --text
bm --mode offline watch paper.md --observatory release --trusted-root trusted_root.json --out review
bm --mode offline watch paper.md --observatory release --signature manifest.sig \
  --allowed-signers allowed_signers --identity "$PUBLISHER" --fail-on any
~~~

An embedded Cosign bundle always requires an independent trust root and the
official workflow identity. For an offline laboratory, generate a detached SSH
signature using `claim_signing.sign("observatory", manifest_bytes, identity, key)`.
Keep the allowed signers file separate from the incoming folder. A digest pin
establishes byte identity. It does not identify the author. Use
`--max-age-days 14` for an operational freshness check. Historical comparisons
can omit that flag. Sample data requires `--allow-sample`.

The verifier authenticates the canonical manifest and reads every listed shard
before opening a study. A disposable SQLite index contains only public changes.
A local allele on GRCh37 or GRCh38 may identify a VCV. Mentions of the
new VCV revision are counted separately. Other matches are review leads.

## Interpret VCF coverage

Check for assembly errors first. For a completed scan, use `--json` and inspect
the `normalization` object in the JSON output. A single record can have both
a review lead and a coverage gap.

| Signal | What to do |
| --- | --- |
| `assembly_mismatch_suspected` | Stop and confirm the assembly and REF. The reader checks overlapping probes before filtering ALT or using identifiers. Multiple ALT values do not multiply the probe count. |
| `failures.allele_projection_missing` | The release lacks allele projections. Use a compatible release before drawing conclusions from coordinates. |
| `failures.ref_mismatch` | Compare the input REF with the local reference and check the assembly. A conflict anywhere in the overlapping window can invalidate the comparison. |
| `failures.uncovered_requires_fasta` | Review the full reference. Repeats can extend a normalized edit beyond the input row. An unresolved interval can overlap a review lead. |
| `no_delta_match` | No corresponding projected change was found for that allele. With `negative_scope` set to `ref_unverified_genomewide`, a miss cannot establish genome-wide reference agreement or unchanged evidence. |
| `partial_records` | Review `summary.unassessed_records` as well. A matching identifier, an annotation or a resolved ALT does not establish coverage for all alternatives. |

[Offline regression tests](../tests/test_watch_safety.py) cover probe conflicts,
missing projections, partial records, padded substitutions and gaps in repeats.
The [publisher tests](../tests/test_window_safety.py) exercise the 2,000-base
limit, ambiguous bases, circular boundaries and conflicting reference windows.
When an indel cannot be resolved, the exclusion includes both possible shifts.
If a search reaches its limit without a terminator, the unresolved side extends
to the chromosome boundary. A potential origin crossing can exclude all of MT.
This conservative rule can increase the number of rows needing a full reference.

## Interpret article and identifier matches

HGNC and MANE accept stable IDs and transcript accessions. Retraction Watch
matches original PMIDs and DOIs, including corrected identifiers on either
side. In text it recognizes `PMID:12345`, links to PubMed, `doi:` labels,
DOI resolver links and common bare DOIs in bibliographies. It preserves
balanced parentheses within a DOI. It does not turn unlabelled page numbers
or other integers into PMIDs. A citation identifies a paper to review and
cannot establish that the cited work supports an assertion.
Distinguish corrections, concerns, retractions, and reinstatements
in the private details. An empty result says nothing about coverage without
a separate coverage assertion. The scanner records missing IDs as uncovered
and never infers a validated match, unchanged study or retraction.
For private detail use `--show-local-labels --out NEW_DIRECTORY`.

With `current_events`, the latest observation includes every current notice and
any withdrawals from the baseline. `unchanged` describes the public event row
only. Distinct notice counts use the current original-paper identifiers and
deduplicate DOI and PMID mentions. Old identifiers can still lead to review.
An old changes-only package has no current-table guarantee.
