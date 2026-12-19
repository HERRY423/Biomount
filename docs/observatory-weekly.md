# Weekly public observations

The [candidate workflow](../.github/workflows/observatory.yml) runs on Saturday at
07:37 UTC or manually on the official main branch. Set the repository variable
`BIOMOUNT_OBSERVATORY_ENABLED=false` to pause collection. Before deploying,
review provider terms and artifact visibility. Keep the public runner separate
from private studies. The first run establishes a checkpoint. A second observation
is needed to compute differences. Candidates are unsigned review artifacts.
Publication is a [separate protected workflow](observatory-publishing.md).

## Rehearse without network or publication

After installing the columnar extra, the following exercise uses small local
inputs, including synthetic controls. It cannot pass the full publication gate.

~~~bash
python examples/observatory/demo.py --work "$(mktemp -d)/demo"
python -m pytest -q tests/test_observatory_inputs.py tests/test_observatory.py
~~~

## Fetch and check

The [collector](../scripts/observatory_inputs.py) accepts no caller-provided URLs
or redirects. It records original sizes, SHA-256, provider addresses, and available
provider checksums. Older or future ClinVar dates fail the check. A provider MD5
helps detect corrupt transfers. Publisher trust is verified separately.

| Input | Selection and checks |
| --- | --- |
| [ClinVar](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/weekly_release/) | Weekly VCV XML and MD5 sidecar. Only a missing weekly sidecar (HTTP 404) permits [monthly](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/) rollover. Allow at most 14 days of lag. |
| [MANE](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/) | Unique current GRCh38 summary, length and gzip integrity |
| [HGNC](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) | Complete set, including the Google Cloud Storage object checksum |
| [Retraction Watch via Crossref](https://www.crossref.org/documentation/retrieve-metadata/retraction-watch/) | Pin GitLab commit and SHA-256 from file metadata. Preserve event type and original work identifiers. |

The runner reads the complete ClinVar archive, currently about 6 GB compressed,
through checked HTTP ranges. The weekly path streams large archives into
the gzip and XML readers. Only the current range and projection batches
need memory. This saves a second full copy of the compressed XML on disk.
The separate `capture` command keeps the original file for offline replay.
Both paths verify the upstream digest over the entire compressed object.
A wrong byte range, trailing gzip error or checksum failure aborts the
capture, even if the reader already produced valid rows.

The weekly checkpoint writer sorts one source at a time in batches
of about 64 MiB of canonical rows. It compresses sorted runs before spilling to
disk and merges them in key order, checking duplicates even across runs. A
failure leaves no selected checkpoint. Independent raw replay uses the
separate SQLite path and must reproduce the same results. The first successful
run establishes the baseline. It does not create a delta. Subsequent runs merge
two ordered compressed projections with bounded memory. Floors are 1,000,000
ClinVar, 10,000 MANE, 30,000 HGNC and 10,000 Retraction Watch rows. Fewer than
80% shared keys relative to the larger collection stops the build. An observation
date identifies collection time. The sources have different update calendars.

Current checkpoints explicitly record the ClinVar allele projection. Regenerate
an older checkpoint from the original XML before comparing across this upgrade.
Comparing projections with different fields would invent changes. The current
literature table includes unchanged notices, so even a quiet week needs shards.
The weekly radar compiler and public client require both `allele_projection`
and `current_events` in the evidence for the parent release. An older release
can still pass its own archive verification. Rebuild it from the source files
before using it for coordinate and current-notice coverage. A historical change
table alone omits notices that persist without edits.

## Check the meaning of a weekly alert

For a complete local candidate, keep `observatory/` and `radar/` side by side.
Install PyArrow for both the review script and the `bm` executable. Supply an
independently reviewed SHA-256 for `radar/radar.json`. The script verifies the
parent and its ClinVar objects, derives the expected transitions and writes
three temporary inputs. The first lists every changed accession. The two VCFs
contain only sites with a shared allele ID and exact assembly, chromosome,
position, REF and ALT in both observations. They contain no accession or
classification hint.

~~~bash
python -m benchmarks.bioclaimbench.weekly_check "$PAIR" \
  --bm "$(command -v bm)" --expect "$RADAR_SHA256" \
  --transitions transitions.tsv
~~~

The optional TSV is created only after the full CLI result agrees on input
hashes, counts, source lines, matched tokens, accessions, labels and allele IDs.
An existing output is left untouched. One row represents one VCV. The last
two columns list verified matching sites, separated by `|` when necessary.
A blank coordinate column means the allele could not be paired on that build.
`B` and `P` include their respective likely categories, `U` indicates uncertain
significance and `!` a conflict. Only broad shifts, new conflicts and transitions
from a conflict to a single group enter this file. The JSON summary preserves
the other categories, including missing comparisons.

### One historical replay

The local 2026-12-18 rehearsal used complete weekly VCV XML archives for
[December 8](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/weekly_release/ClinVarVCVRelease_2026-1208.xml.gz)
and [December 15](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/weekly_release/ClinVarVCVRelease_2026-1215.xml.gz).
The provider rotates these files. The 4,714,721 and 4,718,227 observations
shared 4,546,824 unchanged rows. The remaining 171,403 include 3,506 additions.

| Starting group | To benign | To uncertain | To pathogenic | To conflict |
| --- | ---: | ---: | ---: | ---: |
| Benign | — | 8 | 0 | 81 |
| Uncertain | 4 | — | 9 | 258 |
| Pathogenic | 0 | 5 | — | 16 |
| Conflict | 25 | 10 | 11 | — |

All 26 broad shifts involved the uncertain category. Another 355 VCVs
acquired a conflict and 46 left one. The 427 rows had exact sites on both
assemblies. Of the 3,820 accession alerts, 3,388 lacked a comparison, three
involved classification availability and two had another change. There were
407 same-group changes, kept out of the alert count. Each assembly had 431
site matches, from 167,043 GRCh37 and 167,024 GRCh38 distinct shared sites.
The two assemblies overlap. Counting them together would double-count events.
The Python and Rust paths agreed on all 4,682 file-line matches and the
exported TSV (SHA-256 `99610792e423dc0d5f590aaa1666a89db35d9225c5a3c09c5894da33c2b7dd1f`).
This comparison tests field extraction and policy consistency. Clinical
adjudication would require separate evidence and review.

### Look for transitions that the XML workflow might have missed

Recount broad transitions from the public [GRCh37](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/weekly/)
and [GRCh38](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/) VCF exports.
[The separate reader](../benchmarks/bioclaimbench/weekly_vcf.py) merges both entire
files on each build before opening the XML-derived TSV. Each identity includes
the chromosome, position, REF, ALT, variation ID and allele ID. Only literal
ACGT alleles of 1–200 bases on the primary chromosomes enter the comparison.
The primary classification comes from `CLNSIG`. Included haplotypes and
conflicting submitter labels in other fields do not supply that classification.

| Assembly | Paired identities | Outside the four primary groups on either side | Unchanged within the comparison | Changed within a group | Changed group or conflict |
| --- | ---: | ---: | ---: | ---: | ---: |
| GRCh37 | 4,617,441 | 255,027 | 4,361,580 | 407 | 427 |
| GRCh38 | 4,617,073 | 254,971 | 4,361,268 | 407 | 427 |

The last four columns partition paired identities. A change in an additional
trait alongside a change in group would be counted separately. None occurred
here. The reader counts unmatched and out-of-scope rows before comparing
labels. This includes eight non-primary contig rows on each GRCh37 date and
51 on each GRCh38 date. Of the 427 VCF transitions on each assembly, all
matched the XML accession, allele, precise location, original classifications,
direction and event type. No additional XML transition had a site outside
the VCF result. The two exports share a provider. Agreement checks extraction
and matching, with no independent clinical adjudication.

~~~bash
python -m benchmarks.bioclaimbench.weekly_vcf
python -m benchmarks.bioclaimbench.weekly_vcf --transitions transitions.tsv
~~~

The offline panel stores both VCF comparison summaries, the transition
witnesses, original source URLs and file digests. To reconstruct it locally,
save each `clinvar_YYYYMMDD.vcf.gz` as `GRCh37-YYYYMMDD.vcf.gz` or
`GRCh38-YYYYMMDD.vcf.gz` in one directory for the two December dates.
Use `--vcfs` alone to repeat the whole comparison. Supplying `--bm` also
runs the installed CLI on both complete annotated files per build and
checks physical line numbers against the VCF-derived changes.

~~~bash
python -m benchmarks.bioclaimbench.weekly_vcf --vcfs "$RAW_VCFS" \
  --transitions transitions.tsv --bm "$(command -v bm)" \
  --catalog "$PAIR/radar" --expect "$RADAR_SHA256"
~~~

### Can the same position point to a different allele?

Two releases can agree on the coordinates while a submitted ID belongs
to another ALT. To check that case, the [identity controls](../benchmarks/bioclaimbench/identity_controls.py)
use public records for all 81 eligible GRCh38 sites. At each site one
SNV changes group and another stays stable. Each pair is merged into
synthetic VCF lines with both ALT orders. The projections preserve the
public record IDs and source line numbers. Rebuild them from the same
two GRCh38 files with the [extraction script](../benchmarks/bioclaimbench/studies/biomni/panel.py).

~~~bash
python -m benchmarks.bioclaimbench.identity_controls \
  --bm "$(command -v bm)" --catalog "$PAIR/radar"
~~~

The command expects the pinned December 18 rehearsal catalog and an
installed build with PyArrow. Add `--native /path/to/libbiomount_radar.so`
to compare the complete reports. Both readers locate the same changed
allele and return the expected status on all 3,888 rows.

| Field | Correct assignment | Reversed values | Too few values |
| --- | ---: | ---: | ---: |
| `ALLELEID` | 324 | 324 | 324 |
| `VCV` | 324 | 324 | 324 |
| `VariationID` | 324 | 324 | 324 |
| `CLNHGVS`, simple genomic substitutions | 324 | 324 | 324 |

Each cell covers two orders and both `Number=A` and `Number=R`.
The first column retains the actual change. The second yields
`identity_mismatch`, the third `identity_unresolved`. In both cases
`reported_kind` preserves the database event. The incomplete HGVS
column caught a regression where the reader silently skipped values
it could not assign. These constructed inputs exercise the parser.
They give no estimate of the prevalence of ID errors in submitted data.

## Optional normalized windows

By default the scheduled collector preserves literal coordinates and gap
intervals. Setting the independent repository variable
`BIOMOUNT_OBSERVATORY_REFERENCE_WINDOWS=true` enables the `weekly --fetch-references`
path for an already enabled deployment. It does not activate the workflow or
sign anything. The first baseline run skips reference downloads. Subsequent
runs use the same fixed public chromosome list regardless of the changed
variants. Stage only in a dedicated public observation runner.

The collector fetches [GRCh37.p13](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.25/)
and [GRCh38.p14](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)
primary chromosomes from NCBI, one compressed FASTA at a time. The two builds
share NC_012920.1. All 49 distinct sequences must match the expected accession,
length and [packaged RefGet digest](../biomount/data/chromosomes.tsv). A missing
or corrupt reference stops preparation. A fresh offline Biomount scope uses
only the staged directory during comparison. Only bounded normalization windows
and public projected fields reach the candidate. Unresolved alleles retain
[coverage gaps](observatory-sources.md). A successful opt-in comparison reports
`reference_sequences=49`.

The 2026-12-15 local validation retrieved and verified all 49 distinct
sequences independently, covering 6,183,963,813 bases. All 250 packaged
[probe positions](../biomount/data/assembly-probes.tsv) agreed with both
assemblies. The check released each chromosome after testing it. A full
candidate build still needs space for all verified chromosomes at once.
Sparse agreement cannot establish the assembly of an unknown VCF.

To use an existing, independently verified local RefGet store, place its raw
`SQ.*` files directly in `$ROOT/references` and use the offline preparation
step after capture. The following command keeps the captured files available
for independent replay. Use one fresh runner directory per observation.

~~~bash
python scripts/observatory_inputs.py prepare --root "$ROOT" --run "$RUN" \
  --candidate "$CANDIDATE" --reference-windows
~~~

The automatic `weekly` path projects in a temporary directory and releases its
raw inputs after checking sizes, hashes, row floors and checkpoint limits.
It stages the chromosomes only after that step. They total 6,183,963,813
uncompressed bytes. The staging preflight also reserves 1,500,000,000 bytes
for a candidate plus 256 MiB for scratch space. Measure the earlier peak
separately, including the current XML archive, temporary compressed runs and both
checkpoints. These budgets do not guarantee fit or completion on a hosted runner.
Preserve independently obtained original releases and reference versions
outside Actions if full replay is required.

## Recovery and retention

The job accepts a checkpoint only from the most recent successful official
main-branch run. It verifies the artifact ZIP digest, exact file set, individual
compressed hashes, row counts, strict ordering, source receipts and chronological
continuity. It accepts no serialized database. Failure leaves the previous
successful baseline in force. Retry from the last success. An expired, missing
or corrupt prior checkpoint stops collection and requires recovery of the
reviewed artifact. Do not silently start a fresh series. A comparison across
more than seven days reports `history_gap=true`. A two-date comparison may
still be useful, but it cannot fill the missing week for a `watch --since`
check. Retain every independently verified release in the consumer's archive.

* `checkpoint-RUN-ATTEMPT` contains only the capture receipt and four compressed
  projections. Retain for 28 days. The archive limit is 1 GiB, with 1 MiB
  reserved at build time for ZIP overhead. Producer and reader both limit one
  decompressed row to 1 MiB and each decompressed source to 16 GiB.
* `observatory-RUN-ATTEMPT` contains only the canonical manifest and
  content-addressed Parquet changes and current notices. Retain for 90 days.
  A laboratory needs a separate archive of verified releases for longer history.
  The limit is 1,500,000,000 bytes including the manifest.
* `radar-RUN-ATTEMPT` is a separate 90-day candidate for [selective reads](radar.md). The build joins the verified four-source release with the previous and current monthly accepted CIViC evidence exports, records both SHA-256 values and replays every Parquet block. Compare the previous month even when a week crosses New Year. A missing export or unexpected coverage drop stops the range build. The four-source candidate keeps its original identity.
* The scheduled job uses read-only repository permissions and a 345-minute
  timeout. Temporary files stay on the runner. Checkpoint storage and runner minutes may incur costs.
* Keep the publisher disabled until independent replay, license review, branch
  protection and deployment approvals are complete. The acquisition job has
  no signing credentials.

### Reconstruct a local checkpoint

When storing both projections is expensive, a retained complete four-source
release can also serve as a reversible change log. First validate both
checkpoints and the parent. Save the printed `receipt_sha256` in a separate
trusted record. Use `--trusted-root` for a signed parent on each call.

~~~bash
python -m scripts.replay_checkpoint record "$PARENT" "$BASELINE" "$CURRENT" receipts.json \
  --expect "$PARENT_RELEASE_ID"
python -m scripts.replay_checkpoint recover "$PARENT" "$CURRENT" receipts.json recovered-old \
  --to baseline --expect "$RECEIPT_SHA256"
python -m scripts.replay_checkpoint recover "$PARENT" recovered-old receipts.json recovered-new \
  --to current --expect "$RECEIPT_SHA256"
diff -qr "$BASELINE" recovered-old
diff -qr "$CURRENT" recovered-new
~~~

The reader performs a bounded merge of the sorted keys in a temporary
directory. It checks each old value, inserted and deleted key, row count and
original compressed hash before exposing a new folder. A different compressor
or runtime may fail the byte check. Test both directions on your archive
before changing retention. Neither command promotes a CI checkpoint. A
reviewed digest establishes identity. A signed release also binds its issuer.

In the replay above, the two checkpoint directories occupied 589,585,422
bytes. The current checkpoint and both capture receipts occupied 294,936,815
bytes. The 294,648,607-byte reduction assumes the full parent is retained in
either case. That parent included the December 11–17 Retraction Watch window,
December 1–18 HGNC records and unchanged MANE 1.5. CIViC came from separate
November and December exports. Recovery covers the four projections and
their receipts. The original XML, CIViC exports and enriched reference windows
need separate retention. The tool rejects enriched releases, where coordinates
may have been filtered.
