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
* The scheduled job uses read-only repository permissions and a 345-minute
  timeout. Temporary files stay on the runner. Checkpoint storage and runner minutes may incur costs.
* Keep the publisher disabled until independent replay, license review, branch
  protection and deployment approvals are complete. The acquisition job has
  no signing credentials.
