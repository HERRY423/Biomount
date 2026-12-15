# Weekly public observations

The [candidate workflow](../.github/workflows/observatory.yml) is disabled by default.
It can run on Saturday at 07:37 UTC or manually on the official main branch.
It needs no persistent runner. Keep public observation jobs separate from
private studies. Enable only after reviewing provider terms and the repository's
artifact visibility. Set `BIOMOUNT_OBSERVATORY_ENABLED` to `true` for that deployment.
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

The runner downloads one full release, currently about 6 GB compressed for
ClinVar, and sorts one source at a time into temporary SQLite. The first successful
run establishes the baseline. It does not create a delta. Subsequent runs merge
two ordered compressed projections with bounded memory. Floors are 1,000,000
ClinVar, 10,000 MANE, 30,000 HGNC and 10,000 Retraction Watch rows. Fewer than
80% shared keys relative to the larger collection stops the build. An observation
date identifies collection time. The sources have different update calendars.

## Recovery and retention

The job accepts a checkpoint only from the most recent successful official
main-branch run. It verifies the artifact ZIP digest, exact file set, individual
compressed hashes, row counts, strict ordering, source receipts and chronological
continuity. It accepts no serialized database. Failure leaves the previous
successful baseline in force. Retry from the last success. An expired, missing
or corrupt prior checkpoint stops collection and requires recovery of the
reviewed artifact. Do not silently start a fresh series.

* `checkpoint-RUN-ATTEMPT` contains only the capture receipt and four compressed
  projections. Retain for 28 days. The limit is 1 GiB.
* `observatory-RUN-ATTEMPT` contains only the canonical manifest and
  content-addressed Parquet changes. Retain for 90 days. The limit is
  1,500,000,000 bytes including the manifest.
* The scheduled job uses read-only repository permissions and a 345-minute
  timeout. Original archives and temporary indexes remain on the ephemeral
  runner. Checkpoint storage and runner minutes may incur costs.
* Keep the publisher disabled until independent replay, license review, branch
  protection and deployment approvals are complete. The acquisition job has
  no signing credentials.
