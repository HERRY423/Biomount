# ClinVar Drift Digest · December 2026

This is an offline editorial rehearsal. No issue was posted or delivered to a lab. No live weekly scan or publisher key is involved.

## Read the issue

Open `2026-12/index.html` in the companion review package. Each of the four audit links opens a standalone report. Select **Verify practice signature** in a browser with Ed25519 support. The signature covers the embedded audit, the original watch ID and a SHA-256 reference to the index. The browser does not fetch or verify the separate index. Keep the reports together to check the whole issue.

From the issue directory, run these commands to verify the signed file list and then all nine files, including the monthly evidence and index.

```sh
ssh-keygen -Y verify -f allowed_signers -I biomount-practice -n file -s SHA256SUMS.sig < SHA256SUMS
sha256sum -c SHA256SUMS
```

The included key demonstrates integrity relative to that key. Anyone can replace an entire practice bundle. Use a separately trusted channel to check its fingerprint. The key has no publisher authority.

## Reproduce locally

Use a source checkout with Biomount's Observatory dependencies and OpenSSH. The separate review package supplies `inputs/`, including three canonical GRCh38 projections (`2026-10.json` through `2026-12.json`) and a sample Observatory release under `bundle/`. These files are outside Git. From the checkout, pass the inputs and a new output directory whose parent exists.

```sh
python examples/clinvar-digest/build.py /path/to/digest/inputs /tmp/new-issue
```

An optional third positional directory containing all three original NCBI `variant_summary_YYYY-MM.txt.gz` archives enables a complete re-scan. The script checks sizes, row counts, digests and projected rows. Each run discards its signing key, so compare the index and projections by hash, then verify the new practice signatures separately.

## How to read the counts

- The preselected 51 AlleleIDs and rules come from `examples/clinvar-history/`. Archive pins and dates come from `examples/clinvar-months/catalog.json`. Only 45 rows had unambiguous, placement-matched pairs per interval. The six missing rows remain unknown. The two October–November leads are historical context. Neither is a November–December change.
- The public cohort excerpt is the nf-core test copy of 1000 Genomes phase 1. All 201 indels required additional GRCh37 reference data. A complete, matching reference and suitable feed coverage would be needed for a substantive follow-up.
- Only PMC4796320.1 and PMC4985612.1 were scanned. Both public full texts and the VCF are checked against `tests/upstream/sources.tsv`. The DOI/PMID counts include article metadata and funder IDs. The 71 mentions contain 68 distinct strings across the pair. All were uncovered. The scan provides no evidence of publication status or patient impact.
- Release `d6a155e1175b355cf6f61c550d05a869d51dcb369e4d58ea7d00bdc31bd065a9` is a pinned sample observed on December 15. Its [Crossref Retraction Watch](https://www.crossref.org/documentation/retrieve-metadata/retraction-watch/) snapshot has 74,615 current event rows with identical baseline and current source hashes. It has one [ClinVar APP](https://www.ncbi.nlm.nih.gov/clinvar/variation/18088/) comparison. A deliberately constructed GRCh38 VCF reproduces this version-only lead. The control never contributes to the cohort, manuscript or monthly counts.

For another issue, review the new source pins, reporting period, coverage and editorial statements together. Do not republish this template on a new date.
