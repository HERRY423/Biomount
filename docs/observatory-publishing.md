# Install and verify a weekly Observatory release

The [collection workflow](../.github/workflows/observatory.yml) creates a candidate. A maintainer can start the [publication workflow](../.github/workflows/publish-observatory.yml) after review. Each release contains a canonical `manifest.json`, a detached `manifest.sigstore.json` and the `objects/<sha256>.parquet` shards named in the manifest. Current manifests use `current_events` to retain literature notices even for weeks without changes. Older releases may have no shards. Use an up-to-date reader for current manifests.

## Review the optional five-source range catalog

Use the [weekly review](observatory-weekly.md) candidate and the matching `radar-RUN-ATTEMPT` artifact. Keep the exact PyArrow version used by the production jobs. After checking the source licenses, dates and coverage, rebuild in a fresh directory and compare all three files.

```sh
python -m scripts.radar_weekly candidate rebuilt --expect "$RELEASE_ID" \
  --civic previous/ClinicalEvidenceSummaries.tsv current/ClinicalEvidenceSummaries.tsv
for file in radar.json radar.idx radar.blocks ; do cmp "reviewed/$file" "rebuilt/$file" || exit 1 ; done
sha256sum rebuilt/radar.json
```

The optional `radar_sha256` input to the protected publisher is the reviewed hash of `radar.json`. The publisher retrieves the two dated CIViC exports again and requires a matching rebuild before signing. The four range assets, including `radar.sigstore.json`, accompany the dated GitHub release. The Git and OCI copies retain the original four-source release. Leave the field empty to publish only the original assets. Verify the [reader](radar.md#check-a-different-catalog) against an approved release before enabling remote reads. The local sample rehearsal cannot satisfy full publication checks.

## Install a signed observation with the development CLI

Obtain the publisher's `observatory.zip`, the reviewed 64-digit release ID
and an independently verified [Sigstore trust root](public-signatures.md).
Install Cosign 3 and Biomount with its columnar extra. The product release
`v0.3.0` does not include a public feed. The commands below require a
separately published observation and a build with `bm data feed sync`.

~~~bash
bm --mode offline data feed sync observatory.zip --expect "$RELEASE_ID" \
  --trusted-root "$TRUSTED_ROOT" --out weekly
bm --mode offline watch paper.md --observatory weekly --expect "$RELEASE_ID" \
  --trusted-root "$TRUSTED_ROOT" --max-age-days 14 --text
~~~

For a reviewed GitHub asset, set `OBSERVED` to the signed UTC observation
date in `YYYY-MM-DD` form. Only the sync step can download an asset.

~~~bash
bm --mode open data feed sync \
  "https://github.com/HERRY423/Biomount/releases/download/observatory-${OBSERVED}/observatory.zip" \
  --expect "$RELEASE_ID" --trusted-root "$TRUSTED_ROOT" --out weekly
~~~

Remote sync requires explicit open mode and respects stricter project or
environment settings. The URL contains the public observation date only.
HTTPS requests are limited to GitHub and its release asset host.
Verification runs offline. Use an independent, protected root file outside
the store. The ZIP must match the publishing script's uncompressed layout
and the 1.5 GiB size limit. The client accepts full-scope releases only.
The default age limit is 14 days. Set `--max-age-days` explicitly for an
older observation. Future dates always fail.

Keep a dedicated local directory with trusted writers. Each successful sync
retains a verified `releases/<release_id>` directory. The client atomically
advances `head.json` after checking the signature, every Parquet shard and
continuity with the previous full release. Install missing intervals in order.
A failed sync never selects a partially checked release. The JSON receipt's
`directory` field identifies the exact version for reproducible offline reads.
Use an external ID pin to detect replacement of the entire local store.

## Install continuous history in one sync

Use the **same dated release** for the head ID and the SHA-256 of the
exact `rolling.json` bytes. Check both pins through a trusted channel.
The index lists release IDs and UTC dates. It carries no study identifiers.
The publisher signs each weekly manifest. The separate index pin binds the
selection and order of weeks. A signed head alone cannot authenticate an
arbitrary list of older observations.

Set `SINCE` to the first month to review, in `YYYY-MM` form. The latest
observation's calendar month and the preceding eleven are eligible. For
example, a December 2026 head permits January through December 2026 if
the chain goes back far enough. Use the current checkout and Cosign 3.

~~~bash
assets="https://github.com/HERRY423/Biomount/releases/download"
bm --mode open data feed sync "$assets/observatory-$OBSERVED/rolling.json" \
  --since "$SINCE" --history-sha256 "$INDEX_SHA256" --expect "$RELEASE_ID" \
  --trusted-root "$TRUSTED_ROOT" --out weekly
bm --mode offline watch paper.bib --observatory weekly --since "$SINCE" \
  --expect "$RELEASE_ID" --trusted-root "$TRUSTED_ROOT" --text
~~~

For an air-gapped install, place `rolling.json` and the corresponding
`observatory-YYYY-MM-DD.zip` files together in an incoming directory.
Rename each release's `observatory.zip` using its observation date. Keep
the original bytes. The following command uses only local files.

~~~bash
bm --mode offline data feed sync incoming/rolling.json \
  --since "$SINCE" --history-sha256 "$INDEX_SHA256" --expect "$RELEASE_ID" \
  --trusted-root "$TRUSTED_ROOT" --out weekly
~~~

The client includes the nearest observation on or before the first day of
the month. Adjacent observations must be one to seven days apart and match
across **all four** source receipts. The client checks the manifests,
signatures and shard contents before replacing the active head. Reserve
space for all missing unpacked releases. A retry can reuse verified weeks.
A gap starts a separate history. Keep the old store for reproducibility
and choose an empty destination to start again after a break.

Repeat `--since` on **watch** to include intermediate molecular changes,
including reversals. A scan without that flag uses only the head.
Current literature notices come from the latest table, so a long-standing
notice can be found even when the paper did not change this week.
A missing month boundary stops the scan. The index can contain fewer
than twelve months, especially at launch.

## Maintainer checklist

- Protect `main` and the workflow files. In GitHub, restrict the `public-observatory` environment to `main`, require reviewers and prevent self-approval. **A repository administrator must enable these protections.** Limit write access to the `observatory` branch and GHCR package. Block force pushes and deletions.
- Check the release, completeness, license and attribution for each of the [four public sources](observatory-sources.md) against the collection logs. Replay both observations if needed. Record an independently confirmed `release_id`. Minimum row counts and overlap checks detect only some truncations.
- Select `observatory-<run_id>-<run_attempt>` from a successful run on `main`. Enter its numeric artifact ID and the matching 64-character lowercase hexadecimal `release_id`. Reviewers should confirm both values. Publish only data cleared for redistribution. Sigstore makes the signer identity and digest public.
- The [publication script](../scripts/publish_observatory.py) checks the public repository, workflow, event, branch, commit, run attempt and file inventory. Before signing, it applies the checks from `bm --mode offline data observatory verify DIR --require-full --expect ID`. Samples, incorrect digests, unexpected files and nonstandard fields fail. Each shard is limited to 32 MiB. The Actions artifact must match its reported size and SHA-256. Extracted candidate files may total at most 1,500,000,000 bytes. New candidates must include both the allele projection and the current literature table.
- The workflow signs the manifest with Cosign via GitHub OIDC and verifies the certificate and Rekor inclusion proof. The manifest binds the digest of every shard. Upstream accuracy and permission to redistribute require separate checks.

## Publication order and retries

1. Git stores releases under `releases/<release_id>/` on the `observatory` branch. The branch starts with a parentless commit. Further updates use ordinary pushes and leave `main` untouched. On retry, an existing release must match file by file. The script verifies and reuses the original signature.
2. ORAS builds a local OCI layout with one layer per shard and copies it by digest to `ghcr.io/herry423/biomount-observatory`. The script adds a missing `<release_id>` tag and fails on a conflicting tag. Anonymous resolution must return the same digest.
3. The workflow stages `observatory.zip` and `rolling.json` in the same GitHub draft tagged `observatory-<YYYY-MM-DD>`. It compares both downloads byte for byte before publication. A retry may fill in missing draft files. A conflicting or incomplete public release stops the job. Preserve the head ID and index SHA-256 from the reviewed run. The release notes include the actual date range and reference window availability.

These services update independently. If a later step fails, rerun with the same inputs while the candidate remains valid. **New GHCR packages are usually private.** An administrator may need to enable public access after license review. The workflow runs serially. Restrict other credentials that could change tags concurrently. Keep the logged OCI digest and both original observations separately.

## Verify a Git or OCI copy

Obtain the expected `release_id` independently. For OCI also obtain the trusted `oci_digest` starting with `sha256:`. The OCI digest covers the signature and layer metadata, while Biomount’s release ID identifies the manifest content. Choose one of the following downloads. Both require network access.

~~~bash
oras pull "ghcr.io/herry423/biomount-observatory@${oci_digest}" -o weekly
dir=weekly
~~~

~~~bash
git clone --depth 1 --single-branch --branch observatory --filter=blob:none --sparse \
  https://github.com/HERRY423/Biomount.git mirror
git -C mirror sparse-checkout set "releases/$release_id"
dir="mirror/releases/$release_id"
~~~

For either download, install Biomount with the columnar extra and Cosign 3. Supply an [independent trust root](public-signatures.md#prepare-a-trust-root) verified through Sigstore TUF. The explicit bundle path makes a missing signature fatal.

~~~bash
bm --mode offline data observatory verify "$dir" --require-full --expect "$release_id" \
  --sigstore-bundle "$dir/manifest.sigstore.json" --trusted-root /etc/biomount/trusted_root.json
~~~

The verifier requires certificate identity `https://github.com/HERRY423/Biomount/.github/workflows/publish-observatory.yml@refs/heads/main` and issuer `https://token.actions.githubusercontent.com`. Inspect `sigstore` and the per-source counts. Checking files and signatures alone leaves `replayed` at `false`. Add `--baseline OLD_DIR --current NEW_DIR` to check the changes against both observations. [Project advisories](public-signatures.md) have a separate format and signing identity.

## Standalone recipient and release asset

The approved publisher prepares a deterministic `observatory.zip` containing
only the verified manifest, its official Sigstore bundle and referenced
Parquet objects. The GitHub release uses a dated `observatory-YYYY-MM-DD` tag,
leaves the product's latest release intact, and checks a fresh download against
the original bytes. A retry never overwrites an existing release.

Generate the separate action directory with the reviewed wheel's exact hash.

~~~bash
python scripts/distribution.py action channels --version 0.3.0 \
  --expect "$TRUSTED_CHANNEL_MANIFEST_SHA256" --out biomount-watch-action
~~~

Review the generated directory separately. Distribution and public posting
require explicit authorization. The [action guide](../.github/actions/biomount-watch/README.md)
describes offline execution and independent trust. A development checkout can
test the legacy stream action with its installed environment. Regenerate the
standalone action every time the wheel bytes change.
