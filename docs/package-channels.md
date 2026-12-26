# Stage Homebrew and container candidates

Use one [verified Python release](distribution.md) to prepare the same software for a Homebrew tap and a BioContainers review. Staging reads local files and writes a new directory. It performs no uploads, image pulls, formula installations or registry updates.

## Reproduce the channel files

Set `RELEASE` to the original release directory containing `dist/`, `recipes/`, `server.json` and `SHA256SUMS`. Supply the independently reviewed SHA-256 of that release's `SHA256SUMS` as `TRUSTED_MANIFEST_SHA256`. Use the exact candidate version for both commands.

~~~sh
version=0.5.0
python scripts/stage_channels.py "$RELEASE" --version "$version" \
  --expect "$TRUSTED_MANIFEST_SHA256" --out channels
python scripts/stage_channels.py "$RELEASE" --version "$version" \
  --expect "$TRUSTED_MANIFEST_SHA256" --verify channels
~~~

Both runs should print the same `channels_manifest_sha256`. Replay regenerates the expected files from the original release and compares the entire directory. It rejects extra files, links, altered hashes and modifications to a formula or Dockerfile even if someone has updated the local checksum list.

| File | Review |
| --- | --- |
| `Formula/biomount.rb` | Python 3.12 virtual environment, upstream sdist SHA-256, two offline smoke tests |
| `biocontainers/Dockerfile` | Same pinned Python base as native CI, original wheel hash, offline installation, unprivileged user |
| `biocontainers/*.whl` | Exact original Python wheel |
| `release.sha256` | Digest of the source release manifest |
| `SHA256SUMS` | Sorted SHA-256 values covering the four files above |

## Check each target

The Homebrew formula references the versioned PyPI source archive. The downloaded bytes must equal the reviewed sdist. A candidate that reuses a local version number may have different bytes from an existing release. Choose a fresh release version before public distribution. Run `ruby -c channels/Formula/biomount.rb` for a syntax check. Run Homebrew audit, install and test in a disposable tap on a supported host once the pinned source is available.

For container testing, preload the exact base image on the builder. Docker can attempt to fetch a missing base even with network access disabled for build steps. Keep the image local and use a local tag.

~~~sh
docker build --network=none --pull=false -t biomount-local:"$version" channels/biocontainers
docker run --rm --network=none biomount-local:"$version" bm --mode offline watch --demo --text
~~~

The exercise should report `VCV000598618` with review stars moving from one to two. The local image includes the standard library CLI and stdio MCP server. Additional integrations such as HTTP and FUSE need their own dependencies.

The upstream BioContainers channel for Bioconda packages uses the reviewed recipe in `$RELEASE/recipes/biomount/meta.yaml`. Registry acceptance, native package audits and independently verified image digests remain separate release steps.

## Supply-chain checks

The [Scorecard job](../.github/workflows/scorecard.yml) runs on a manual main dispatch and keeps its result in the workflow artifacts. The [package workflow](../.github/workflows/package.yml) can pass the SHA-256 digests of the built wheel and sdist to the SLSA generic generator on a protected tag. Selecting that option signs a public provenance statement and can write to a transparency log. Leave it off for private review. If selected alongside publication, a failed provenance job blocks publication. Verify the returned provenance and exact artifact hashes before making a build-level claim. The template alone confers no certification.

## A small offline verifier

For a public ClinVar review-star study, a maintainer can give recipients a Python archive with a single operation. The [builder](../scripts/stage_replay.py) extracts the [reviewed file list](../distribution/replay-files.txt) from the pinned wheel. It excludes the statistical engines, experimental code, proxy, server, sandbox and filesystem runtime. The archive checks a public study and its BCR. It cannot prepare a study, acquire evidence or issue new statements.

```sh
python scripts/stage_replay.py "$RELEASE" --version "$version" --expect "$TRUSTED_MANIFEST_SHA256" --out replay.pyz
python -I -S replay.pyz study --expect-lock "$LOCK_SHA256" --expect-statement "$STATEMENT_SHA256"
```

Before execution, verify the archive digest against a trusted copy. Supply the lock and statement digests independently. Put the seven public files in `study/crate`, beside `study/biomount.lock`, `study/baseline`, `study/current` and `study/review.claim`. For OpenSSH signatures, also supply the detached signature in the crate plus `--identity NAME --allowed-signers TRUST`. Pin the policy separately. Use the complete package for additional profiles and Sigstore checks. See the [browser alternative](browser-review.md) for checking only recorded values.
