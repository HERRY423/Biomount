# Verify the 0.5.0 release

Download the Python wheel or source distribution and `SHA256SUMS` from [GitHub Releases](https://github.com/HERRY423/Biomount/releases/tag/v0.5.0). Run `sha256sum --check --ignore-missing SHA256SUMS` in the download directory and check that your chosen file is reported as OK. The Bioconda recipe and MCP Registry metadata are inputs to their respective publication processes. The [watch action](../.github/actions/biomount-watch/README.md) and optional [Linux runtime](../rust/mcpfs/UPSTREAM.md) have separate packages.

## Install the reference engines separately

For table locks, claim evaluation, receipts and replay of the workflow example install only the core wheel. The reference RNA and spatial implementations and R scripts ship in the separate `biomount-reference-stats` wheel. Use an exact matching core version in the same environment to run those tools or read older snapshots that depend on the reference implementations. The optional package still needs the analysis dependencies for the requested operation.

```sh
python -m pip install --no-index ./biomount-0.5.0-py3-none-any.whl ./biomount_reference_stats-0.5.0-py3-none-any.whl
python -m pip check
```

In a source checkout both trees are available. Test the wheel from an unrelated directory in a clean virtual environment. A core-only install must omit the engines and report how to install them when requested.

## Build on a trusted machine

The following commands build and test the 0.5.0 source tree locally. Use a separate directory for the local build so you can compare it with the published files.

Use a clean checkout with Python 3.12 and the [release build versions](../distribution/build-requirements.txt). Building executes the source without build isolation. Verification uses the standard library and reads archives as data. The commands below run in a POSIX shell.

```sh
set -eu
python -m pip install -r distribution/build-requirements.txt
work=$(mktemp -d)
out="$work/biomount-0.5.0"
python scripts/distribution.py build --version 0.5.0 --out "$out"
python scripts/distribution.py verify "$out" --version 0.5.0
```

The local builder normalizes archive ownership, mode and timestamp metadata before generating hashes. `SOURCE_DATE_EPOCH` defaults to the first date supported by ZIP, 1 January 1980. Use the same value and build environment in independent runs. Compare the two `SHA256SUMS` files. Supplying existing artifacts via `--from-dist` preserves those bytes without rewriting either archive.

| Files | What to review |
| --- | --- |
| `dist/*.tar.gz` and `dist/*.whl` | Name, version, MCP ownership marker, all three entry points and identical package contents |
| `recipes/biomount/meta.yaml` | Source URL, version, archive SHA-256 and the offline smoke tests |
| `server.json` | GitHub namespace, exact PyPI version, stdio transport and offline mode |
| `SHA256SUMS` | Digests for all four files above |

For a handoff, obtain the manifest SHA-256 from an independent trusted channel. Add `--expect "$TRUSTED_MANIFEST_SHA256"` to the verification command. Without this pin, verification establishes only internal consistency. Use `build --from-dist dist` to bind metadata to exact previously built archives. Rebuilding can change their digests.

## Exercise the installed wheel outside the checkout

```sh
python -m venv "$work/install"
. "$work/install/bin/activate"
cd "$work"
python -m pip install --no-index --no-deps "$out"/dist/*.whl
python -m pip check
bm --mode offline data check
for cmd in watch claim report serve data; do bm "$cmd" --help; done
biomountd --help
bm watch --demo --out review
bm report build review --out review.html
```

With uv installed, use only the local release files to check the same MCP initialization used by clients.

```sh
printf '%s\n' '{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","clientInfo":{"name":"check","version":"0"},"capabilities":{}}}' |
  uvx --offline --no-index --find-links "$out/dist" biomount@0.5.0 --mode offline serve
```

Expect `result.serverInfo.name` to equal `biomount` and its version to equal `0.5.0`. Start an [offline daemon](daemon.md) to test repeated authenticated requests. Columnar access needs the optional dependency set.

## Build the optional Linux runtime

The Linux downloads attached to v0.3.0 target x86-64 and require compatible glibc and OpenSSL 3 libraries. The following instructions apply to builds from this checkout. They do not change the published binaries.

For a local GNU/Linux build, follow the [runtime guide](../rust/mcpfs/UPSTREAM.md). This produces a host-specific `linux_*` wheel. Keep it out of the PyPI upload. Each helper must pass its capability check and the ELF dependency check for system OpenSSL and libfuse. Mounting still requires FUSE 3 and access to `/dev/fuse`. The CLI and daemon work without a mount.

For a portable build, run these commands once on native x86-64 and again on native ARM64. Use a trusted checkout, Docker, Python and a GNU/Linux toolchain installed by rustup. The builder downloads a digest-pinned PyPA image and build dependencies, compiles the locked workspace on glibc 2.28, then installs and runs the wheel in that same environment.

```sh
version=$(python3 -c 'import biomount; print(biomount.__version__)')
out="$PWD/portable-$(uname -m)"
bash scripts/manylinux.sh "$version" "$out"
(cd "$out/native" && sha256sum --check SHA256SUMS)
```

The `runtime --manylinux` option requires `auditwheel==6.8.2` and `wheel==0.48.0`. The builder requests only the native `manylinux_2_28_x86_64` or `manylinux_2_28_aarch64` policy and disables ELF patching. An incompatible symbol, added library, rewritten executable or mismatched wheel tag fails the build. Recompile with a compatible toolchain if the check fails. Review both [CI matrix jobs](../.github/workflows/fuse-smoke.yml) and their output digests before distributing these packages. The jobs only retain candidates for review.

## Stage a GitHub release

Once the checks on `main` pass, tag that commit with the matching `vX.Y.Z` and create an empty draft for the existing tag. Run **Stage GitHub release assets** manually from `main` while the CI artifacts are available. The workflow checks the tag, successful push runs, archive digests, package manifest, wheel pin and both runtime manifests. It uploads to the draft only. It cannot replace an existing asset.

Before publishing, verify the draft's 13 files against `SHA256SUMS` and compare the wheel digest with the repository pin. Review the release notes and the tag target. Other registries have separate publication gates.

## Publication gates

Each distribution channel has separate requirements. Verify the [required checks](maintenance.md), the same wheel on Linux, macOS and Windows, the final release assets and the account permissions before publishing.

- **PyPI** requires a matching protected tag, the exact version in the manual [package workflow](../.github/workflows/package.yml), an approved environment and [Trusted Publishing](https://docs.pypi.org/trusted-publishers/). Preserve the reviewed hashes.
- **Bioconda** requires a matching PyPI archive. Run the recipe tests, review naming and licensing and follow the [contribution guide](https://bioconda.github.io/contributor/guidelines.html). The noarch package includes `biomount`, `bm` and `biomountd`.
- **MCP Registry** checks the [ownership marker](https://modelcontextprotocol.io/registry/package-types#pypi-packages) against `io.github.HERRY423/biomount`. Review the contents of `server.json` before running `mcp-publisher validate "$out/server.json"`. Version 1.8.37 of the official tool posts this descriptor, including the package name, version, repository and launch arguments, to the [Registry validation endpoint](https://registry.modelcontextprotocol.io/v0/validate). This step requires network access and leaves registration pending. Confirm [namespace ownership](https://modelcontextprotocol.io/registry/authentication) separately. Installation may contact a package index even when the server runs offline.
- **Watch action** must pin the reviewed wheel. A public feed also needs its own signature and consenting publisher. Keep private study data and HTML reports on the approved runner.
