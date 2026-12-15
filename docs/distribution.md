# Verify the 0.3.0 release

Download the Python wheel or source distribution and `SHA256SUMS` from [GitHub Releases](https://github.com/HERRY423/Biomount/releases/tag/v0.3.0). Run `sha256sum --check --ignore-missing SHA256SUMS` in the download directory and check that your chosen file is reported as OK. The Bioconda recipe and MCP Registry metadata are inputs to their respective publication processes. The [watch action](../.github/actions/biomount-watch/README.md) and optional [Linux runtime](../rust/mcpfs/UPSTREAM.md) have separate packages.

## Build on a trusted machine

Use a clean checkout with Python 3.12 and the [release build versions](../distribution/build-requirements.txt). Building executes the source without build isolation. Verification uses the standard library and reads archives as data. The commands below run in a POSIX shell.

```sh
set -eu
python -m pip install -r distribution/build-requirements.txt
work=$(mktemp -d)
out="$work/biomount-0.3.0"
python scripts/distribution.py build --version 0.3.0 --out "$out"
python scripts/distribution.py verify "$out" --version 0.3.0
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
  uvx --offline --no-index --find-links "$out/dist" biomount@0.3.0 --mode offline serve
```

Expect `result.serverInfo.name` to equal `biomount` and its version to equal `0.3.0`. Start an [offline daemon](daemon.md) to test repeated authenticated requests. Columnar access needs the optional dependency set.

## Publication gates

Each distribution channel has separate requirements. Verify the [required checks](maintenance.md), the same wheel on Linux, macOS and Windows, the final release assets and the account permissions before publishing.

- **PyPI** requires a matching protected tag, the exact version in the manual [package workflow](../.github/workflows/package.yml), an approved environment and [Trusted Publishing](https://docs.pypi.org/trusted-publishers/). Preserve the reviewed hashes.
- **Bioconda** requires a matching PyPI archive. Run the recipe tests, review naming and licensing and follow the [contribution guide](https://bioconda.github.io/contributor/guidelines.html). The noarch package includes `biomount`, `bm` and `biomountd`.
- **MCP Registry** checks the [ownership marker](https://modelcontextprotocol.io/registry/package-types#pypi-packages) against `io.github.HERRY423/biomount`. Validate `mcp-publisher validate "$out/server.json"` with the official tool. Confirm [namespace ownership](https://modelcontextprotocol.io/registry/authentication) separately. Installation may contact a package index even when the server runs offline.
- **Watch action** must pin the reviewed wheel. A public feed also needs its own signature and consenting publisher. Keep private study data and HTML reports on the approved runner.
