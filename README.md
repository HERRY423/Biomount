# Biomount
<!-- mcp-name: io.github.HERRY423/biomount -->

See which research claims need a second look when a source changes. Trace each change to the original records offline.

**Try it offline.** From the repository root with Python 3.9+, run one command. No installation or data download is needed.

```sh
python -m biomount watch --demo --text --html review.html
```

Open `review.html`. Expect **3 matches and 4 uncovered fields**. The ClinVar review status rose from one star to two. The classification stayed the same. Gaps remain unknown. This historical example is unsigned.

![Offline HTML review of a historical ClinVar change showing three matches and four coverage gaps](https://raw.githubusercontent.com/HERRY423/Biomount/main/docs/watch-demo.png)

[Signed practice file](docs/demo/review.html) · [Download and verify offline](docs/demo/README.md) · [Check your VCF or manuscript](docs/quickstart.md#check-your-own-vcf-or-manuscript)

**Using the release without a checkout?** Download and [check](docs/distribution.md) the [0.3.0 wheel](https://github.com/HERRY423/Biomount/releases/download/v0.3.0/biomount-0.3.0-py3-none-any.whl), then run this in the download directory with [uv](https://docs.astral.sh/uv/).

```sh
uvx --from ./biomount-0.3.0-py3-none-any.whl biomount watch --demo --text
```

The [release quickstart](docs/quickstart.md) builds HTML in two steps. Set `BIOMOUNT_LANG=zh` to opt into Chinese output.

[中文手册](docs/zh/manual.md) · [MCP setup](#connect-an-mcp-client) · [Offline verification](docs/verified-handoff.md) · [Python and R](docs/sdk.md) · [Runtime settings](docs/runtime-config.md) · [Release checks](docs/distribution.md) · [Citation](CITATION.cff)

## Check your own research

Use `bm watch`, `bm claim`, `bm report`, `bm serve` and `bm data`. The [command migration guide](docs/maintenance.md#command-migration) lists experimental tools and changes since the development builds.

- Compare a VCF with an installed advisory using `bm watch study.vcf.gz --assembly GRCh38 --stream NAME --text`. In 0.3.0, coordinate normalization uses local reference bases and ClinVar mapping needs a local index. Current sources can also use [coordinates in a trusted Observatory release](docs/quickstart.md#check-a-four-source-observatory-release). Identifier hits are leads for review.
- Evaluate declared conditions with `bm claim`. [Build and replay a report](docs/report-compiler-v2.md) or [inspect proofs offline](docs/report-browser.md). The compiler checks specific fields. Interpretation requires independent review.
- Run `python examples/public-drift/demo.py --decisions --work decision-study` to see why a changed field affects one decision and leaves another intact. Missing evidence leaves both undecided.
- Start a read-only MCP server over stdio with `biomount --mode offline serve --snapshot DIRECTORY`. The standard installation has no external runtime dependencies. FUSE is optional.

## Connect an MCP client

In a development checkout, choose a [verification workspace](docs/grounded-reports.md) to list fixed claims, draft a comparison, evaluate all premises and verify a report. A separately pinned feed enables read-only evidence checks. The [research memo](docs/report-compiler-v2.md) keeps author notes outside verified results and is available only through the local CLI and SDK.

Install the [wheel](https://github.com/HERRY423/Biomount/releases/download/v0.3.0/biomount-0.3.0-py3-none-any.whl) first. Check that `biomount --help` works in the environment used by your client.

**Claude Code**

```sh
claude mcp add --transport stdio biomount -- biomount --mode offline serve
```

**Cursor and Claude Desktop** use the same stdio entry. Merge the `biomount` entry into `mcpServers` in Cursor’s `.cursor/mcp.json` or Claude Desktop’s `claude_desktop_config.json`. Use the absolute executable path if a desktop app cannot find `biomount`.

```json
{
  "mcpServers": {
    "biomount": {"command": "biomount", "args": ["--mode", "offline", "serve"]}
  }
}
```

Ask the client to call `gene_lookup` for `HBB` and check for Entrez ID `3043`. Offline mode restricts Biomount’s network access. Your client may send tool results to its model provider. Use only approved data. To [check a report against declared rules](docs/report-compiler-v2.md), append `--workspace DIR --report-rules RULES.json` to the server arguments for a public workspace.

## Three-minute offline walkthrough

Use Python 3.9+ from the repository root. The commands below work in a POSIX shell with the standard library. You can try the entire workflow before installing FUSE. The bundled gene catalog has limited coverage. A missing record says nothing about the underlying biology.

### 1. Freeze a snapshot

~~~sh
set -eu
work=$(mktemp -d)
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$work/data" BIOMOUNT_CACHE_DIR="$work/cache"
python -m biomount freeze --genes HBB --store "$work/store" > "$work/freeze.json"
snap=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["directory"])' "$work/freeze.json")
python -m biomount verify "$snap"
cat "$snap/gene/HBB/summary.md"
~~~

The snapshot contains the records, sources and a SHA-256 manifest. Verification checks the files. Keep a trusted ID or [verify a publisher receipt](docs/verified-handoff.md) when accepting someone else's copy.

### 2. Bind a claim to a delivered field

The claim here is that the local HBB record carries the identifier `HGNC:4827`. Read that field, cite it and require its receipt.

~~~sh
python -m biomount evidence read --snapshot "$snap" --read-set "$work/reads.json" \
  gene/HBB/record.json --pointer /gene/hgnc_id
python -m biomount evidence cite --snapshot "$snap" --read-set "$work/reads.json" \
  gene/HBB/record.json --pointer /gene/hgnc_id --claim hbb-id
python -m biomount evidence verify-reads --snapshot "$snap" --read-set "$work/reads.json" \
  --require-claim hbb-id
~~~

The last command fails if the citation is absent or the field was only partially delivered. Repeat `--require-claim`, or pass `--require-claims-from dependencies.json` to check every declared and referenced claim in a Biomount workflow. This checks delivery and citation coverage. It cannot establish that a sentence is scientifically correct or that a reader understood the evidence.

### 3. Watch an update reach a figure

This example activates six changes to synthetic counts and annotations, records which calculations can be reused and exports a portable handoff. Two claims test whether the same pathway in group Alpha meets the primary threshold of q ≤ 0.01 and the exploratory threshold of q ≤ 0.05.

~~~sh
python examples/rna/release_demo.py --work "$work/demo" > "$work/events.json"
python -m biomount impact trace --bundle "$work/demo/handoff" --claim figure-2a
python -m biomount impact trace --bundle "$work/demo/handoff" --output figure-2a.svg
~~~

Open `demo/handoff/README.md` under the temporary directory. The first change alters the adjusted probability printed on the figure. The earlier raw probability can be reused. A later change removes coverage for one group and requires review. You can inspect the tables and figures without a mount. The watcher tracks **local release activations**. Remote websites are not polled by these commands.

## Reuse an offline session

For repeated calls without a mount, run `biomountd serve /path/to/new-session` in one terminal. In a second terminal, use `biomountd request /path/to/new-session resources/templates/list`. Finish with `biomountd request /path/to/new-session shutdown`. The [local daemon guide](docs/daemon.md) covers authenticated tools, scoped resources, verified Parquet ranges and the private audit log.

## Optional Linux mount

Build the [in-tree mcpfs workspace](rust/mcpfs/UPSTREAM.md) with `bash scripts/install_mcpfs.sh` using Rust, a C compiler, `readelf` and CMake if required by the host toolchain. Current sources use rustls with system certificate roots. The published 0.3.0 Linux binaries still require OpenSSL 3.

Mounting requires FUSE 3, access to `/dev/fuse` and a compatible capability handshake. Continue in the walkthrough shell after the build.

~~~sh
python -m biomount mount "$work/bio" --snapshot "$snap" --background
ls "$work/bio/resources/bio"
fusermount3 -u -- "$work/bio"
~~~

To run an MCP client without a mount, use `python -m biomount --mode offline serve --snapshot "$snap"` as the server command. Use `python -m biomount tools` to inspect the available live tools. Frozen mounts remain offline.

The [Linux mcpfs guide](docs/mcpfs-architecture.md) covers a persistent Unix tool socket, offline template lookups, per-handle read coverage, authenticated Parquet ranges and the experimental `bm exp sandbox` runner. The socket works without FUSE. Development builds can also [authenticate ranges of local binary files](docs/columnar.md#verified-byte-ranges). Read coverage alone cannot establish a citation. KVM guest isolation still needs validation on a capable host.

## Scope and privacy

- Keep sample-derived inputs and handoffs in controlled storage. A signature verifies the publisher and bytes. It supplies no access control or encryption.
- In private mode, the [optional BioMCP integration](docs/verified-handoff.md#managed-biomcp) admits only explicitly approved project identifiers. No external lookup is enabled by the walkthrough.
- [Native parity results](benchmarks/results/native-parity-linux.json) compare independent DESeq2 and edgeR fits and check weighted enrichment scores and leading-edge membership against fgsea. These checks cover the specified fixtures and methods. Review the design, biological replicates and statistical assumptions for each new project.
