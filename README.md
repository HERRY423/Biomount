# Biomount
<!-- mcp-name: io.github.HERRY423/biomount -->

Find which evidence changed between releases, trace the affected claims and review the original records offline.

Run the demo with [uv](https://docs.astral.sh/uv/) and the [0.3.0 release](https://github.com/HERRY423/Biomount/releases/tag/v0.3.0).

```sh
uvx --from https://github.com/HERRY423/Biomount/releases/download/v0.3.0/biomount-0.3.0-py3-none-any.whl biomount watch --demo
```

The first run downloads the wheel. The demo uses bundled data. From a source checkout with Python 3.9+, run `python -m biomount watch --demo --text` offline.

![Offline HTML review of a historical ClinVar change showing three matches and four coverage gaps](https://raw.githubusercontent.com/HERRY423/Biomount/main/docs/watch-demo.png)

[中文手册](docs/zh/manual.md) · [Offline verification](docs/verified-handoff.md) · [Python API](docs/runtime-config.md) · [Release checks](docs/distribution.md)

## Review a change in 30 seconds

Use a source checkout or install the downloaded wheel with `python -m pip install --no-index ./biomount-0.3.0-py3-none-any.whl`.

```sh
python -m biomount watch --demo --out review
python -m biomount report build review --out review.html
```

Open `review.html` locally. ClinVar review status changed from one star to two while the classification stayed the same. Four fields lack coverage. This unsigned historical sample demonstrates the workflow. It cannot establish current clinical significance. Set `BIOMOUNT_LANG=zh` for Chinese audit, comparison and workspace text.

## Check your own research

Use `bm watch`, `bm claim`, `bm report`, `bm serve` and `bm data`. The [command migration guide](docs/maintenance.md#command-migration) lists experimental tools and changes since the development builds.

- Compare a VCF with an installed, trusted feed using `bm watch study.vcf.gz --assembly GRCh38 --stream NAME --text`. Local normalization needs a matching reference and ClinVar index. Identifier hits are leads for review.
- Evaluate declared conditions with `bm claim`. [Build and replay a report](docs/grounded-reports.md) or [inspect proofs offline](docs/report-browser.md). The compiler checks specific fields. Interpretation requires independent review.
- Run `python examples/public-drift/demo.py --decisions --work decision-study` to see why a changed field affects one decision and leaves another intact. Missing evidence leaves both undecided.
- Start a read-only MCP server over stdio with `biomount --mode offline serve --snapshot DIRECTORY`. The standard installation has no external runtime dependencies. FUSE is optional.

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

The bundled demonstration uses synthetic counts and annotations in a separate directory. It activates six changes, records which calculations can be reused and exports a portable handoff.

~~~sh
python examples/rna/release_demo.py --work "$work/demo" > "$work/events.json"
python -m biomount impact trace --bundle "$work/demo/handoff" --claim figure-2a
python -m biomount impact trace --bundle "$work/demo/handoff" --output figure-2a.svg
~~~

Open `demo/handoff/README.md` under the temporary directory. The first change alters the adjusted probability printed on the figure. The earlier raw probability can be reused. A later change removes coverage for one group and requires review. You can inspect the tables and figures without a mount. The watcher tracks **local release activations**. Remote websites are not polled by these commands.

## Reuse an offline session

For repeated calls without a mount, run `biomountd serve /path/to/new-session` in one terminal. In a second terminal, use `biomountd request /path/to/new-session resources/templates/list`. Finish with `biomountd request /path/to/new-session shutdown`. The [local daemon guide](docs/daemon.md) covers authenticated tools, scoped resources, verified Parquet ranges and the private audit log.

## Optional Linux mount

Build the [in-tree mcpfs workspace](rust/mcpfs/UPSTREAM.md) with `bash scripts/install_mcpfs.sh` on a host with Rust, a C compiler, OpenSSL headers, pkg-config and FUSE 3. Cargo uses the checked-in lockfile. The mount requires a compatible capability handshake. From the same shell as the walkthrough, run the following after the build.

~~~sh
python -m biomount mount "$work/bio" --snapshot "$snap" --background
ls "$work/bio/resources/bio"
fusermount3 -u -- "$work/bio"
~~~

To run an MCP client without a mount, use `python -m biomount --mode offline serve --snapshot "$snap"` as the server command. Use `python -m biomount tools` to inspect the available live tools. Frozen mounts remain offline.

The [Linux mcpfs guide](docs/mcpfs-architecture.md) covers a persistent Unix tool socket, offline template lookups, per-handle read coverage, authenticated Parquet ranges and the experimental `bm exp sandbox` runner. The socket works without FUSE. Read coverage alone cannot establish a citation. KVM guest isolation still needs validation on a capable host.

## Scope and privacy

- Keep sample-derived inputs and handoffs in controlled storage. A signature verifies the publisher and bytes. It supplies no access control or encryption.
- In private mode, the [optional BioMCP integration](docs/verified-handoff.md#managed-biomcp) admits only explicitly approved project identifiers. No external lookup is enabled by the walkthrough.
- [Native parity results](benchmarks/results/native-parity-linux.json) compare independent DESeq2 and edgeR fits and check weighted enrichment scores and leading-edge membership against fgsea. These checks cover the specified fixtures and methods. Review the design, biological replicates and statistical assumptions for each new project.
