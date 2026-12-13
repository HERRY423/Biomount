# Biomount

[中文说明](README.md) · [Native RNA validation](examples/rna/validation.md) · [Publisher verification](docs/verified-handoff.md)

The [infrastructure guide in Chinese](docs/round4-infrastructure.md) covers weekly deltas, release signatures, the Rust claim engine, columnar queries and distribution checks.

Biomount records which evidence reached a researcher, which conclusions cite it and what to revisit after a database release. It runs as a Python CLI or an MCP server. On Linux, [mcpfs](https://github.com/openai/mcpfs) exposes the same evidence as files and tools as commands.

The short commands are `bm watch`, `bm claim`, `bm verify` and `bm serve`. Run `python examples/public-drift/claims.py --work ./claim-replay` in a fresh directory under the checkout to compare 50 archived pairs offline. See `claim-replay/evaluation/review.tsv` for the premises that failed. The [claim evaluator](docs/claims.md) checks declared conditions on frozen fields. A failed condition requires research review and does not constitute a clinical reclassification.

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

## Optional Linux mount

Build the pinned mcpfs revision with `bash scripts/install_mcpfs.sh` on a host with Rust, a C compiler, OpenSSL headers, pkg-config and FUSE 3. This build downloads dependencies. From the same shell as the walkthrough, run the following after the build.

~~~sh
python -m biomount mount "$work/bio" --snapshot "$snap" --background
ls "$work/bio/resources/bio"
fusermount3 -u -- "$work/bio"
~~~

To run an MCP client without a mount, use `python -m biomount --mode offline serve --snapshot "$snap"` as the server command. Use `python -m biomount tools` to inspect the available live tools. Frozen mounts remain offline.

## Scope and privacy

- Keep sample-derived inputs and handoffs in controlled storage. A signature verifies the publisher and bytes. It supplies no access control or encryption.
- In private mode, the [optional BioMCP integration](docs/verified-handoff.md#managed-biomcp) admits only explicitly approved project identifiers. No external lookup is enabled by the walkthrough.
- [Native parity results](benchmarks/results/native-parity-linux.json) compare independent DESeq2 and edgeR fits and check weighted enrichment scores and leading-edge membership against fgsea. These checks cover the specified fixtures and methods. Review the design, biological replicates and statistical assumptions for each new project.
