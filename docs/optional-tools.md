# Optional tools and existing workflows

[Start with a review](quickstart.md) · [Command migration](maintenance.md#command-migration)

Use these integrations when a project already needs them. You can [compare conditions and replay a report](quickstart.md#test-two-conditions-on-the-same-record) without any of them. The examples below retain the long commands for compatibility with existing scripts.

| When you need to | Where to start |
| --- | --- |
| Inspect evidence in a shell or VM | [Mount a snapshot](#optional-linux-mount) or [inspect the experimental KVM runner](mcpfs-sandbox.md) |
| Reuse a local process | [Run the daemon](#reuse-an-offline-session) |
| Check what reached a file handle | [Inspect observed byte ranges](mcpfs-observed.md) |
| Review a step in an RNA analysis | [Trace the changed input to a figure](#trace-a-synthetic-rna-update-to-a-figure) |
| Evaluate a third-party MCP connection | [Configure a managed BioMCP peer](verified-handoff.md#managed-biomcp) |

Choose the statistical tools and workflow engine appropriate for your study. Biomount can follow the dependencies you record and show which outputs depend on changed evidence. The experimental commands under `bm exp` have no compatibility guarantee.

## Follow a field from a snapshot to a citation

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

The snapshot contains the records, sources and a SHA-256 manifest. Verification checks the files. Keep a trusted ID or [verify a publisher receipt](verified-handoff.md) when accepting someone else's copy.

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

The last command fails if the citation is absent or the field was only partially delivered. Repeat `--require-claim`, or pass `--require-claims-from dependencies.json` to check every declared and referenced claim in a Biomount workflow. A receipt records delivery of a field. Review the author's interpretation separately.

## Trace a synthetic RNA update to a figure

Continue in the [snapshot exercise](#1-freeze-a-snapshot) shell. This example activates six changes to synthetic counts and annotations, records which calculations can be reused and exports a portable handoff. Two claims test whether the same pathway in group Alpha meets the primary threshold of q ≤ 0.01 and the exploratory threshold of q ≤ 0.05.

~~~sh
python examples/rna/release_demo.py --work "$work/demo" > "$work/events.json"
python -m biomount impact trace --bundle "$work/demo/handoff" --claim figure-2a
python -m biomount impact trace --bundle "$work/demo/handoff" --output figure-2a.svg
~~~

Open `demo/handoff/README.md` under the temporary directory. The first change alters the adjusted probability printed on the figure. The earlier raw probability can be reused. A later change removes coverage for one group and requires review. You can inspect the tables and figures without a mount. The watcher tracks **local release activations**.

## Reuse an offline session

For repeated calls without a mount, run `biomountd serve /path/to/new-session` in one terminal. In a second terminal, use `biomountd request /path/to/new-session resources/templates/list`. Finish with `biomountd request /path/to/new-session shutdown`. The [local daemon guide](daemon.md) covers authenticated tools, scoped resources, verified Parquet ranges and the private audit log.

## Optional Linux mount

Build the [in-tree mcpfs workspace](../rust/mcpfs/UPSTREAM.md) with `bash scripts/install_mcpfs.sh` using Rust, a C compiler, `readelf` and CMake if required by the host toolchain. Current sources use rustls with system certificate roots. The published 0.3.0 Linux binaries still require OpenSSL 3.

Mounting requires FUSE 3, access to `/dev/fuse` and a compatible capability handshake. Use the shell from [the snapshot exercise](#1-freeze-a-snapshot) after building.

~~~sh
python -m biomount mount "$work/bio" --snapshot "$snap" --background
ls "$work/bio/resources/bio"
fusermount3 -u -- "$work/bio"
~~~

To run an MCP client without a mount, use `python -m biomount --mode offline serve --snapshot "$snap"` as the server command. Use `python -m biomount tools` to inspect the available live tools. Frozen mounts remain offline.

The [Linux mcpfs guide](mcpfs-architecture.md) covers a persistent Unix tool socket, offline template lookups, per-handle read coverage, authenticated Parquet ranges and the experimental `bm exp sandbox` runner. The socket works without FUSE. Development builds can also [authenticate ranges of local binary files](columnar.md#verified-byte-ranges). Read coverage alone cannot establish a citation. KVM guest isolation still needs validation on a capable host.

## Scope and privacy

- Keep sample-derived inputs and handoffs in controlled storage. A signature verifies the publisher and bytes. It supplies no access control or encryption.
- In private mode, the [optional BioMCP integration](verified-handoff.md#managed-biomcp) admits only explicitly approved project identifiers. No external lookup is enabled by the walkthrough.
- [Native parity results](../benchmarks/results/native-parity-linux.json) compare independent DESeq2 and edgeR fits and check weighted enrichment scores and leading-edge membership against fgsea. These checks cover the specified fixtures and methods. Review the design, biological replicates and statistical assumptions for each new project.
