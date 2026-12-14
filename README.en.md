# Biomount

[中文说明](README.md) · [Native RNA validation](examples/rna/validation.md) · [Publisher verification](docs/verified-handoff.md)

Biomount compares frozen biological evidence across releases. It tells you which observations changed, which declared conditions failed and where coverage is missing. From a checkout with Python 3.9 or later, run the bundled exercise offline.

~~~sh
python -m biomount watch --demo --text
~~~

After installing a wheel, use `bm watch --demo --text`. Expect three matching fields and four uncovered fields. One ClinVar review rating went from one star to two, with no change in classification. The second record falls outside this historical exercise. The exercise carries package digest pins and no publisher signature.

Run `python examples/pillars/demo.py --work review-run` from the source checkout to compare 50 public revision pairs, migrate the conditions to a three-valued graph, and build three [offline evidence views](docs/report-browser.md). Open `review-run/graph.html` for a four-claim example including a decisive branch with incomplete evidence. [Scope and validation in Chinese](docs/product-pillars.md) covers the strict compiler, local watch action and optional data adapters.

When revising a manuscript, a table may need a new value even when the inclusion criterion still holds. Run `python examples/public-drift/demo.py --decisions --work decision-study` from a checkout with a new output directory. The same historical change breaks one rule and preserves another. A missing-row control leaves both undetermined. The exercise replays the handoff in an empty local registry. [Study design and limitations (Chinese)](docs/positioning-pilot.md).

- Run `bm watch study.vcf.gz --assembly GRCh38 --stream NAME --text` against a trusted, previously installed stream. Coordinate matching needs local reference bases and a matching ClinVar index. Unresolved variants remain unassessed. Identifier hits alone are review leads.
- Use `bm claim` for typed predicates and [`bm verify report`](docs/grounded-reports.md) for fixed tables, signed replay or a read-only MCP report tool. Only individual fields can be grounded. Interpretation requires independent review.
- Use [explicit Python runtimes](docs/runtime-config.md) in notebooks and services. FUSE is optional. See the [Chinese technical review](docs/strategy-review.md) for the evidence, limitations and benchmarks.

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

The [Linux mcpfs guide](docs/mcpfs-architecture.md) covers a persistent Unix tool socket, offline template lookups, per-handle read coverage, authenticated Parquet ranges and the experimental `bm sandbox` runner. The socket works without FUSE. Read coverage alone cannot establish a citation. KVM guest isolation still needs validation on a capable host.

## Scope and privacy

- Keep sample-derived inputs and handoffs in controlled storage. A signature verifies the publisher and bytes. It supplies no access control or encryption.
- In private mode, the [optional BioMCP integration](docs/verified-handoff.md#managed-biomcp) admits only explicitly approved project identifiers. No external lookup is enabled by the walkthrough.
- [Native parity results](benchmarks/results/native-parity-linux.json) compare independent DESeq2 and edgeR fits and check weighted enrichment scores and leading-edge membership against fgsea. These checks cover the specified fixtures and methods. Review the design, biological replicates and statistical assumptions for each new project.
