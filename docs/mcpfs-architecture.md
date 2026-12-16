# Choosing a local Biomount runtime

Use [the Python daemon](daemon.md) for repeated local calls without mount privileges. An MCP client can start `bm --mode offline serve` directly over stdio. Choose the Linux runtime below for programs that need filesystem paths, read ranges or file attributes. Each service owns a separate session.

The [Rust workspace](../rust/mcpfs/UPSTREAM.md) incorporates the reviewed changes to openai/mcpfs at commit `48b359f5`. A build uses its checked-in Cargo.lock. The mount checks the executable revision, protocol and requested capabilities before creating the mountpoint. Update the helper and driver together. The Linux companion wheel is packaged separately from the platform-independent Python wheel.

## Trace a read

1. [Dynamic lookup](mcpfs-dynamic.md) resolves supported gene, ClinVar and GRCh38 names through typed URI templates. A lookup checks syntax. An open checks coverage. Use ordinary discovery to enumerate all records. Referenced inodes count against the mount's node budget until the kernel releases them. A gene may account for a directory and two files.
2. Small resources come from `resources/read`. Each open pins the bytes it received. The driver retains available provenance and MIME attributes subject to its metadata budget. The [control socket](mcpfs-control.md) and tool files on one mount share the tool session. Both support [bounded requests](mcpfs-deadlines.md). Protect the session directory and credential even on a single-user machine.
3. For [verified paging](mcpfs-paged.md), pin each projection ID independently and pass its two read-only descriptors over a dedicated private Unix socket. Reads run outside the FUSE and virtiofs dispatch loops. The runtime validates 64 KiB blocks on demand, retains up to 64 verified blocks and caps each reply at 1 MiB. A short reply may require another read. The mmap path requires fs-verity on both files. Verification of a range says nothing about unread blocks.
4. [Observation](mcpfs-observed.md) is opt-in. Inspect `.session/events.ndjson` and the point-in-time `.session/readset.json`. Each open pins a snapshot. Reopen either journal to see later events. FUSE and virtiofs request zero attribute cache time for both journals so a previous length cannot hide new bytes. Check dropped events, truncation, scope and byte coverage. A digest can expose likely identifiers through enumeration. Keep the journal private.
5. A byte range can help a reviewer locate the evidence. Only an independently reviewed draft pinned by its digest can enter compilation through the draft command. The report re-evaluates the selected fields and emits a citation ReadSet for each snapshot. An open, a complete byte read and an operator endorsement carry different meanings.

Dynamic lookup and a pinned backing can accompany an offline project, snapshot or workspace. A backing remains an independent local projection. Live release selection cannot override a frozen snapshot or workspace. Frozen views expose no tool socket. For a mixed mount, rebuild the helper and driver together. The driver must advertise `named_core` for a named mount with dynamic lookup, observation or sockets, and `multi_backing` for any pinned projection.

## Combine local files and managed servers

Start two [brokers](mcpfs-paged.md) under a fresh 0700 directory outside the mountpoint. The example uses a Parquet table and a packed VCF. Set each ID independently from a trusted source. Install the local BioMCP command and ensure `unshare -Urn true` works.

~~~sh
bm exp mount "$run/mnt" --dynamic --observe --ctl-sock "$run/ctl" \
  --govern-peers --with-biomcp \
  --backing-socket "$run/panel.sock" --backing-expect "$panel_id" \
  --backing-add calls "$run/calls.sock" "$calls_id"
~~~

The named `core/` alone supplies `bio/` and the explicit control socket. The peer lives under `wide/`. Use per-server tool paths for ioctl calls and leave `MCPFS_CTL_SOCK` unset. Read `local/records.parquet` and `local/calls.vcf.gz` with file tools. Any projection or dynamic lookup forces offline mode. Mixed dynamic or socket mounts require managed local stdio peers even with `--unsafe-unmanaged-peers`. Network namespaces do not isolate the host filesystem or same-user processes. Only run trusted peer programs.

Run `MCPFS_TEST_MIXED=1 unshare -Urnm python3 tests/mcpfs_kernel.py` with `MCPFS_FUSEFS` pointing to the new driver. The kernel test exercises colliding core and peer names, two independent brokers, credentialed calls and a corrupted temporary projection. With PyArrow and BioMCP installed, set `MCPFS_TEST_MIXED=biomcp MCPFS_TEST_PARQUET=1` to add a third server, verify offline denials and decode 10,000 synthetic positions in a real Parquet file after a separate VCF fails verification.

## Reproduce the checks

Run these commands in a Linux checkout with the build dependencies installed. The Rust probes run without mounting. The Parquet probe requires PyArrow. The sparse-file probe builds the proof over the whole logical file. Both corruption tests operate on temporary data.

~~~sh
bash scripts/install_mcpfs.sh
bin="${CARGO_TARGET_DIR:-rust/mcpfs/target}/release"
cargo test --workspace --locked --manifest-path rust/mcpfs/Cargo.toml
cargo build --locked --release --manifest-path tests/vfs_probe/Cargo.toml --examples
probes="${CARGO_TARGET_DIR:-tests/vfs_probe/target}/release/examples"
python tests/mcpfs_deadlines.py "$probes/deadlines"
python tests/mcpfs_control.py "$bin/mcpfs"
python tests/mcpfs_architecture.py "$probes/architecture"
python tests/mcpfs_architecture.py "$probes/architecture" --parquet
python tests/mcpfs_architecture.py "$probes/architecture" --sparse-gib 10
python benchmarks/mcpfs_lookup.py "$probes/catalog_startup" --genes 20000 --pairs 6
~~~

The [kernel test](../tests/mcpfs_kernel.py) requires a functioning `/dev/fuse` and fusermount3. Exit 77 means this host could not run it. [PR checks](../.github/workflows/fuse-smoke.yml) require success. The pressure test holds 5,000 directory descriptors concurrently, exercises a repeated RUN on one tool handle and compiles a report from a separate snapshot mount with a partial backing read. Set `MCPFS_TEST_KEYS` to a list of 4,097 to 30,000 distinct valid symbols, one per line, to replace the generated names. The hard descriptor limit must exceed the count by at least 64.

~~~sh
export MCPFS_FUSEFS="$(realpath "$bin/mcpfs-fusefs")"
MCPFS_TEST_PRESSURE=1 python tests/mcpfs_kernel.py
MCPFS_TEST_BUSYBOX=1 python tests/mcpfs_kernel.py
~~~

## Interpreting results

The [original measurements](../benchmarks/results/mcpfs-architecture-linux.json) retain the host's denied mount, the unbooted guest, both tool latency batches, synthetic catalog startup, a 19 MB Parquet file and a sparse 10 GiB test. A warm socket request excludes process startup. The sparse test cannot predict throughput for a large dense table.

The candidate also ran the kernel test as UID 1000 on Debian Linux 6.12.117 in a network-free QEMU guest with software emulation. It held 30,000 approved HGNC directory names simultaneously. This exercises directory bookkeeping. It does not measure gene retrieval speed or prove coverage for those names. The real snapshot test uses APP and checks two freshly evaluated ReadSets. The backing contains synthetic bytes. The fs-verity test crossed two leaves and read the final partial block.

On a second host, Linux 6.18.64, the installed Python and companion wheels ran against native FUSE in isolated namespaces. Five processes held 6,000 HGNC directories each on one mount. Every inode was distinct and all 30,000 paths matched their original handles on a second lookup before release. The [snapshot audit](../benchmarks/snapshot_eval.py) passed 18 of 18 checks and rejected an incorrect evidence digest.

### Choosing a scan size

On the same native host, 64 mounted PyArrow and DuckDB queries matched direct reads of a 100,170-row GRCh38 ClinVar chromosome 20 projection. Both layouts preserved the 308 records with missing positions. For six one-million-position windows, changing from 4,096 to 65,536 rows per group raised median distinct bytes returned by the VFS from 125,834 to 592,798 in PyArrow and from 69,182 to 464,216 in DuckDB. These counts exclude repeat reads of the same bytes. Throughput depends on the workload.

The smaller groups produced five truncated journals in 32 queries. The larger groups produced none in 32. These measurements used the original limit of 32 disjoint ranges per handle. In this two-column scan, opening a fresh PyArrow file for each batch of up to eight groups returned all rows without overflowing either layout.

Each handle now retains its first 32 disjoint ranges and can borrow from 16,384 additional slots shared by the mount. The per-handle maximum is 4,096 ranges. Reads that bridge gaps return spare slots. Released handles remain in the journal and still count against the budget. Partial reads retain byte-exact gaps inside a 64 KiB block. Check both journal exports after each workload. If a journal reports `coverage_overflow`, keep that failure and start a new observation session. Reopening a data file cannot repair a truncated session.

### Experimental sandbox remains blocked

The [sandbox](mcpfs-sandbox.md) uses a different boot procedure from the test guest. Its probe can see a Unix socket path before the backend begins listening. In six paired Linux trials with the packaged `mcpfs-virtiofs`, the ordinary probe received features every time. Delaying the backend's `listen` call by 75 ms with a system-call tracer produced six connection refusals. The probe reported `input_or_runtime_error` each time. This controlled delay cannot estimate failure frequency in deployment.

Use an explicit absolute `--backend` path. A successful probe checks only the handshake. Actual KVM boot, guest identity, isolation and returned artifacts still require independent validation. Keep sensitive workloads out of this experimental path.
