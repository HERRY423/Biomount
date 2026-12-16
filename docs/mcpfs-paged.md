# Read a pinned Parquet file through mcpfs

On Linux, expose a [Biomount v2 projection](columnar.md) as `local/records.parquet` under a mount point. Parquet clients can read ranges directly. Grant access only to users authorized to read the **entire table**. Block verification provides no row or column permissions.

## Mount and read a table

Install a compatible `mcpfs-fusefs` runtime, FUSE and `fusermount3`. Continue the [offline ClinVar example](columnar.md#query-a-clinvar-site-offline) with the same `work` directory, local release and `id` saved at trusted export. For an external projection, first verify the entire table against a trusted local release and an independent ID. Reading the ID from the incoming directory cannot detect wholesale replacement.

Run these commands in the same Bash session. This example uses one offline server. You can also mount a project, snapshot or workspace. Each view has separate permissions. Start a fresh descriptor broker for every mount.

```bash
(
set -e
table="$work/clinvar"
bm data columnar verify "$table" --expect "$id"
run=$(mktemp -d /tmp/bm-fd.XXXXXXXX)
sock="$run/panel.sock"
bm exp backing "$table" --socket "$sock" --expect "$id" --timeout 60 &
broker=$!
for _ in {1..100}; do
  if [ -S "$sock" ] && [ "$(stat -c %a "$sock")" = 600 ]; then break; fi
  kill -0 "$broker"
  sleep 0.05
done
test -S "$sock"
bm exp mount "$run/mnt" --background --backing-socket "$sock" --backing-expect "$id"
wait "$broker"
trap 'fusermount3 -u "$run/mnt"' EXIT
python - "$run/mnt/local/records.parquet" <<'PY'
import sys
import pyarrow.parquet as pq

with pq.ParquetFile(sys.argv[1], memory_map=False, pre_buffer=False) as f:
    print(f.metadata.num_rows, f.num_row_groups)
    if f.num_row_groups:
        print(f.read_row_group(0, columns=["chrom", "position"]).slice(0, 5))
PY
fusermount3 -u "$run/mnt"
trap - EXIT
rmdir "$run/mnt" "$run"
)
```

`backing` waits 30 seconds by default and accepts a timeout from 1 to 3,600 seconds. The endpoint accepts one connection and disappears after handoff. Open descriptors stay valid when a pathname changes. After a failure or a version change, remount with a fresh endpoint. The mount checks runtime version and requested capabilities and rejects incompatible mcpfs builds.

## Open several projections

Start a separate single-use broker for each projection. Repeat `--backing-add LABEL SOCKET ID` with or without a default projection. If you supply `--backing-socket` and `--backing-expect`, the default label is `records`. A mount supports up to eight projections. Use unique labels matching `[A-Za-z0-9][A-Za-z0-9_-]{0,63}`. Each socket path must differ from all other endpoints and the control credential path. A failed verification stops the entire mount. Restart brokers that have already handed off before retrying. See the [combined mount example](mcpfs-architecture.md#combine-local-files-and-managed-servers).

The label determines the filename `local/LABEL.EXTENSION`. A v2 manifest defaults to Parquet. An explicit `profile=opaque` supplies raw `application/octet-stream` bytes. Allowed extensions are `vcf.gz`, `vcf`, `bam`, `cram`, `h5ad` and `bin`. An extension alone cannot establish format validity. Authorization covers the entire file. Only the administrator can supply local descriptors. Other MCP servers cannot select a projection.

## What a read verifies

1. The administrator supplies the projection directory, an independently retained 64-digit lowercase hexadecimal ID and a new absolute socket path of at most 107 bytes. Avoid symbolic links. The current user must own the parent directory with mode `0700`. The socket uses `0600`. Both Linux peers check the effective UID through `SO_PEERCRED`. Trust extends to other processes under that UID, the host and the mount process.
2. At startup mcpfs reads `MCPFS_BACKING_SOCKET`, `MCPFS_BACKING_EXPECT` and an optional `MCPFS_BACKING_FILES` array of triples. The Python broker sends the canonical manifest without `projection_id` (up to 64 KiB) once over a local `SOCK_SEQPACKET` socket. It passes two read-only descriptors via `SCM_RIGHTS` in data and proof order. The receiver waits at most three seconds, checks manifest SHA-256, format and version fields, file types, open modes and lengths. Data paths, descriptors and contents stay outside MCP. Guests and MCP servers cannot select host paths.
3. On a cache miss, `pread` fetches complete 64 KiB blocks, with the final block read at its actual length. Leaf hashes use `SHA256(0x00 || block)`. A proof page contains at most 128 digests in 4,096 bytes. Parent hashes use `SHA256(0x01 || page)`. The reader verifies the path to the root bound by the projection ID, including reads of headers and footers. Failure of any required data or proof produces an I/O error for the whole request. No partial results are returned.
4. FUSE and virtiofs pin the open handle before dispatching reads to bounded workers. Requests above 1 MiB return a short read. The mount divides a budget of 64 verified blocks (4 MiB) evenly among projections, rounding each share down. Concurrent misses for the same block share one verification. A change in size, mtime or ctime on either descriptor invalidates the cache. Timestamps are invalidation hints. A cached slice comes from the original verified buffer, so this is not a continuous check of storage health.
5. Ordinary files use direct I/O. On Linux, successful `FS_IOC_MEASURE_VERITY` on **both** the data and proof descriptors enables the kernel page cache and read-only memory mapping. The runtime cannot turn verity on. It still verifies each cold fill against the independent projection root. Check `user.bio.io_mode` for `direct` or `fs-verity`. Kernel caching and read-ahead mean VFS requests cannot establish what a process actually consumed. No zero-copy or throughput guarantee is implied.
6. To test this on Linux x86-64, set `MCPFS_TEST_FSVERITY` to a private writable test directory on a filesystem with verity enabled and run `python tests/mcpfs_kernel.py`. The test seals only its temporary synthetic pair. Without that variable it checks direct I/O.

Block checks authenticate only the bytes read. Damage elsewhere can go undetected. Mounting skips full SHA-256 recomputation, source replay, Parquet semantic checks and publisher authentication. Use `bm data columnar verify` and review provenance for these checks. Inspect opaque formats and their origins separately. Offline mode alone provides no operating-system network isolation.

## Test without FUSE

```bash
python -m pytest -q tests/test_backing.py
base=$(mktemp -d)
python tests/mcpfs_backing_fixture.py "$base/arrow" --rows 700000
python tests/mcpfs_backing_fixture.py "$base/bytes" --synthetic
python tests/mcpfs_backing_fixture.py "$base/large" --sparse-gib 10
```

The first fixture contains synthetic records encoded as Parquet by PyArrow. The other two exercise byte reads and proofs only. Do not pass them to a Parquet decoder. The sparse file tests offsets beyond 4 GiB and multilevel proofs. Generating proofs still scans every logical byte. The fixtures lack a source registry. Use their IDs only for local tests. The Rust test `paged::tests::authenticated_boundary_reads_and_denials` covers cross-block reads, final blocks, incorrect digests, mutation and truncation.
