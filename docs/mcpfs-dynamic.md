# Open an offline resource by identifier

Use a dynamic mount when you already know a gene symbol, ClinVar accession or short interval. At startup the mount discovers only a small set of documentation, templates and tools. The driver checks path syntax locally. A first FUSE file lookup fetches the selected file’s size and contents. For wildcards, `find` or a search index spanning all genes, use ordinary discovery and a materialized catalog.

## Try the packaged data

On Linux run `bash scripts/install_mcpfs.sh` to build the runtime in this checkout. The example requires permission to mount FUSE. Run the commands in a new Bash session so the exit trap can unmount it.

~~~bash
set -eu
mnt=$(mktemp -d)
python -m biomount --mode offline mount "$mnt" --dynamic --background
trap 'fusermount3 -u "$mnt"' EXIT
ls -A "$mnt/bio/gene"
cat "$mnt/bio/gene/TP53/record.json"
cat "$mnt/bio/region/GRCh38/chr11:5227001-5227003.fa"
ls -A "$mnt/bio/gene"
~~~

Both listings of `bio/gene` omit gene symbols. For a known symbol, `ls "$mnt/bio/gene/TP53"` lists its filenames. Find documentation, service status and data versions under `resources/bio/about/`. The `bio/` directory at the mount root holds on-demand paths separately from the static catalog.

| Path relative to the mount | Accepted names and source |
| --- | --- |
| `bio/gene/TP53/record.json` or `bio/gene/TP53/summary.md` | The symbol starts with an uppercase ASCII letter or digit. Remaining characters may also include `_@.-`. Limit 64 characters. Uses local gene records. |
| `bio/clinvar/VCV000018088` | `VCV` followed by nine digits, excluding all zeros. Omit revision suffixes. Uses the selected `clinvar-variants` index and falls back to `clinvar` only when the former is absent. The index and record must be available locally. |
| `bio/region/GRCh38/chr11:5227001-5227003.fa` | Use `chr` followed by 1–22, X, Y, M or MT. Coordinates are one-based and inclusive, up to nine digits without leading zeros. The interval cannot exceed 10,000 bp or the lower local limit. Chromosome length and local coverage also apply. |

Use `--dynamic` with an offline Biomount core. Plain mounts use the selected releases. With `--live`, mutable aliases follow local updates. With `--project` or `--snapshot`, the two gene templates are confined to declared files. With `--workspace`, they resolve only against the current snapshot. A scoped miss never tries the local catalog. The entrypoint remains listed and canonical resource URIs remain readable. Use normal discovery to enumerate a whole view. A frozen view cannot also follow live updates. Arbitrary additional core URIs are excluded. [Managed peers](mcpfs-architecture.md#combine-local-files-and-managed-servers) have separate named directories and cannot supply dynamic templates. Each optional local projection has an independent digest authorizing the whole file. It implies no membership in the project or snapshot.

## Lookup and capacity limits

- The driver uses `resources/templates/list` to select the advertised subset of four exact URI templates. It ignores unknown templates. Discovery fails on conflicting MIME types, duplicate known templates, an empty allowed set, a top-level `bio` collision, more than eight pages, more than 64 entries per page, cursors over 1,024 bytes or a delay beyond five seconds.
- FUSE fetches the dynamic file length asynchronously before reporting attributes. This prevents clients from mistaking an unread file for an empty one. Directory listings skip file contents. Invalid names and missing resources (MCP `-32002`) return `ENOENT`. Other read errors return `EIO`. Check release selection and coverage for missing data. Keep network policy unchanged.
- Static directories and dynamic identifiers share `--max-nodes`, defaulting to 262,144 nodes per mount. With all four templates enabled, fixed directories need five nodes. Each gene takes three nodes for its directory and two files. A VCV or interval takes one. Exhausting the budget returns `ENOSPC` for new identifiers and preserves existing references.
- FUSE and virtiofs release lookup references with `FORGET`. The last reference releases the whole group of directories and files. The OS may retain references after close. Rust VFS clients must pair each successful `lookup` except `.` and `..` with `forget`. A subsequent lookup of a reclaimed identifier gets a new inode.
- A separate session cache holds up to 256 items and 16 MiB for at most 30 seconds. Dynamic files use direct I/O with zero kernel entry and attribute cache timeouts. Open handles retain their bytes. On `notifications/resources/list_changed` the driver clears the content cache and rechecks templates at the next dynamic open. A withdrawn path can still pass syntax checks, but reopening it cannot fetch data. Remount to use newly advertised templates.

Run `cargo test --locked -p mcpfs-vfs dynamic::` from `rust/mcpfs` to check paging, template withdrawal, invalid inputs, directory visibility, reference reclamation and capacity without mounting. On-demand lookup limits catalog size. Measure local coverage and lookup time separately.

Each mount reserves a separate ceiling for retained MIME and provenance attributes equal to the configured catalog byte budget. An open that would exceed this limit returns `ENOSPC` without discarding the previous revision or recording a successful open. The last lookup reference to a dynamic family releases the charge on `FORGET`. A large file alone does not consume this metadata budget.
