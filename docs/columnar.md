# Verify byte ranges and query local Parquet files

## Verified byte ranges

Development builds can copy one regular file into a private v2 projection.
The opaque profile authenticates bytes without opening a biological parser.
It works in Python without FUSE, Arrow or a reference genome. Use a new
directory with the development CLI installed. This example creates a synthetic
file spanning two blocks and saves the packer's receipt outside the projection.

```sh
python -c 'from pathlib import Path; Path("sample.bin").write_bytes(bytes(range(256)) * 257)'
bm --mode offline data columnar pack sample.bin --extension bin --release run-17 --out packed > pack.json
PROJECTION_ID=$(python -c 'import json; print(json.load(open("pack.json"))["projection_id"])')
export PROJECTION_ID
bm --mode offline data columnar verify packed --expect "$PROJECTION_ID"
```

Keep the projection ID returned by the trusted packer in a separate location.
The full verification command checks the content and Merkle proofs against that ID.
Use that same pin for a range read in the same shell. When accepting a file
from someone else, obtain the pin independently of the incoming directory.

```python
import os
from biomount.columnar import open_bytes

with open_bytes("packed", expect=os.environ["PROJECTION_ID"]) as reader:
    data = reader.read_at(65532, 16)
    assert data == bytes(range(252, 256)) + bytes(range(12))
```

Each call checks the requested blocks. It cannot detect corruption in untouched blocks.
Use `biomountd` with the same projection and pin or the [Linux descriptor broker](mcpfs-paged.md)
for other consumers. Pack a single file at a time. Supported labels are `vcf`,
`vcf.gz`, `bam`, `cram`, `h5ad` and `bin`. Use separate projections for indexes.
File labels and assembly names are provided by the operator. They carry no
scientific validation. The opaque profile has no row count, coordinate query
or directory traversal. Treat payloads, release labels and proofs as private.

## Export a local release to Parquet

`bm data columnar` reads the selected release’s local SQLite index and writes Parquet in batches. It leaves the active release and upstream data untouched. SQLite imports, lookups, snapshots and [ClinVar comparisons](clinvar-delta.md) still require only the Python standard library.

## Query a ClinVar site offline

Run this in a virtual environment at the repository root. Installing the optional dependencies may require network access. The remaining commands use only archived public data included in the checkout.

```bash
python -m pip install '.[columnar]'
work=$(mktemp -d)
python examples/public-drift/demo.py --work "$work/case"
export BIOMOUNT_DATA_DIR="$work/case/recipient/data"
bm data columnar export --dataset clinvar-variants --release private-slice \
  --assembly GRCh38 --out "$work/clinvar" > "$work/export.json"
id=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["projection_id"])' "$work/export.json")
bm data columnar verify "$work/clinvar" --expect "$id"
bm data columnar query "$work/clinvar" --pinned --expect "$id" \
  --chrom 7 --start 140781691 --end 140781691 --limit 10
```

Expect one result, `VCV000598618.1`, with one review star. The example uses a mock private slice of two historical sites. For a real project, select its own data directory, release label and independently retained projection ID. In a checkout you can substitute `python -m biomount columnar` for `bm data columnar`.

## Choose a verification scope

| Command | Checks | When to use it |
| --- | --- | --- |
| `verify` | Recomputes SHA-256 for the original file, SQLite index and entire Parquet file. Checks all proofs, replays source rows and checks row group ranges. | First receipt or periodic full review |
| `query` | Checks the specified registered release, all file digests and v2 proofs. Skips row replay. | Confirm that the local release still matches the export |
| `query --pinned --expect ID` | Checks the v2 manifest, file sizes, authenticated footer and blocks read. | Point or small batch queries after independent verification and retention of the ID |

Both queries check the directory inventory, projection ID, column types and row count. `--expect` alone preserves the default full-file checks. Existing v1 files support `query` and `verify`. Export them again from the local release to enable block checks.

Keep the ID separately after a trusted export or full review. For an external projection, run `verify` against the trusted local release with an independently obtained ID. Reading the ID from the same directory cannot detect a replacement of the entire directory. Pinned queries skip the current registry and can miss damage in unread blocks. The result reports `verification.scope` as `pinned_blocks` and `source_rechecked` as `false`. A local digest cannot establish publisher identity or clinical suitability.

Repeated queries in one process can reuse the verified footer, row group ranges, file descriptors and in-memory database. Continue in the same shell as the ClinVar example.

```bash
python - "$work/clinvar" "$id" <<'PYTHON'
import sys
from biomount.columnar import open_pinned

with open_pinned(sys.argv[1], expect=sys.argv[2]) as query:
    for pos in (140781691, 140781692):
        hit = query("7", pos, pos, limit=10)
        print(pos, len(hit["records"]), hit["verification"])
PYTHON
```

Use the handle sequentially inside the context manager. Data and proof blocks are cached for one call only. The first result includes the cost of reading the footer. Later calls reuse authenticated metadata. If the directory is replaced, the open handle still refers to the original files. Reopen it to select the files currently in that directory.

## Query a gnomAD slice

This example assumes a GRCh38 gnomAD r4 exome slice imported through `biomount data slice gnomad` with release label `panel`. Set `BIOMOUNT_DATA_DIR` to that project’s registry and choose a new output directory outside it.

```bash
bm data columnar export --dataset gnomad-sites:gnomad_r4:exome \
  --assembly GRCh38 --release panel --out ./exomes
bm data columnar verify ./exomes
bm data columnar query ./exomes --chrom 11 --start 5227001 --end 5227003
```

- Queries match the representative start position in a **one-based inclusive interval**. ClinVar uses `PositionVCF`. gnomAD uses the local allele representation. For SPDI, add one to the interbase start. A left-shifted indel may start at a different position from the original VCF row. An overlapping record that starts outside the interval is excluded.
- ClinVar retains the aggregate for each VariationID on the selected assembly. Records without positions stay in the file but cannot match coordinates. Consult the source registry for original duplicate rows and membership.
- gnomAD stores one row per representative allele with the reported AC, AN, AF and filters for the selected stratum. `joint_ac` and `joint_an` come from additional joint fields. Missing values stay empty. Neither a missing slice nor an empty query establishes that an allele is absent from a population.
- Results default to 100 rows. Set `--limit` from 1 to 1,000. If `truncated` is true, narrow the window. Arrow skips disjoint row groups using statistics and reads conservatively when statistics are absent. DuckDB filters, sorts and limits results in memory. Queries accept no custom SQL.

## How block checks work

A v2 Parquet export contains `records.parquet`, `records.merkle` and `manifest.json`. The projection ID binds the assembly, release, source and index digests, row count, Parquet byte length, full SHA-256 and Merkle root in the manifest. One pass over Parquet computes both the file digest and the tree.

- Each 64 KiB block has leaf digest `SHA256(0x00 || block)`. The final block uses its actual length. The proof file stores 32-byte digests by level, up to 128 per page. Parent digests use `SHA256(0x01 || page)`. The last page has no padding. Table length determines the level offsets and total proof length.
- The reader verifies each required proof page from the trusted root down, then the data block. Arrow receives verified bytes only. DuckDB receives Arrow batches with external access disabled. Timestamps and lengths alone cannot establish content integrity.
- Read volume depends on footer size, matching row groups and proof paths. A broad interval, scattered sites, overlapping group ranges or missing statistics may require reading most of the table. A small table may fit in one block. Selecting ranges scans row group metadata in the footer.
- `data_bytes_read` and `proof_bytes_read` measure bytes delivered to the reader. Counts may include repeated reads, exclude the JSON manifest and differ from physical disk traffic. `groups_read` counts selected row groups. Source files, exports and results can reveal research interests. Follow the source permissions and redistribution terms.

## Measure performance offline

Run this from the repository root. The script creates a synthetic TSV, a SQLite index and a Parquet projection in a temporary directory, runs full verification and compares the three query paths at each site.

```bash
python -m benchmarks.columnar --rows 350000 --queries 11
```

One run on a shared Linux host used Python 3.12.14, PyArrow 26.0.1 and DuckDB 1.5.6. The 350,000 synthetic rows produced 86 row groups, 9,335,852 bytes of Parquet and 4,640 bytes of proofs. TSV and SQLite together used 89,199,819 bytes. Each of 11 distinct point queries selected a single row group. The median pinned read was 296,524 bytes including proofs.

After warm-up, median latency was 293.07 ms for default queries, 61.49 ms for pinned queries reopening the projection and 17.38 ms for a reused handle. A pinned query in a new Python process took about 1.32 seconds. A full `verify` took about 3.90 seconds. The OS page cache stayed warm and the host had shared load. This sample cannot establish latency on a 10 GB file.


The writer converts 4,096 Python rows at a time to typed Arrow buffers and
combines them into 65,536-row Parquet groups. Only the tail may be smaller.
Scanning keeps its small batch size. Existing Merkle descriptors remain
valid for their original files. Re-exporting creates a new file and digest.
