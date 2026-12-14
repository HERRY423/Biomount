"""Create an isolated local byte-read fixture. No reference data or registry."""

import argparse
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from biomount import columnar, columnar_blocks
from biomount.execution import digest
from biomount.projects import json_bytes


def build(root, *, rows=800000, synthetic=False, sparse_gib=None):
    root.mkdir(mode=0o700)
    data = root / "records.parquet"
    proof = root / "records.merkle"
    if sparse_gib is not None:
        # Include a non-zero marker above 4 GiB without allocating a dense file.
        if sparse_gib not in (1, 10):
            raise ValueError("use 1 or 10 GiB")
        with data.open("xb") as out:
            for n in range(sparse_gib):
                out.seek(n << 30)
                out.write(bytes([n + 1]))
            out.seek((sparse_gib << 30) - 1)
            out.write(b"Z")
        table = {"rows": 0, **columnar_blocks.build(data, proof)}
        label = "synthetic-sparse"
    elif synthetic:
        # Protocol exerciser only. These bytes are NOT a Parquet document.
        with data.open("xb") as out:
            for n in range(257):
                out.write(bytes([n % 251]) * columnar_blocks.BLOCK)
            out.write(b"x" * 37)
        table = {"rows": 0, **columnar_blocks.build(data, proof)}
        label = "synthetic-bytes"
    else:
        # Genuine Parquet layout, generated values and no installed release.
        inputs = ({"chrom": "1", "position": n, "variation_id": n,
                   "vrs_id": "ga4gh:VA." + sha256(str(n).encode()).hexdigest()[:32]}
                  for n in range(1, rows + 1))
        table = columnar._write(data, inputs, columnar._schema(columnar.CLINVAR), proof=proof)
        label = "synthetic-parquet"
    meta = {"format": columnar.FORMAT, "assembly": "GRCh38", "dataset": columnar.CLINVAR,
            "source": {"release": label}, "table": table}
    meta["projection_id"] = digest(meta)
    (root / "manifest.json").write_bytes(json_bytes(meta))
    return meta["projection_id"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--rows", type=int, default=800000)
    kind = parser.add_mutually_exclusive_group()
    kind.add_argument("--synthetic", action="store_true", help="non-Parquet byte pattern, needs no optional packages")
    kind.add_argument("--sparse-gib", type=int, choices=(1, 10), help="non-Parquet sparse file, hashed in full")
    args = parser.parse_args()
    print(build(args.directory, rows=args.rows, synthetic=args.synthetic, sparse_gib=args.sparse_gib))
