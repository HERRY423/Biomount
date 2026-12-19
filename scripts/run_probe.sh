#!/usr/bin/env bash
# Exercise the same workspace used for kernel mounts.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
target=${CARGO_TARGET_DIR:-"$root/rust/mcpfs/target"}
cargo build --locked --release --manifest-path "$root/tests/vfs_probe/Cargo.toml" --target-dir "$target"
exec "$target/release/vfs_probe" "$target/release/mcpfs" \
  --resource bio://gene/GATA1/summary.md -- \
  env PYTHONPATH="$root" "${BIOMOUNT_PYTHON:-python3}" -m biomount serve --classic
