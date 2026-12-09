#!/usr/bin/env bash
# End-to-end test through mcpfs's real VFS crate without mounting (works in containers
# and CI where /dev/fuse or fusermount3 is unavailable). Requires install_mcpfs.sh.
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd)
MCPFS="$ROOT/third_party/mcpfs"
[[ -d $MCPFS/vfs ]] || { echo "run scripts/install_mcpfs.sh first" >&2; exit 1; }
cp -n "$MCPFS/Cargo.lock" "$ROOT/tests/vfs_probe/Cargo.lock" 2>/dev/null || true
bash "$ROOT/scripts/with_mcpfs_patches.sh" cargo build --release --manifest-path "$ROOT/tests/vfs_probe/Cargo.toml"
exec "$ROOT/tests/vfs_probe/target/release/vfs_probe" "$MCPFS/target/release/mcpfs" \
  --resource bio://gene/GATA1/summary.md -- \
  env PYTHONPATH="$ROOT" "${BIOMOUNT_PYTHON:-python3}" -m biomount serve
