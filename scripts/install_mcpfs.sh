#!/usr/bin/env bash
# Build only the reviewed workspace. Do not mutate an external clone or install toolchains.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
pin=48b359f59fb58b7d679594d42dadaa205fd2e62c
[[ ${MCPFS_REF:-$pin} == "$pin" ]] || { echo "MCPFS_REF cannot override the in-tree runtime" >&2; exit 2; }
[[ $(uname -s) == Linux ]] || { echo "FUSE and virtiofs adapters require Linux" >&2; exit 1; }
for bin in cargo rustc cc readelf; do
  command -v "$bin" >/dev/null || { echo "missing dependency: $bin" >&2; exit 1; }
done
target=${CARGO_TARGET_DIR:-"$root/rust/mcpfs/target"}
# The offline license inventory also needs target-specific development dependencies.
host=$(rustc -vV | sed -n 's/^host: //p')
cargo fetch --locked --target "$host" --manifest-path "$root/rust/mcpfs/Cargo.toml"
cargo build --workspace --release --locked --manifest-path "$root/rust/mcpfs/Cargo.toml" --target-dir "$target"
for name in mcpfs mcpfs-fusefs mcpfs-virtiofs; do
  dynamic=$(LC_ALL=C readelf -d "$target/release/$name")
  if grep -Eq 'NEEDED.*\[lib(ssl|crypto)\.' <<<"$dynamic"; then
    echo "$name requires a system OpenSSL library" >&2
    exit 1
  fi
  "$target/release/$name" --capabilities-json
done
echo "Runtime binaries: $target/release"
