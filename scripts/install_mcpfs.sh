#!/usr/bin/env bash
# Build only the reviewed workspace. Do not mutate an external clone or install toolchains.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
pin=48b359f59fb58b7d679594d42dadaa205fd2e62c
[[ ${MCPFS_REF:-$pin} == "$pin" ]] || { echo "MCPFS_REF cannot override the in-tree runtime" >&2; exit 2; }
[[ $(uname -s) == Linux ]] || { echo "FUSE and virtiofs adapters require Linux" >&2; exit 1; }
for bin in cargo rustc cc pkg-config; do
  command -v "$bin" >/dev/null || { echo "missing dependency: $bin" >&2; exit 1; }
done
pkg-config --exists openssl || { echo "install OpenSSL development headers" >&2; exit 1; }
target=${CARGO_TARGET_DIR:-"$root/rust/mcpfs/target"}
# The offline license inventory also needs target-specific development dependencies.
host=$(rustc -vV | sed -n 's/^host: //p')
cargo fetch --locked --target "$host" --manifest-path "$root/rust/mcpfs/Cargo.toml"
cargo build --workspace --release --locked --manifest-path "$root/rust/mcpfs/Cargo.toml" --target-dir "$target"
for name in mcpfs mcpfs-fusefs mcpfs-virtiofs; do
  "$target/release/$name" --capabilities-json
done
echo "Runtime binaries: $target/release"
