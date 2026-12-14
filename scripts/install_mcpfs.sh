#!/usr/bin/env bash
# Build openai/mcpfs (Linux only) into biomount/third_party/mcpfs.
#
#   scripts/install_mcpfs.sh            # clone + build the tested commit
#   MCPFS_REF=main scripts/install_mcpfs.sh
#
# Needs: git, a C compiler, pkg-config, OpenSSL headers, FUSE 3 (fusermount3).
#   Debian/Ubuntu: sudo apt install -y git build-essential pkg-config libssl-dev fuse3
#   Fedora/RHEL:   sudo dnf install -y git gcc pkgconf-pkg-config openssl-devel fuse3
# Rust is installed with rustup into ~/.cargo if cargo is missing.
set -euo pipefail

ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd)
DEST="$ROOT/third_party/mcpfs"
# Commit biomount was validated against (2026-12-01). mcpfs is a developer demo with no
# releases, so pin it; set MCPFS_REF=main to track upstream.
PIN=48b359f59fb58b7d679594d42dadaa205fd2e62c
REF="${MCPFS_REF:-$PIN}"

if [[ $(uname -s) != Linux ]]; then
  echo "mcpfs only runs on Linux (FUSE or vhost-user virtio-fs)." >&2
  echo "On macOS/Windows use a Linux VM (OrbStack, Lima, multipass, WSL2) or call tools directly:" >&2
  echo "  python3 -m biomount call gene_lookup --gene TP53" >&2
  exit 1
fi

for bin in git cc pkg-config; do
  command -v "$bin" >/dev/null || { echo "missing dependency: $bin" >&2; exit 1; }
done
pkg-config --exists openssl || { echo "missing OpenSSL development headers (libssl-dev / openssl-devel)" >&2; exit 1; }
command -v fusermount3 >/dev/null || echo "warning: fusermount3 not found; install fuse3 to mount (the VFS probe still works)" >&2

if ! command -v cargo >/dev/null; then
  echo "installing Rust toolchain with rustup ..."
  curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
  # shellcheck disable=SC1091
  source "$HOME/.cargo/env"
fi

if [[ ! -d $DEST/.git ]]; then
  mkdir -p "$(dirname "$DEST")"
  git clone https://github.com/openai/mcpfs "$DEST"
fi
git -C "$DEST" fetch --quiet origin
git -C "$DEST" checkout --quiet "$REF"

(cd "$DEST" && bash "$ROOT/scripts/with_mcpfs_patches.sh" cargo build --workspace --locked --release)

echo
echo "built: $DEST/target/release/mcpfs-fusefs  (local FUSE mounts)"
echo "       $DEST/target/release/mcpfs-virtiofs (VM backend)"
echo "       $DEST/target/release/mcpfs          (guest helper and local tool bridge)"
if [[ $(git -C "$DEST" rev-parse HEAD) == "$PIN" ]]; then
  echo "offline paths, observed reads, fd backing and sandbox: docs/mcpfs-architecture.md"
  echo "request deadlines: MCPFS_REQUEST_IDLE_MS and MCPFS_REQUEST_MAX_MS (docs/mcpfs-deadlines.md)"
else
  echo "warning: this revision is outside the pinned Biomount patch series" >&2
fi
echo "next:  scripts/mount.sh ~/bio"
