#!/usr/bin/env bash
# Compile clients and probes against the same pinned VFS. Preserve preexisting patches.
set -euo pipefail
scripts=$(cd -- "$(dirname -- "$0")" && pwd)
repo="$scripts/../third_party/mcpfs"
if [[ $(git -C "$repo" rev-parse HEAD) != 48b359f59fb58b7d679594d42dadaa205fd2e62c ]]; then
  exec "$@"
fi
exec 9>"$(git -C "$repo" rev-parse --absolute-git-dir)/biomount-build.lock"
flock 9
added=()
cleanup() {
  local i
  for ((i=${#added[@]}-1; i>=0; i--)); do git -C "$repo" apply --reverse "${added[i]}"; done
}
trap cleanup EXIT
if ! git -C "$repo" apply --reverse --check "$scripts/mcpfs-federation.patch" 2>/dev/null; then
  for patch in "$scripts/mcpfs-gene-catalog.patch" "$scripts/mcpfs-federation.patch"; do
    if ! git -C "$repo" apply --reverse --check "$patch" 2>/dev/null; then
      git -C "$repo" apply "$patch"
      added+=("$patch")
    fi
  done
fi
"$@"
