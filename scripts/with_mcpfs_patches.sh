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
patches=()
for name in preserve-readonly-cache initialize-first catalog-limits text-envelope; do
  patches+=("$scripts/mcpfs-patches/$name.patch")
done
added=()
state=$(mktemp -d)
cleanup() {
  local i
  for ((i=${#added[@]}-1; i>=0; i--)); do git -C "$repo" apply --reverse "${added[i]}"; done
  rm -rf -- "$state"
}
trap cleanup EXIT
# Adjacent changes can make individual reverse checks fail in a fully patched checkout.
# Test the whole series in a disposable index without touching the caller's staged files.
fully_applied() (
  export GIT_INDEX_FILE="$state/index"
  git -C "$repo" read-tree HEAD || return 1
  git -C "$repo" add -u || return 1
  for ((i=${#patches[@]}-1; i>=0; i--)); do
    git -C "$repo" apply --cached --reverse "${patches[i]}" 2>/dev/null || return 1
  done
)
if ! fully_applied; then
  for patch in "${patches[@]}"; do
    if ! git -C "$repo" apply --reverse --check "$patch" 2>/dev/null; then
      git -C "$repo" apply "$patch"
      added+=("$patch")
    fi
  done
fi
"$@"
