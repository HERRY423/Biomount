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
for name in preserve-readonly-cache initialize-first catalog-limits text-envelope request-deadlines biomount-vfs control-bridge; do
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
# Unwind in a disposable index. Adjacent changes can hide earlier patches, including
# when upgrading a checkout with a previous patch series already applied.
present=()
detect_applied() {
  local -x GIT_INDEX_FILE="$state/index"
  local i
  git -C "$repo" read-tree HEAD
  git -C "$repo" add -u
  # The series also adds files. Include only those files in the disposable
  # index so reverse checks recognize pre-applied, still untracked modules.
  local path
  for path in vfs/src/{dynamic,observed,paged}.rs ioctl/src/control.rs; do
    if [[ -f "$repo/$path" ]]; then
      git -C "$repo" add -f -- "$path"
    fi
  done
  for ((i=${#patches[@]}-1; i>=0; i--)); do
    if git -C "$repo" apply --cached --reverse "${patches[i]}" 2>/dev/null; then
      present[i]=yes
    fi
  done
}
detect_applied
for i in "${!patches[@]}"; do
  if [[ ${present[i]:-} != yes ]]; then
    git -C "$repo" apply "${patches[i]}"
    added+=("${patches[i]}")
  fi
done
"$@"
