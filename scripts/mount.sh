#!/usr/bin/env bash
# Mount biomount as a read-only filesystem with mcpfs (FUSE).
#
#   scripts/mount.sh [MOUNTPOINT] [--background] [--resource bio://gene/GATA1/summary.md ...]
#
# Environment (all optional):
#   MCPFS_FUSEFS             path to mcpfs-fusefs (default: third_party build or $PATH)
#   BIOMOUNT_PYTHON          python interpreter (default: python3)
#   BIOMOUNT_GENES           gene panel to project, e.g. "TP53 BRCA1 EGFR"
#   BIOMOUNT_GENES_FILE      file with one symbol per line
#   BIOMOUNT_MODE            open, private or offline
#   BIOMOUNT_DATA_DIR        versioned local datasets
#   BIOMOUNT_PROJECT         JSON project file (absolute path recommended)
#   BIOMOUNT_SNAPSHOT        frozen snapshot directory (absolute path recommended)
#   NCBI_API_KEY, BIOMOUNT_EMAIL, BIOMOUNT_CACHE_DIR, HTTPS_PROXY ...  (see README)
set -euo pipefail

ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd)
MNT="${1:-$HOME/bio}"
[[ $# -gt 0 ]] && shift
BACKGROUND=false
MODE_ARGS=()
EXTRA=()
while (( $# )); do
  case $1 in
    --background) BACKGROUND=true ;;
    --mode)
      case ${2:-} in
        open|private|offline) MODE_ARGS=(--mode "$2"); shift ;;
        *) echo "--mode requires open, private or offline" >&2; exit 2 ;;
      esac ;;
    --resource) EXTRA+=(--resource "$2"); shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done

FUSEFS="${MCPFS_FUSEFS:-}"
if [[ -z $FUSEFS ]]; then
  if [[ -x $ROOT/third_party/mcpfs/target/release/mcpfs-fusefs ]]; then
    FUSEFS=$ROOT/third_party/mcpfs/target/release/mcpfs-fusefs
  elif command -v mcpfs-fusefs >/dev/null; then
    FUSEFS=$(command -v mcpfs-fusefs)
  else
    echo "mcpfs-fusefs not found; run scripts/install_mcpfs.sh first" >&2
    exit 1
  fi
fi
PY="${BIOMOUNT_PYTHON:-python3}"
mkdir -p -- "$MNT"
if mountpoint -q -- "$MNT" 2>/dev/null; then
  echo "$MNT is already mounted (scripts/unmount.sh $MNT)" >&2
  exit 1
fi

# Fail fast with a readable error if the server cannot start.
PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}" "$PY" -c "import biomount.server" \
  || { echo "cannot import biomount with $PY" >&2; exit 1; }

if [[ -z ${BIOMOUNT_PROJECT:-} && -z ${BIOMOUNT_SNAPSHOT:-} &&
      -f ${BIOMOUNT_DATA_DIR:-$HOME/.local/share/biomount}/gene-catalog/active.json ]]; then
  export MCPFS_BIOMOUNT_GENE_CATALOG=1
fi
CMD=("$FUSEFS" mount stdio:// "$MNT" ${EXTRA[@]+"${EXTRA[@]}"} -- \
     env PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}" "$PY" -m biomount "${MODE_ARGS[@]}" serve)

echo "For hosts running updatedb, include $MNT in PRUNEPATHS in /etc/updatedb.conf." >&2
if [[ $BACKGROUND == true ]]; then
  LOG="${XDG_STATE_HOME:-$HOME/.local/state}/biomount/mount.log"
  mkdir -p "$(dirname "$LOG")"
  nohup "${CMD[@]}" >"$LOG" 2>&1 &
  for _ in $(seq 50); do
    [[ -d $MNT/resources ]] && break
    sleep 0.2
  done
  if [[ -d $MNT/resources ]]; then
    echo "mounted at $MNT (pid $!, log $LOG)"
    echo "try:  ls \"$MNT/resources/bio\""
  else
    echo "mount did not come up; see $LOG" >&2
    exit 1
  fi
else
  echo "mounting at $MNT (foreground; Ctrl-C or scripts/unmount.sh $MNT to stop)"
  exec "${CMD[@]}"
fi
