#!/usr/bin/env bash
# Mount from a checkout with the same CLI as the installed package.
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd)
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"
exec "${BIOMOUNT_PYTHON:-python3}" -m biomount mount "$@"
