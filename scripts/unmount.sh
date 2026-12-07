#!/usr/bin/env bash
set -euo pipefail
MNT="${1:-$HOME/bio}"
exec fusermount3 -u -- "$MNT"
