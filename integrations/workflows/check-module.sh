#!/bin/bash
# Run nf-test on the module in isolation. Use the archived public case, without downloads.
set -euo pipefail
repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
echo "Review nf-test results in $work"
export BIOMOUNT_MODE=offline NXF_OFFLINE=true NXF_ANSI_LOG=false NXF_DISABLE_CHECK_LATEST=true
export NXF_HOME="$work/nextflow-home" PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
cd "$work"
python "$repo/examples/public-drift/claims.py" --work "$work/case"
before=("$work"/case/frozen/[0-9a-f]*)
after=("$work"/case/drift/snapshots/[0-9a-f]*)
export BM_TEST_BEFORE="$before" BM_TEST_AFTER="$after"
export BM_TEST_RULES="$repo/examples/pillars/rules.json"
export BM_TEST_CHANGED="$work/changed"
cp -R "$after" "$BM_TEST_CHANGED"
printf '\n' >> "$BM_TEST_CHANGED/evidence.json"
cp -R "$repo/integrations/workflows/modules/biomount/verify" module
nf-test test module/tests/main.nf.test --ci
