#!/bin/bash
# Nextflow contract exercise. Replay small, precomputed public inputs.
set -euo pipefail
repo=$(cd "$(dirname "$0")/../.." && pwd)
dist=$(command -v nextflow)
export NXF_OFFLINE=true NXF_ANSI_LOG=false NXF_DISABLE_CHECK_LATEST=true
work=$(mktemp -d)
export NXF_HOME="$work/nxf" BM_LOCK_PLAN=plan.json
unset BM_LOCK_EXPECT BM_LOCK_OUT
if [[ $# == 0 ]]; then
    sh "$repo/integrations/workflows/nf-biomount/install.sh" "$dist"
else
    [[ $# == 2 && "$2" =~ ^[a-f0-9]{64}$ && "$(sha256sum < "$1" | cut -d' ' -f1)" == "$2" ]]
    mkdir -p "$NXF_HOME/plugins"
    unzip -q "$1" -d "$NXF_HOME/plugins/nf-biomount-0.1.0"
fi
for name in sarek raredisease rnaseq differentialabundance scrnaseq external lab changed failed; do
    export BM_LOCK_ROOT="$work/$name"
    mkdir "$BM_LOCK_ROOT"
    cd "$BM_LOCK_ROOT"
    manifest="nf-core/$name"
    case "$name" in
        external) manifest=nf-core/demo-additional ;;
        lab) manifest=example-lab/study.v2 ;;
        changed|failed) manifest=nf-core/sarek ;;
    esac
    cp "$repo"/examples/planning/workflow/{plan.json,paper.md} .
    cp "$repo/tests/upstream/clinvar_20261208_papu.vcf.gz" sites.vcf.gz
    cp "$repo/tests/upstream/treatment_mCherry_hND6_.deseq2.results.tsv" staged.tsv
    cat > nextflow.config <<EOF
plugins { id 'nf-biomount@0.1.0' }
manifest {
    name = '$manifest'
    version = '1.0.0'
}
params.clinvar_vcf = 'sites.vcf.gz'
params.genome = 'GRCh38'
EOF
    cat > main.nf <<'NF'
workflow {
    assert !file('biomount.lock').exists()
    file('staged.tsv').copyTo(file('de.tsv'))
    if (params.control == 'changed') file('sites.vcf.gz').append('changed')
    if (params.control == 'failed') error 'Expected workflow failure'
}
NF
    rc=0
    nextflow run main.nf --control "$name" > output.log 2>&1 || rc=$?
    if [[ "$name" == changed || "$name" == failed ]]; then
        test "$rc" -ne 0
        test ! -e biomount.lock
        grep -Eq 'reference or plan changed|Expected workflow failure' output.log
        echo "$name · no lock, workflow exit $rc"
        continue
    fi
    if [[ $rc != 0 ]]; then cat output.log; exit "$rc"; fi
    bm lock --check >/dev/null
    bm claim --locked biomount.lock --out proof >/dev/null
    bm watch --locked biomount.lock --radar > observations.json
    bm gaps --locked biomount.lock --out gaps.json >/dev/null
    bm publish --locked biomount.lock --out crate >/dev/null
    bm publish --locked biomount.lock --verify crate >/dev/null
    python - "$manifest" <<'PY'
import json,sys
from pathlib import Path
doc = json.loads(Path("biomount.lock").read_bytes())
assert doc["sources"]["pipeline"]["workflow"] == sys.argv[1]
assert doc["bindings"]["bindings"][0]["output"] == "figure-1"
assert len(json.loads(Path("gaps.json").read_bytes())["ranking"]) == 1
print(sys.argv[1], "· workflow, observations, manuscript and receipt replayed")
PY
done
