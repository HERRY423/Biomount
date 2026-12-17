#!/bin/bash
# Run from the checkout with this revision's bm, Nextflow 25.10.4, Snakemake,
# miniwdl and MultiQC available locally. Keep the work directory for inspection.
set -euo pipefail
repo=$(cd "$(dirname "$0")"/../.. && pwd)
flows="$repo/integrations/workflows"
dist=$(command -v nextflow)
export NXF_OFFLINE=true NXF_ANSI_LOG=false NXF_DISABLE_CHECK_LATEST=true
export PYTHONPATH="$repo${PYTHONPATH:+:$PYTHONPATH}"
work=$(mktemp -d)
echo "Review artifacts in $work"
cd "$work"
export NXF_HOME="$work/nextflow-home"
export BM_LOCK_OUT="$work/workflow.lock" BM_LOCK_ROOT="$repo/tests/upstream"
unset BM_LOCK_EXPECT
sh "$flows/nf-biomount/install.sh" "$dist"
# Exercise a representative manifest and real ClinVar input in a small local flow.
cat > nextflow.config <<'EOF'
plugins { id 'nf-biomount@0.1.0' }
manifest {
    name = 'nf-core/sarek'
    version = '3.5.1'
}
params.clinvar_vcf = 'clinvar_20261208_papu.vcf.gz'
EOF
python "$repo/examples/public-drift/claims.py" --work "$work/case"
baseline=("$work"/case/frozen/[0-9a-f]*)
current=("$work"/case/drift/snapshots/[0-9a-f]*)
rules="$repo/examples/pillars/rules.json"
nextflow run "$flows/main.nf" --baseline "$baseline" --current "$current" --rules "$rules" --export_crate true
receipt=(work/*/*/receipt)
test -s "$receipt/statement.json"
echo 'workflow { println "Reference check" }' > replay.nf
BM_LOCK_EXPECT=$(sha256sum "$BM_LOCK_OUT" | cut -d' ' -f1) nextflow run replay.nf
if BM_LOCK_EXPECT=$(printf '%064d' 0) nextflow run replay.nf; then
    echo 'The plugin accepted a mismatched pin' >&2
    exit 1
fi
snakemake --cores 1 -s "$flows/Snakefile" --config baseline="$baseline" current="$current" rules="$rules"
cmp "$(dirname "$receipt")/summary.json" summary.json
bm claim --baseline "$baseline" --current "$current" --rules "$rules" --verify review/proof > replay.json
cmp summary.json replay.json
python "$flows/summary_mqc.py" summary.json > claims_mqc.json
multiqc --no-version-check claims_mqc.json
grep -q 'Biomount claim review' multiqc_report.html
miniwdl check "$flows/verify.wdl"
