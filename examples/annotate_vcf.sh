#!/usr/bin/env bash
# Annotate a (small, normalised, GRCh38) VCF with Ensembl VEP through the mount.
#
#   examples/annotate_vcf.sh examples/example.vcf > annotated.tsv
#   examples/annotate_vcf.sh examples/example.vcf --with_provenance > annotated.jsonl
#
# Batches 200 variants per VEP call (REST limit). Upstream calls that exceed mcpfs's
# 5 s window become PENDING and are retried by bioretry.
set -euo pipefail
HERE=$(cd -- "$(dirname -- "$0")" && pwd)
BIO="${BIO:-$HOME/bio}"
RETRY="$HERE/../scripts/bioretry"
VCF="${1:?usage: annotate_vcf.sh FILE.vcf[.gz] [--with_provenance]}"
output_args=(--format tsv)
if [[ ${2:-} == --with_provenance && $# -eq 2 ]]; then
  output_args+=(--with_provenance)
elif (( $# != 1 )); then
  echo 'usage: annotate_vcf.sh FILE.vcf[.gz] [--with_provenance]' >&2
  exit 2
fi

reader=cat; [[ $VCF == *.gz ]] && reader="gzip -dc"
# chrom-pos-ref-alt, splitting multi-allelic ALT; strip "chr".
mapfile -t VARIANTS < <($reader "$VCF" | awk -F'\t' '!/^#/ {
  sub(/^chr/, "", $1); n = split($5, alts, ",");
  for (i = 1; i <= n; i++) if (alts[i] != "*") print $1 "-" $2 "-" $4 "-" alts[i] }')
echo "annotating ${#VARIANTS[@]} variants with $BIO" >&2

header_done=false
for (( i = 0; i < ${#VARIANTS[@]}; i += 200 )); do
  batch=$(IFS=,; echo "${VARIANTS[*]:i:200}")
  out=$("$RETRY" "$BIO/tools/variant_annotate" --variant "$batch" "${output_args[@]}")
  if [[ ${2:-} == --with_provenance || $header_done == false ]]; then
    printf '%s\n' "$out"
    header_done=true
  else
    tail -n +2 <<<"$out"
  fi
done
