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

# Check the pipeline itself before annotating. A failed process substitution
# would otherwise look exactly like an empty list to mapfile.
reader=(cat)
if [[ $VCF == *.gz ]]; then reader=(gzip -dc); fi
umask 077
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
"${reader[@]}" -- "$VCF" | awk -F'\t' '
  function fail(reason) {
    print "Invalid VCF at line " NR ": " reason > "/dev/stderr"
    failed=1
    exit 2
  }
  { sub(/\r$/, "") }
  /^##/ && !header { next }
  /^#CHROM\t/ {
    if (header || NF<8 || $2!="POS" || $3!="ID" || $4!="REF" || $5!="ALT" ||
        $6!="QUAL" || $7!="FILTER" || $8!="INFO" || (NF>8 && $9!="FORMAT")) fail("invalid column header")
    for (i=10; i<=NF; i++) if ($i=="") fail("missing sample name")
    header=NF
    next
  }
  {
    if (!header || NF!=header || $1~/^#|[[:space:]]/ || $2!~/^[1-9][0-9]*$/ || $4!~/^[ACGTNacgtn]+$/)
      fail("missing header, malformed record or unsupported reference allele")
    for (i=1; i<=NF; i++) if ($i=="") fail("empty field")
    sub(/^chr/, "", $1)
    if ($1=="") fail("missing chromosome")
    n=split($5, alts, ",")
    if (!n) fail("missing ALT")
    for (i=1; i<=n; i++) {
      if (alts[i]=="*" || alts[i]==".") { skipped++; continue }
      if (alts[i]!~/^[ACGTNacgtn]+$/) fail("unsupported ALT")
      print $1 "-" $2 "-" toupper($4) "-" toupper(alts[i])
    }
  }
  END {
    if (!failed && !header) fail("missing column header")
    if (skipped) print "skipped " skipped " placeholder alleles" > "/dev/stderr"
  }' > "$work/variants"
mapfile -t VARIANTS < "$work/variants"
echo "annotating ${#VARIANTS[@]} variants with $BIO" >&2

# Commit stdout only after all batches succeed, including decompression above.
for (( i = 0; i < ${#VARIANTS[@]}; i += 200 )); do
  batch=$(IFS=,; echo "${VARIANTS[*]:i:200}")
  out=$("$RETRY" "$BIO/tools/variant_annotate" --variant "$batch" "${output_args[@]}" </dev/null)
  if [[ -z $out ]]; then echo "empty annotation response" >&2; exit 1; fi
  if [[ ${2:-} == --with_provenance || $i == 0 ]]; then
    printf '%s\n' "$out"
  else
    tail -n +2 <<<"$out"
  fi
done > "$work/output"
cat "$work/output"
