#!/usr/bin/env bash
# A two-minute tour of the mounted filesystem. Run after scripts/mount.sh ~/bio --background
set -euo pipefail
BIO="${BIO:-$HOME/bio}"
R="$(cd -- "$(dirname -- "$0")/.." && pwd)/scripts/bioretry"
step() { printf '\n\033[1m$ %s\033[0m\n' "$*"; }

step "ls $BIO/tools";                         ls "$BIO/tools"
step "$BIO/search constraint";                "$BIO/search" constraint
step "head -20 $BIO/skills/variant-annotation/SKILL.md"; head -20 "$BIO/skills/variant-annotation/SKILL.md"
step "gene_lookup --gene EGFR | jq MANE";     "$R" "$BIO/tools/gene_lookup" --gene EGFR | jq '.mane'
step "variant_annotate (BRAF V600E, KRAS G12C) --format tsv | cut"
"$R" "$BIO/tools/variant_annotate" --variant '7-140753336-A-T,12-25245350-C-A' --format tsv | cut -f1,6,11,12,16
step "gnomad_variant --variant 17-7674220-C-T"; "$R" "$BIO/tools/gnomad_variant" --variant 17-7674220-C-T | jq '{variant, exome: .exome.af, genome: .genome.af}'
step "clinvar_search NM_000546.6:c.743G>A";   "$R" "$BIO/tools/clinvar_search" --query 'NM_000546.6:c.743G>A' --format tsv | cut -f1,5,6,7
step "structure_search --protein EGFR --max 3"; "$R" "$BIO/tools/structure_search" --protein EGFR --max 3 --format tsv | cut -f1-4
step "protein_sequence --protein P69905";     "$R" "$BIO/tools/protein_sequence" --protein P69905
step "cat resources/bio/gene/TP53/summary.md"; "$R" cat "$BIO/resources/bio/gene/TP53/summary.md" | head -25
step "getfattr -d -m user.mcp $BIO/tools/gene_lookup  (xattrs: original tool name, schemas)"
getfattr -d -m user.mcp "$BIO/tools/gene_lookup" 2>/dev/null | head -5 || echo "(install attr for getfattr)"
