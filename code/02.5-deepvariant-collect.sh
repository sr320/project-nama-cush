#!/usr/bin/env bash
# Phase 2: bring the Tillicum DeepVariant VCFs to raven, name the sample
# column after the fish, count calls, and put the result back on gannet.
#
#   02.5-deepvariant-collect.sh <SaNama_1.0|siscowet_prepurge>
#
# Parabricks takes the sample name from the BAM read group, which here is the
# sequencing pool (shared between fish), so every VCF and gVCF is reheadered.
# The copy on gannet is replaced by the renamed files plus manifest.tsv
# (file, bytes, sha256) and stats.tsv.
set -euo pipefail

REF_NAME=${1:?reference name}
BCF=/home/shared/bcftools-1.14/bcftools
P=/home/shared/16TB_HDD_01/sr320/nama-cush
URL=https://gannet.fish.washington.edu/v1_web/project-nama-cush/variants/deepvariant/$REF_NAME
DEST=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-nama-cush/variants/deepvariant/$REF_NAME/
W=$P/phase2/deepvariant/$REF_NAME
mkdir -p "$W"
cd "$W"

printf 'sample\tecotype\treference\tpool_name\trecords\tpass\tpass_snvs\tpass_indels\tpass_het\tpass_hom_alt\n' > stats.tsv
for s in bc2041 bc2068 bc2069 bc2070 bc2071 bc2072 bc2073 bc2096; do
  case $s in bc2041|bc2068|bc2069|bc2070) eco=lean ;; *) eco=siscowet ;; esac
  echo "$s" > "$s.name"
  for kind in vcf g.vcf; do
    f=$s.$kind.gz
    if [ ! -f "$f.renamed" ]; then
      wget -nv -O "$f.in" "$URL/$f"
      gzip -t "$f.in"                       # a truncated file fails here
      "$BCF" query -l "$f.in" > "$s.pool"
      "$BCF" reheader -s "$s.name" -o "$f" "$f.in"
      tabix -f -p vcf "$f"
      rm "$f.in"
      touch "$f.renamed"
    fi
  done
  [ "$("$BCF" query -l "$s.vcf.gz")" = "$s" ]
  [ "$("$BCF" query -l "$s.g.vcf.gz")" = "$s" ]
  "$BCF" view -H "$s.vcf.gz" | awk -v s="$s" -v e="$eco" -v r="$REF_NAME" -v p="$(cat "$s.pool")" -v OFS='\t' '
    { n++
      if ($7 != "PASS") next
      pass++
      if (length($4) == 1 && $5 ~ /^[ACGT](,[ACGT])*$/) snv++; else indel++
      split($10, g, ":")
      if (g[1] == "0/1" || g[1] == "0|1" || g[1] == "1|0") het++
      else if (g[1] == "1/1" || g[1] == "1|1") hom++ }
    END { print s, e, r, p, n+0, pass+0, snv+0, indel+0, het+0, hom+0 }' >> stats.tsv
  for b in "$s.bed" "$s.time"; do wget -nv -O "$b" "$URL/$b" || rm -f "$b"; done
  rm -f "$s.name"          # $s.pool is kept so a rerun still knows the pool name
done

{ printf 'file\tbytes\tsha256\n'
  for f in *.vcf.gz *.vcf.gz.tbi *.bed stats.tsv; do
    [ -f "$f" ] && printf '%s\t%s\t%s\n' "$f" "$(stat -c %s "$f")" "$(sha256sum "$f" | cut -d' ' -f1)"
  done; } > manifest.tsv

rsync -a --exclude='*.renamed' --exclude='*.pool' ./ "$DEST"
touch all.done
echo "$(date '+%F %T') done"
