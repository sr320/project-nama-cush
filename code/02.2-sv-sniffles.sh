#!/usr/bin/env bash
# Phase 2: structural variants with Sniffles2. Per-fish .snf, then one joint
# multi-sample VCF per reference, so every fish is genotyped at every SV site.
#
#   02.2-sv-sniffles.sh <SaNama_1.0|siscowet_prepurge> [threads]
#
# Environment (raven): conda env at nama-cush/env/sv (sniffles >= 2.4, whatshap).
# Depth is 4-16x per fish, so genotypes of single fish are weak; the joint VCF
# is read as pooled lean vs siscowet support, the same way as the SNV scan.
set -euo pipefail

REF_NAME=${1:?reference name}
THREADS=${2:-4}

L=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout
P=/home/shared/16TB_HDD_01/sr320/nama-cush
export PATH=$P/env/sv/bin:$PATH
case $REF_NAME in
  SaNama_1.0)        REF=$L/data/GCF_016432855.1_SaNama_1.0_genomic.fa
                     bam() { echo "$L/analyses/05-pacbio-align/$1.bam"; } ;;
  siscowet_prepurge) REF=$L/data/genome/pb-hifiasm-siscowet-assembly.fa
                     bam() { echo "$L/analyses/17-pacbio-align/s-$1.bam"; } ;;
  *) echo "unknown reference $REF_NAME" >&2; exit 1 ;;
esac

W=$P/phase2/sv/$REF_NAME
mkdir -p "$W"
cd "$W"
sniffles --version > sniffles.version

: > snf.tsv
for s in bc2069 bc2068 bc2072 bc2070 bc2071 bc2073 bc2041 bc2096; do
  if [ ! -f "$s.done" ]; then
    echo "$(date '+%F %T') start $s"
    rm -f "$s.snf" "$s.vcf.gz" "$s.vcf.gz.tbi"
    sniffles --input "$(bam "$s")" --reference "$REF" --sample-id "$s" \
        --snf "$s.snf" --vcf "$s.vcf.gz" --threads "$THREADS" > "$s.log" 2>&1
    touch "$s.done"
  fi
  printf '%s\t%s\n' "$W/$s.snf" "$s" >> snf.tsv
done

echo "$(date '+%F %T') joint call"
rm -f joint.vcf.gz joint.vcf.gz.tbi
sniffles --input snf.tsv --reference "$REF" --vcf joint.vcf.gz --threads "$THREADS" > joint.log 2>&1
touch all.done
echo "$(date '+%F %T') done"
