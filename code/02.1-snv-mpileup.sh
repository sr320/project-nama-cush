#!/usr/bin/env bash
# Joint SNV/indel calls for the eight HiFi fish with bcftools, in 2 Mb chunks.
#
#   02.1-snv-mpileup.sh <SaNama_1.0|siscowet_prepurge> <contig|all> [parallel]
#
# --ignore-RG is required: the BAM read groups carry the sequencing POOL as the
# sample name (AS-266_Goetz-Pool1 ...), and fish from both ecotypes share a
# pool. Without it bcftools merges the eight fish into four mixed "samples".
# With it, each BAM is one sample, named by its file path.
#
# These calls feed pooled allele-frequency scans. Per-fish genotypes for
# phasing come from DeepVariant (02.3-deepvariant-tillicum.sbatch).
set -euo pipefail

REF_NAME=${1:?reference name}
TARGET=${2:?contig name or all}
PAR=${3:-8}

L=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout
BCF=/home/shared/bcftools-1.14/bcftools
case $REF_NAME in
  SaNama_1.0)        REF=$L/data/GCF_016432855.1_SaNama_1.0_genomic.fa
                     BAMS="$L/analyses/05-pacbio-align/bc20*.bam" ;;
  siscowet_prepurge) REF=$L/data/genome/pb-hifiasm-siscowet-assembly.fa
                     BAMS="$L/analyses/17-pacbio-align/s-bc20*.bam" ;;
  *) echo "unknown reference $REF_NAME" >&2; exit 1 ;;
esac

W=/home/shared/16TB_HDD_01/sr320/nama-cush/phase2/snv_mpileup/$REF_NAME/$TARGET
mkdir -p "$W/chunks"
cd "$W"
ls $BAMS > bams.txt

awk -v t="$TARGET" -v OFS='\t' '(t=="all" || $1==t) {
       for (s=1; s<=$2; s+=2000000) { e=s+1999999; if (e>$2) e=$2; print $1":"s"-"e }
     }' "$REF.fai" > regions.txt

export BCF REF
call() {
  out=chunks/$(echo "$1" | tr ':' '_').vcf.gz
  [ -f "$out.ok" ] && return 0
  "$BCF" mpileup -X pacbio-ccs -q 20 -a AD,DP --ignore-RG -r "$1" -f "$REF" -b bams.txt -Ou 2>/dev/null \
    | "$BCF" call -mv -Oz -o "$out" 2>/dev/null
  touch "$out.ok"
}
export -f call
xargs -P "$PAR" -I{} bash -c 'call {}' < regions.txt

tr ':' '_' < regions.txt | sed 's|^|chunks/|; s|$|.vcf.gz|' > list.txt
"$BCF" concat -f list.txt -Oz -o calls.vcf.gz
tabix -p vcf calls.vcf.gz
rm -r chunks
touch done
