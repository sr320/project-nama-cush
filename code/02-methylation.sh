#!/usr/bin/env bash
# Phase 2: genome-wide CpG methylation for the eight HiFi fish, recomputed
# from the MM/ML tags in the aligned BAMs, on one of the two primary references.
#
#   02-methylation.sh <SaNama_1.0|siscowet_prepurge> [threads]
#
# Runs on raven. One fish at a time; a finished fish leaves <sample>.done and
# is skipped on a rerun. Output per fish:
#   <sample>.cpg.bed.gz (+ .tbi)  bedMethyl, 5mC rows only, strands combined
#   <sample>.log                  modkit log (includes the pass threshold used)
#   <sample>.stats.tsv            CpGs covered, CpGs at >=5 reads, mean % methylated
set -euo pipefail

REF_NAME=${1:?reference name}
THREADS=${2:-8}

L=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout
W=/home/shared/16TB_HDD_01/sr320/nama-cush/phase2/methylation/$REF_NAME
MODKIT=/home/shared/dist_modkit_v0.5.1_8fa79e3/modkit   # 0.6.4 rejects these reads

case $REF_NAME in
  SaNama_1.0)
    REF=$L/data/GCF_016432855.1_SaNama_1.0_genomic.fa
    bam() { echo "$L/analyses/05-pacbio-align/$1.bam"; } ;;
  siscowet_prepurge)
    REF=$L/data/genome/pb-hifiasm-siscowet-assembly.fa
    bam() { echo "$L/analyses/17-pacbio-align/s-$1.bam"; } ;;
  *) echo "unknown reference $REF_NAME" >&2; exit 1 ;;
esac

mkdir -p "$W"
cd "$W"

# smallest fish first, so problems show up early
for s in bc2069 bc2068 bc2072 bc2070 bc2071 bc2073 bc2041 bc2096; do
  [ -f "$s.done" ] && continue
  echo "$(date '+%F %T') start $s"
  "$MODKIT" pileup "$(bam "$s")" "$s.tmp.bed" \
      --ref "$REF" --cpg --combine-strands \
      --threads "$THREADS" --log-filepath "$s.log"
  # column 4 is the modification code: keep 5mC (m), drop anything else
  awk -F'\t' '$4=="m"' "$s.tmp.bed" | bgzip -@ 4 > "$s.cpg.bed.gz"
  tabix -p bed "$s.cpg.bed.gz"
  rm "$s.tmp.bed"
  # columns: 10 = valid coverage, 12 = reads called methylated
  zcat "$s.cpg.bed.gz" | awk -F'\t' -v s="$s" -v r="$REF_NAME" '
      {n++; cov+=$10; mod+=$12; if ($10>=5) n5++}
      END {printf "sample\treference\tcpgs\tcpgs_ge5\tmean_cov\tpct_meth\n%s\t%s\t%d\t%d\t%.2f\t%.2f\n",
           s, r, n, n5, cov/n, 100*mod/cov}' > "$s.stats.tsv"
  touch "$s.done"
  echo "$(date '+%F %T') done $s"
done
touch all.done
