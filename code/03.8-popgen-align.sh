#!/bin/bash
# Phase 3: align the public population samples (RAD-seq PRJNA1565482, GBS
# PRJNA359354) to SaNama_1.0, one BAM per run. Run on raven:
#   bash 03.8-popgen-align.sh            # all runs, 5 at a time
#   bash 03.8-popgen-align.sh one <run> <bioproject>
# Reads come from the gannet mirror; FASTQ and .sra are removed after each run.
# Short-read index: minimap2 -x sr -d SaNama.sr.mmi <SaNama_1.0.fa>
set -euo pipefail
W=/home/shared/16TB_HDD_01/sr320/nama-cush/phase3
U=https://gannet.fish.washington.edu/v1_web/project-nama-cush/raw
M=/home/sr320/miniconda3/envs/syri_env/bin/minimap2
FQD=/home/sr320/miniconda3/envs/sraenv/bin/fasterq-dump
cd $W
if [ "${1:-}" = one ]; then
  r=$2; p=$3; d=bam/$p; t=tmp/$r
  [ -f $d/$r.done ] && exit 0
  mkdir -p $d $t
  wget -q -O $t/$r.sra $U/$p/$r.sra
  $FQD --split-files -e 4 -t $t -O $t $t/$r.sra >/dev/null 2>&1
  if [ -f $t/${r}_2.fastq ]; then in="$t/${r}_1.fastq $t/${r}_2.fastq"; else in=$(ls $t/$r*.fastq); fi
  $M -ax sr -t 6 -R "@RG\tID:$r\tSM:$r" SaNama.sr.mmi $in 2>/dev/null | samtools sort -@2 -m 1G -T $t/sort -o $d/$r.bam -
  samtools index $d/$r.bam
  samtools flagstat $d/$r.bam | awk -v r=$r 'NR==1{t=$1} /mapped \(/ && !m{m=$1} END{print r"\t"t"\t"m}' > $d/$r.stats
  rm -r $t
  touch $d/$r.done
  exit 0
fi
# RAD-seq first, then GBS
awk -F'\t' '$2=="PRJNA1565482"{print $1, $2}' public_samples.tsv > runs.txt
awk -F'\t' '$2=="PRJNA359354"{print $1, $2}' public_samples.tsv >> runs.txt
xargs -P 5 -L 1 sh -c 'bash scripts/03.8-popgen-align.sh one $0 $1 || echo "FAILED $0" >> failed.txt' < runs.txt
touch align.done
