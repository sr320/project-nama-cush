#!/bin/bash
# Phase 3: align the public population samples (RAD-seq PRJNA1565482, GBS
# PRJNA359354) to SaNama_1.0 on klone, checkpoint partition. Same steps as
# 03.8-popgen-align.sh (raven); each array task takes every Nth run of runs.txt
# and skips runs already done, so a pre-empted task can simply be resubmitted.
#
#   bash 03.8-popgen-align-klone.sbatch setup      # login node: reference download
#   sbatch --array=0 --time=00:40:00 03.8-popgen-align-klone.sbatch index   # build the short-read index
#   sbatch 03.8-popgen-align-klone.sbatch          # the array
#
#SBATCH --job-name=namacush-pop
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --array=0-39
#SBATCH --requeue
#SBATCH --output=logs/pop-%A_%a.out
set -euo pipefail
W=/gscratch/scrubbed/$USER/nama-cush/phase3
U=https://gannet.fish.washington.edu/v1_web/project-nama-cush
FA=GCF_016432855.1_SaNama_1.0_genomic.fa
M=$W/bin/minimap2
NTASK=40
cd $W
if [ "${1:-}" = setup ]; then
  mkdir -p ref bam tmp logs
  wget -nv -c -P ref $U/reference/SaNama_1.0/$FA $U/reference/SaNama_1.0/$FA.fai
  exit 0
fi
module load coenv/samtools/1.17 coenv/sratoolkit/3.0.6
if [ "${1:-}" = index ]; then
  $M -x sr -t 8 -d ref/SaNama.sr.mmi.tmp ref/$FA && mv ref/SaNama.sr.mmi.tmp ref/SaNama.sr.mmi
  exit 0
fi
T=${TMPDIR:-/tmp}/pop_${SLURM_JOB_ID}_$SLURM_ARRAY_TASK_ID
awk -v k=$SLURM_ARRAY_TASK_ID -v n=$NTASK 'NR % n == k' runs.txt | while read r p; do
  d=bam/$p; t=$T/$r
  [ -f $d/$r.done ] && continue
  mkdir -p $d $t
  wget -q -O $t/$r.sra $U/raw/$p/$r.sra
  fasterq-dump --split-files -e 4 -t $t -O $t $t/$r.sra >/dev/null 2>&1
  if [ -f $t/${r}_2.fastq ]; then in="$t/${r}_1.fastq $t/${r}_2.fastq"; else in=$(ls $t/$r*.fastq); fi
  $M -ax sr -t 6 -R "@RG\tID:$r\tSM:$r" ref/SaNama.sr.mmi $in 2>/dev/null | samtools sort -@2 -m 1G -T $t/sort -o $d/$r.bam.tmp -
  mv $d/$r.bam.tmp $d/$r.bam
  samtools index $d/$r.bam
  samtools flagstat $d/$r.bam | awk -v r=$r 'NR==1{t=$1} /mapped \(/ && !m{m=$1} END{print r"\t"t"\t"m}' > $d/$r.stats
  rm -r $t
  touch $d/$r.done
done
