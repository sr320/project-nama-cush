#!/bin/bash
# Phase 3: the six public whole genomes (PRJNA1077361; 3 lean, 3 siscowet, ~15x
# Illumina) aligned and genotyped on Tillicum H200 GPUs with Parabricks:
# fq2bam (bwa-mem) then DeepVariant (short-read model, gVCF), on SaNama_1.0.
# Inputs are staged on gannet by 03.9-wgs-stage.sh.
#
#   bash 03.10-wgs-deepvariant-tillicum.sbatch fetch              # login node
#   sbatch --array=0 --qos=debug --time=01:00:00 03.10-wgs-deepvariant-tillicum.sbatch   # benchmark
#   sbatch --array=1-5 03.10-wgs-deepvariant-tillicum.sbatch
#
#SBATCH --job-name=namacush-wgs
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=04:00:00
#SBATCH --array=0-5
#SBATCH --output=wgs-%A_%a.out
set -euo pipefail

RUNS=(SRR28458806 SRR28458807 SRR28458808 SRR28458809 SRR28458810 SRR28458811)
URL=https://gannet.fish.washington.edu/v1_web/project-nama-cush
W=/gpfs/scrubbed/$USER/nama-cush
FA=GCF_016432855.1_SaNama_1.0_genomic.fa
SIF=$W/parabricks_4.8.0-1.sif
D=$W/wgs

if [ "${1:-}" = fetch ]; then
  mkdir -p $D/fastq $D/ref $D/bam $D/vcf
  cd $D
  ln -sf $W/SaNama_1.0/ref/$FA ref/$FA
  ln -sf $W/SaNama_1.0/ref/$FA.fai ref/$FA.fai
  # Parabricks resolves the symlinked reference and looks for the bwa index
  # beside the real file, so the index goes there too.
  for e in amb ann bwt pac sa; do
    wget -nv -c -P $W/SaNama_1.0/ref $URL/reference/SaNama_1.0/bwa/$FA.$e
    ln -sf $W/SaNama_1.0/ref/$FA.$e ref/$FA.$e
  done
  for r in "${RUNS[@]}"; do wget -nv -c -P fastq $URL/raw/PRJNA1077361/fastq/${r}_1.fastq.gz $URL/raw/PRJNA1077361/fastq/${r}_2.fastq.gz; done
  echo "fetch done: $D"
  exit 0
fi

r=${RUNS[$SLURM_ARRAY_TASK_ID]}
cd $D
command -v apptainer >/dev/null || module load apptainer
nvidia-smi --query-gpu=name,memory.total --format=csv
start=$(date +%s)

apptainer exec --nv --bind "$W" "$SIF" \
  pbrun fq2bam \
    --ref ref/$FA \
    --in-fq fastq/${r}_1.fastq.gz fastq/${r}_2.fastq.gz "@RG\tID:$r\tLB:$r\tPL:ILLUMINA\tSM:$r\tPU:$r" \
    --out-bam bam/$r.bam \
    --num-gpus 1
echo "$r fq2bam elapsed_s=$(( $(date +%s) - start ))" | tee vcf/$r.time

# Same guard as 02.3: do not call the first and last 200 bp of a sequence.
awk -v OFS='\t' '$1 ~ /^NC_0523/ {print $1, 200, $2 - 200}' ref/$FA.fai > ref/intervals.bed
rm -f vcf/$r.g.vcf.gz vcf/$r.vcf.gz
apptainer exec --nv --bind "$W" "$SIF" \
  pbrun deepvariant \
    --ref ref/$FA \
    --in-bam bam/$r.bam \
    --gvcf \
    --out-variants vcf/$r.g.vcf.gz \
    --interval-file ref/intervals.bed \
    --num-gpus 1
echo "$r total elapsed_s=$(( $(date +%s) - start ))" | tee -a vcf/$r.time
