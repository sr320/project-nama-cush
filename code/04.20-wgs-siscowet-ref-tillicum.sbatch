#!/bin/bash
# The six public whole genomes (PRJNA1077361) aligned to the pre-purge siscowet
# assembly, to repeat the public-genome checks on the second reference.
# Parabricks fq2bam (bwa-mem) on one H200 GPU per genome, about 25 minutes each.
# No variant calling: allele read counts are taken from the BAMs (04.12).
#
# The bwa index is built on raven (bwa index -a bwtsw, about two hours), staged
# on gannet under reference/siscowet_prepurge/bwa/, and fetched here:
#
#   bash 04.20-wgs-siscowet-ref-tillicum.sbatch fetch       # login node
#   sbatch 04.20-wgs-siscowet-ref-tillicum.sbatch
#
#SBATCH --job-name=namacush-wgs-sis
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=03:00:00
#SBATCH --array=0-5
#SBATCH --output=wgs-sis-%A_%a.out
set -euo pipefail

RUNS=(SRR28458806 SRR28458807 SRR28458808 SRR28458809 SRR28458810 SRR28458811)
URL=https://gannet.fish.washington.edu/v1_web/project-nama-cush
W=/gpfs/scrubbed/$USER/nama-cush
FA=pb-hifiasm-siscowet-assembly.fa
SIF=$W/parabricks_4.8.0-1.sif
D=$W/wgs_siscowet

if [ "${1:-}" = fetch ]; then
  mkdir -p $D/bam
  for e in amb ann bwt pac sa; do
    wget -nv -c -P $W/siscowet_prepurge/ref $URL/reference/siscowet_prepurge/bwa/$FA.$e
  done
  echo "fetch done"
  exit 0
fi

r=${RUNS[$SLURM_ARRAY_TASK_ID]}
cd $W
command -v apptainer >/dev/null || module load apptainer
start=$(date +%s)
apptainer exec --nv --bind "$W" "$SIF" \
  pbrun fq2bam \
    --ref siscowet_prepurge/ref/$FA \
    --in-fq wgs/fastq/${r}_1.fastq.gz wgs/fastq/${r}_2.fastq.gz "@RG\tID:$r\tLB:$r\tPL:ILLUMINA\tSM:$r\tPU:$r" \
    --out-bam $D/bam/$r.bam \
    --num-gpus 1
echo "$r fq2bam elapsed_s=$(( $(date +%s) - start ))"
