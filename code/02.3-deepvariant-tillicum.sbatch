#!/bin/bash
# Phase 2: per-fish SNV/indel genotypes with DeepVariant (PacBio model) on
# Tillicum H200 GPUs, through NVIDIA Parabricks. One array task per fish.
#
# Submit from a Tillicum login node (Duo login; Claude cannot do this step):
#
#   bash 02.3-deepvariant-tillicum.sbatch fetch SaNama_1.0        # login node: download inputs, pull container
#   sbatch --array=2 --qos=debug --time=01:00:00 \
#          02.3-deepvariant-tillicum.sbatch SaNama_1.0            # benchmark: bc2069, the smallest fish
#   sbatch 02.3-deepvariant-tillicum.sbatch SaNama_1.0            # all eight
#   (repeat the three steps with siscowet_prepurge)
#
# Budget: the account has 100 free GPU hours. The benchmark tells us the real
# cost; stop and rethink if one fish takes more than ~1 GPU hour.
# Outputs go to /gpfs/scrubbed (purged after 60 days unread): copy the VCFs to
# gannet variants/deepvariant/<REF>/ when the array finishes.
#
#SBATCH --job-name=namacush-dv
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=04:00:00
#SBATCH --array=0-7
#SBATCH --output=dv-%A_%a.out
set -euo pipefail

SAMPLES=(bc2041 bc2068 bc2069 bc2070 bc2071 bc2072 bc2073 bc2096)
URL=https://gannet.fish.washington.edu/v1_web/project-nama-cush
W=/gpfs/scrubbed/$USER/nama-cush
PB_TAG=4.8.0-1        # nvcr.io/nvidia/clara/clara-parabricks, newest tag on 2026-12-05
SIF=$W/parabricks_$PB_TAG.sif

if [ "${1:-}" = fetch ]; then
  REF_NAME=${2:?reference name}
else
  REF_NAME=${1:?reference name}
fi
case $REF_NAME in
  SaNama_1.0)        FA=GCF_016432855.1_SaNama_1.0_genomic.fa; PRE="" ;;
  siscowet_prepurge) FA=pb-hifiasm-siscowet-assembly.fa;       PRE="s-" ;;
  *) echo "unknown reference $REF_NAME" >&2; exit 1 ;;
esac

if [ "${1:-}" = fetch ]; then
  # login node: the docs say downloads are far faster here than on compute nodes
  mkdir -p "$W/$REF_NAME/bam" "$W/$REF_NAME/ref" "$W/$REF_NAME/vcf"
  cd "$W/$REF_NAME"
  wget -nv -c -P ref "$URL/reference/$REF_NAME/$FA" "$URL/reference/$REF_NAME/$FA.fai"
  for s in "${SAMPLES[@]}"; do
    wget -nv -c -P bam "$URL/alignments/$REF_NAME/$PRE$s.bam" "$URL/alignments/$REF_NAME/$PRE$s.bam.bai"
  done
  wget -nv -O bam/manifest.tsv "$URL/alignments/$REF_NAME/manifest.tsv"
  # verify against the SHA-256 recorded on raven
  awk -F'\t' 'NR>1 {print $3"  bam/"$1}' bam/manifest.tsv | sha256sum -c -
  if [ ! -f "$SIF" ]; then
    command -v apptainer >/dev/null || module load apptainer
    export APPTAINER_CACHEDIR=$W/.apptainer_cache    # home is only 10 GB
    apptainer pull "$SIF" docker://nvcr.io/nvidia/clara/clara-parabricks:$PB_TAG
  fi
  echo "fetch done: $W/$REF_NAME"
  exit 0
fi

s=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
cd "$W/$REF_NAME"
command -v apptainer >/dev/null || module load apptainer
nvidia-smi --query-gpu=name,memory.total --format=csv
start=$(date +%s)

# The read group sample name in these BAMs is the sequencing pool, not the
# fish; the VCF sample column is renamed to the fish afterwards on gannet/raven.
# Parabricks 4.8.0-1 aborts the whole run ("Incomplete or invalid
# CallVariantsOutput group") when it meets a variant in the last few bases of a
# sequence. Seen three times on SaNama_1.0: 40 bp from the end of NW_024057680.1, 26 bp
# from the end of the mitochondrion NC_036392.1, 62 bp from the end of
# NC_052314.1. On the siscowet contigs it also happened at the start (positions
# 18, 62 and 71 of three contigs). So the first and last TRIM bp of every
# sequence are not called.
# SaNama_1.0: the 42 chromosomes (NC_0523*) only. siscowet_prepurge: every
# contig longer than 10 kb.
TRIM=200
case $REF_NAME in
  SaNama_1.0)        KEEP='$1 ~ /^NC_0523/' ;;
  siscowet_prepurge) KEEP='$2 > 10000' ;;
esac
awk -v OFS='\t' -v t=$TRIM "$KEEP"' {print $1, t, $2 - t}' "ref/$FA.fai" > "ref/intervals.$s.bed"
INTERVALS=(--interval-file "ref/intervals.$s.bed")
rm -f "vcf/$s.g.vcf.gz" "vcf/$s.vcf.gz" "vcf/$s.time"

apptainer exec --nv --bind "$W" "$SIF" \
  pbrun deepvariant \
    --mode pacbio \
    --ref "ref/$FA" \
    --in-bam "bam/$PRE$s.bam" \
    --gvcf \
    --out-variants "vcf/$s.g.vcf.gz" \
    "${INTERVALS[@]}" \
    --num-gpus 1

echo "$s $REF_NAME elapsed_s=$(( $(date +%s) - start ))" | tee "vcf/$s.time"
