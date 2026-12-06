#!/bin/bash
# Phase 3: call SNPs in the public population samples on klone, one array task
# per chromosome and dataset (42 chromosomes x 2). The RAD-seq (PRJNA1565482,
# Illumina) and GBS (PRJNA359354, Ion Torrent) sets are called separately.
#   sbatch 03.11-popgen-call-klone.sbatch
# Output: vcf/<dataset>/<chrom>.vcf.gz  (biallelic SNPs, QUAL >= 20, with AD)
#SBATCH --job-name=namacush-call
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=0-83
#SBATCH --requeue
#SBATCH --output=logs/call-%A_%a.out
set -euo pipefail
W=/gscratch/scrubbed/$USER/nama-cush/phase3
FA=ref/GCF_016432855.1_SaNama_1.0_genomic.fa
cd $W
module load coenv/bcftools/1.17
P=(PRJNA1565482 PRJNA359354)
p=${P[$((SLURM_ARRAY_TASK_ID / 42))]}
c=$(grep '^NC_0523' $FA.fai | cut -f1 | sed -n "$((SLURM_ARRAY_TASK_ID % 42 + 1))p")
mkdir -p vcf/$p
[ -f vcf/$p/$c.done ] && exit 0
ls bam/$p/*.bam > vcf/$p/bams.$c.txt
bcftools mpileup -f $FA -r $c -b vcf/$p/bams.$c.txt -q 20 -Q 20 -d 1000 -a AD,DP -Ou --threads 2 \
  | bcftools call -mv -Ou \
  | bcftools view -v snps -m2 -M2 -i 'QUAL>=20' -Oz -o vcf/$p/$c.vcf.gz.tmp
mv vcf/$p/$c.vcf.gz.tmp vcf/$p/$c.vcf.gz
bcftools index -t vcf/$p/$c.vcf.gz
rm vcf/$p/bams.$c.txt
touch vcf/$p/$c.done
