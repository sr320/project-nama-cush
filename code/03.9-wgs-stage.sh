#!/bin/bash
# Phase 3: stage the six public whole genomes (PRJNA1077361, 3 lean, 3 siscowet,
# ~15x Illumina) for GPU alignment on Tillicum. Run on raven.
# Converts each .sra from the gannet mirror to paired fastq.gz, builds the bwa
# index of SaNama_1.0 that Parabricks fq2bam needs, and copies both to gannet:
#   raw/PRJNA1077361/fastq/<run>_{1,2}.fastq.gz     reference/SaNama_1.0/bwa/
set -euo pipefail
W=/home/shared/16TB_HDD_01/sr320/nama-cush/phase3/wgs
U=https://gannet.fish.washington.edu/v1_web/project-nama-cush
G=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-nama-cush
FA=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout/data/GCF_016432855.1_SaNama_1.0_genomic.fa
FQD=/home/sr320/miniconda3/envs/sraenv/bin/fasterq-dump
mkdir -p $W/fastq $W/bwa $W/tmp; cd $W
( [ -f bwa/index.done ] || { ln -sf $FA bwa/GCF_016432855.1_SaNama_1.0_genomic.fa; bwa index bwa/GCF_016432855.1_SaNama_1.0_genomic.fa > bwa/index.log 2>&1 && touch bwa/index.done; } ) &
one() {
  r=$1
  [ -f fastq/$r.done ] && return 0
  wget -q -O tmp/$r.sra $U/raw/PRJNA1077361/$r.sra
  $FQD --split-files -e 6 -t tmp -O tmp tmp/$r.sra > tmp/$r.log 2>&1
  for i in 1 2; do bgzip -@ 6 -c tmp/${r}_$i.fastq > fastq/${r}_$i.fastq.gz; done
  rm tmp/$r.sra tmp/${r}_*.fastq
  touch fastq/$r.done
}
export -f one; export U FQD
printf '%s\n' SRR28458806 SRR28458807 SRR28458808 SRR28458809 SRR28458810 SRR28458811 | xargs -P 2 -I{} bash -c 'one {}'
wait
ssh sr320@gannet.fish.washington.edu 'mkdir -p /volume1/v1_web/project-nama-cush/raw/PRJNA1077361/fastq /volume1/v1_web/project-nama-cush/reference/SaNama_1.0/bwa'
rsync -a fastq/*.fastq.gz $G/raw/PRJNA1077361/fastq/
rsync -aL bwa/GCF_016432855.1_SaNama_1.0_genomic.fa.{amb,ann,bwt,pac,sa} $G/reference/SaNama_1.0/bwa/
touch stage.done
