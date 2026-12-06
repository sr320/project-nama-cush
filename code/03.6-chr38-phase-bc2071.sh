#!/usr/bin/env bash
# Phase siscowet bc2071 over chr38 17.0-21.6 Mb with its own heterozygous SNVs (WhatsHap read-based
# phasing on the HiFi reads), then tag each read with its haplotype (HP) and phase block (PS).
# 03.3 could assign reads only at bc2071's 73 heterozygous near-fixed SNVs; using all its
# heterozygous SNVs lets reads in DMWs far from those sites be assigned too. Which haplotype is lean
# is decided afterwards from the near-fixed sites (03.7-chr38-cis-phased.py).
# Runs on raven. Output in $W: bc2071.chr38.phased.vcf.gz, bc2071.chr38.haplotag.bam, blocks.tsv
set -euo pipefail

W=/home/shared/16TB_HDD_01/sr320/nama-cush/chr38/phase
E=/home/shared/16TB_HDD_01/sr320/nama-cush/env/sv/bin
SAMTOOLS=/usr/bin/samtools            # 1.19; the /home/shared 1.12 build cannot read https
BCFTOOLS=/home/shared/bcftools-1.14/bcftools
REF=/home/shared/16TB_HDD_01/sr320/nama-cush/expression/ref/GCF_016432855.1_SaNama_1.0_genomic.fa
G=https://gannet.fish.washington.edu/v1_web/project-nama-cush
REGION=NC_052344.1:17000000-21600000
mkdir -p "$W"; cd "$W"

# reads and variant calls for the region
$SAMTOOLS view -b -o bc2071.chr38.bam "$G/alignments/SaNama_1.0/bc2071.bam" "$REGION"
$SAMTOOLS index bc2071.chr38.bam
# heterozygous biallelic SNVs passing DeepVariant's filter, GQ >= 20
$BCFTOOLS view -r "$REGION" -f PASS -v snps -m2 -M2 -g het -i 'FMT/GQ>=20' \
    "$G/variants/deepvariant/SaNama_1.0/bc2071.vcf.gz" -Oz -o bc2071.chr38.het.vcf.gz
$BCFTOOLS index -t bc2071.chr38.het.vcf.gz
echo "het SNVs: $($BCFTOOLS view -H bc2071.chr38.het.vcf.gz | wc -l)"

$E/whatshap phase --ignore-read-groups --reference "$REF" -o bc2071.chr38.phased.vcf.gz \
    bc2071.chr38.het.vcf.gz bc2071.chr38.bam > whatshap_phase.log 2>&1
$BCFTOOLS index -t bc2071.chr38.phased.vcf.gz
$E/whatshap stats --block-list blocks.tsv bc2071.chr38.phased.vcf.gz | tee whatshap_stats.txt
$E/whatshap haplotag --ignore-read-groups --reference "$REF" -o bc2071.chr38.haplotag.bam \
    --output-haplotag-list haplotag_list.tsv \
    bc2071.chr38.phased.vcf.gz bc2071.chr38.bam > whatshap_haplotag.log 2>&1
$SAMTOOLS index bc2071.chr38.haplotag.bam
tail -3 whatshap_haplotag.log
