#!/bin/bash
# Phase 3: bring the DeepVariant calls of the six public whole genomes
# (PRJNA1077361) from gannet to raven, name the files and the sample column by
# fish (LS01...), index them, and put the renamed files back on gannet beside
# the HiFi calls' layout. Run on raven after the Tillicum rsync.
set -euo pipefail
W=/home/shared/16TB_HDD_01/sr320/nama-cush/phase2/deepvariant_wgs/SaNama_1.0
U=https://gannet.fish.washington.edu/v1_web/project-nama-cush/variants/deepvariant_wgs/SaNama_1.0
BCF=/home/shared/bcftools-1.14/bcftools
mkdir -p $W; cd $W
printf 'sample\tecotype\trun\trecords\tpass\tpass_snvs\tpass_hom_alt\n' > stats.tsv
while read run fish eco; do
  for x in vcf g.vcf; do
    wget -q -c -O $run.$x.gz $U/$run.$x.gz
    gzip -t $run.$x.gz
    echo $fish > name.$fish.txt
    $BCF reheader -s name.$fish.txt -o $fish.$x.gz $run.$x.gz
    tabix -f -p vcf $fish.$x.gz
    rm $run.$x.gz name.$fish.txt
  done
  $BCF view -H $fish.vcf.gz | awk -v f=$fish -v e=$eco -v r=$run -F'\t' '
    {n++; if ($7=="PASS") {p++; if (length($4)==1 && length($5)==1) s++; split($10,g,":"); if (g[1]=="1/1") h++}}
    END {print f"\t"e"\t"r"\t"n"\t"p"\t"s"\t"h}' >> stats.tsv
done <<'L'
SRR28458811 LS01 lean
SRR28458810 LS02 lean
SRR28458809 LS07 lean
SRR28458808 LS05 siscowet
SRR28458807 LS08 siscowet
SRR28458806 LS09 siscowet
L
rsync -a LS*.gz LS*.tbi stats.tsv sr320@gannet.fish.washington.edu:/volume1/v1_web/project-nama-cush/variants/deepvariant_wgs/SaNama_1.0/
touch collect.done
