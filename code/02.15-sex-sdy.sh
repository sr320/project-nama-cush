#!/bin/bash
# Sex of each HiFi fish from reads on the sdY contig. Run on raven.
# SaNama_1.0 is from a female, so sdY is looked for in the pre-purge siscowet
# assembly, which was built from four fish including a male. Query sequences:
# JF826021 (S. fontinalis sdY mRNA), JF826022 (S. alpinus), AB626896 (O. mykiss).
# The Salvelinus mRNAs match one 26 kb contig, ptg008913l, at 99 to 100 %
# (exons at 19,701 to 23,812). Reads are counted there in the existing
# alignments to that assembly (project-lake-trout analyses/17-pacbio-align).
# Output: sdy_reads.tsv. A fish with reads on the exons is male.
set -euo pipefail
cd /home/shared/16TB_HDD_01/sr320/nama-cush/phase2/sex
B=/home/shared/ncbi-blast-2.15.0+/bin
D=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout/data/genome
A=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout/analyses/17-pacbio-align
CONTIG=ptg008913l
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=JF826021,JF826022,AB626896&rettype=fasta" > sdy_query.fa
for a in siscowet lean; do
  [ -f $a.nsq ] || [ -f $a.00.nsq ] || $B/makeblastdb -in $D/pb-hifiasm-$a-assembly.fa -dbtype nucl -out $a -parse_seqids > mk.$a.log 2>&1
  $B/blastn -task dc-megablast -query sdy_query.fa -db $a -evalue 1e-20 -num_threads 6 \
    -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen" > hits.$a.tsv
done
printf 'sample\tsdy_contig_reads_mapq20\tsdy_exon_reads\tall_mapped_reads\n' > sdy_reads.tsv
for s in bc2041 bc2068 bc2069 bc2070 bc2071 bc2072 bc2073 bc2096; do
  printf '%s\t%s\t%s\t%s\n' $s "$(samtools view -c -q 20 -F 0x904 $A/s-$s.bam $CONTIG)" \
    "$(samtools view -c -F 0x904 $A/s-$s.bam $CONTIG:19701-23812)" \
    "$(samtools idxstats $A/s-$s.bam | awk '{n+=$3} END {print n}')" >> sdy_reads.tsv
done
