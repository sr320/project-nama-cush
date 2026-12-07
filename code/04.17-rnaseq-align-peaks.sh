#!/bin/bash
# Align the 24 liver RNA-seq fish (PRJNA316738, 36 bp single-end, 72 runs) to SaNama_1.0
# with HISAT2 and keep the reads that fall in the scan peaks, for allele counting (04.18).
#
#   04.17-rnaseq-align-peaks.sh <work_dir> <genome.fa> <peaks.bed> [threads]
#
# The runs are taken from the gannet mirror (raw/PRJNA316738/*.sra). Salmon (03.4) gave
# gene counts but no positions, so the reads have to be placed on the genome. HISAT2 is
# splice-aware, which a 36 bp read crossing an exon junction needs. Each run is dumped,
# aligned, filtered to mapping quality >= 20 inside the peaks, sorted, and its fastq
# removed, so the work directory stays small. Run on raven; safe to rerun (finished runs
# are skipped).
set -euo pipefail
W=$1; FA=$2; BED=$3; T=${4:-12}
HISAT=/home/shared/hisat2-2.2.1
DUMP=/home/shared/sratoolkit.3.0.2-ubuntu64/bin/fasterq-dump
GANNET=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-nama-cush/raw/PRJNA316738
mkdir -p $W/sra $W/bam $W/idx $W/tmp $W/logs
cd $W
echo "start $(date)" >> logs/run.log
if [ ! -e idx/done ]; then
  $HISAT/hisat2-build -p $T $FA idx/SaNama > logs/index.log 2>&1
  touch idx/done; echo "index done $(date)" >> logs/run.log
fi
rsync -a --include='*.sra' --exclude='*' $GANNET/ sra/
for s in sra/*.sra; do
  r=$(basename $s .sra)
  [ -e bam/$r.done ] && continue
  $DUMP --threads $T --temp tmp -O tmp $s > logs/$r.dump.log 2>&1
  $HISAT/hisat2 -p $T --no-unal -x idx/SaNama -U tmp/$r.fastq 2> logs/$r.hisat.log \
    | samtools view -b -q 20 -L $BED - | samtools sort -@ 2 -o bam/$r.bam -
  samtools index bam/$r.bam
  rm -f tmp/$r.fastq
  touch bam/$r.done
  echo "$r done $(date) $(grep overall logs/$r.hisat.log)" >> logs/run.log
done
echo "all done $(date)" >> logs/run.log
touch all.done
