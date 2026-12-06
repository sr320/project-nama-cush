#!/usr/bin/env bash
# PLAN.md A8: quantify liver RNA-seq PRJNA316738 (Goetz et al. 2016; 24 fish x 3 lanes, 36 bp SE,
# GAIIx) against SaNama_1.0 RefSeq transcripts with salmon. Runs on raven; resumable (.done markers).
# Inputs come from gannet (raw/PRJNA316738/*.sra, reference/SaNama_1.0/); results go back to
# gannet expression/PRJNA316738/salmon/. Run with: setsid nohup bash 03.4-expression-salmon.sh &
set -euo pipefail

GANNET=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-nama-cush
W=/home/shared/16TB_HDD_01/sr320/nama-cush/expression
SALMON=/home/shared/salmon-1.4.0_linux_x86_64/bin/salmon
GFFREAD=/home/shared/gffread-0.12.7.Linux_x86_64/gffread
FQD=$(ls /home/shared/sratoolkit*/bin/fasterq-dump 2>/dev/null | sort -V | tail -1)
T=24
mkdir -p "$W"/{ref,sra,fq,quant,logs}
cd "$W"
echo "start $(date)  salmon $($SALMON --version)  fasterq-dump $FQD"

# reference: transcripts from RefSeq GFF, transcript -> gene table, salmon index (k=19 for 36 bp)
if [ ! -f ref/.done ]; then
  rsync -a "$GANNET/reference/SaNama_1.0/GCF_016432855.1_SaNama_1.0_genomic.fa" \
           "$GANNET/reference/SaNama_1.0/GCF_016432855.1_SaNama_1.0_genomic.fa.fai" \
           "$GANNET/reference/SaNama_1.0/genomic.gff" ref/
  $GFFREAD -w ref/transcripts.fa -g ref/GCF_016432855.1_SaNama_1.0_genomic.fa ref/genomic.gff
  awk -F'\t' '$3=="mRNA"||$3=="transcript"||$3=="lnc_RNA"{
      id=""; g=""; n=split($9,a,";");
      for(i=1;i<=n;i++){ if(a[i]~/^ID=/) id=substr(a[i],4); if(a[i]~/^gene=/) g=substr(a[i],6) }
      if(id!="" && g!="") print id"\t"g }' ref/genomic.gff | sort -u > ref/tx2gene.tsv
  $SALMON index -t ref/transcripts.fa -i ref/salmon_k19 -k 19 -p $T > logs/index.log 2>&1
  touch ref/.done
fi

# per run: fetch .sra, dump, quantify, clean up
rsync -a "$GANNET/raw/PRJNA316738/mirror_manifest.tsv" sra/
for run in $(awk 'NR>1{print $1}' sra/mirror_manifest.tsv); do
  [ -f quant/$run/.done ] && continue
  rsync -a "$GANNET/raw/PRJNA316738/$run.sra" sra/
  $FQD --threads 8 --outdir fq --temp fq sra/$run.sra > logs/$run.dump.log 2>&1
  $SALMON quant -i ref/salmon_k19 -l A -r fq/$run.fastq --validateMappings -p $T \
      -o quant/$run > logs/$run.quant.log 2>&1
  rm -f fq/$run*.fastq sra/$run.sra
  touch quant/$run/.done
  echo "$run done $(date) mapping rate $(grep -o '"percent_mapped": [0-9.]*' quant/$run/aux_info/meta_info.json)"
done

# results to gannet (quant.sf and logs per run, tx2gene)
ssh sr320@gannet.fish.washington.edu "mkdir -p /volume1/v1_web/project-nama-cush/expression/PRJNA316738/salmon"
rsync -a --exclude 'fq' quant/ ref/tx2gene.tsv "$GANNET/expression/PRJNA316738/salmon/"
echo "finished $(date)"
