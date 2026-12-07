#!/usr/bin/env bash
# Follow-ups to the "how do chr38/IGF1 and chr10/ptprc drive phenotype" question (2026-12-07).
# Pulls small tables only; analysis of them is done afterwards from analyses/04-followup/.
#   A. IGF1 isoform use in PRJNA316738 liver (salmon transcript level, from 03.4).
#   B. ptprc mapping QC on the eight HiFi BAMs: MAPQ, depth v flanks, allele counts at the 17
#      missense sites with and without a MAPQ filter, and paralogous copies of ptprc in SaNama_1.0.
#   C. chr38 17-22 Mb (and chr10 peak) structural variants: Sniffles joint calls, and the lean and
#      siscowet pre-purge hifiasm assemblies aligned to SaNama_1.0 chr38 for inversions or large indels.
# Runs on raven:  setsid nohup bash 04.3-followup-raven.sh > 04.3.log 2>&1 &
# Output: $O/*.tsv and $O/*.paf, and $O.tar.gz to copy into analyses/04-followup/.
set -euo pipefail

L=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout
P=/home/shared/16TB_HDD_01/sr320/nama-cush
E=$P/expression
O=$P/followup-20261207
SAMTOOLS=/usr/bin/samtools
BCFTOOLS=/home/shared/bcftools-1.14/bcftools
MINIMAP2=/home/sr320/miniconda3/envs/syri_env/bin/minimap2
REF=$L/data/GCF_016432855.1_SaNama_1.0_genomic.fa
GANNET=sr320@gannet.fish.washington.edu:/volume1/v1_web/project-nama-cush
FISH="bc2041 bc2068 bc2069 bc2070 bc2071 bc2072 bc2073 bc2096"
T=16
mkdir -p "$O"; cd "$O"

# ---------- A. IGF1 transcripts ----------
IGF1=LOC120031740
Q=$E/quant
if [ ! -d "$Q" ] || [ -z "$(ls "$Q" 2>/dev/null)" ]; then
  mkdir -p "$Q"; rsync -a "$GANNET/expression/PRJNA316738/salmon/" "$Q/"
fi
awk -v g="$IGF1" -F'\t' '$2==g{print $1}' $E/ref/tx2gene.tsv > igf1_tx.txt
echo "IGF1 transcripts: $(wc -l < igf1_tx.txt)"
printf 'run\ttranscript\tlength\teff_length\ttpm\tnum_reads\n' > A_igf1_transcripts.tsv
for d in "$Q"/SRR*; do
  run=$(basename "$d")
  awk -v r="$run" 'NR==FNR{k[$1]=1;next} FNR>1 && ($1 in k){print r"\t"$0}' igf1_tx.txt "$d/quant.sf" \
    >> A_igf1_transcripts.tsv
done
# exon structure of each IGF1 transcript, to tell the Ea isoforms apart
awk -F'\t' -v g="$IGF1" '$3=="exon" && $9 ~ ("gene="g) {print $1"\t"$4"\t"$5"\t"$7"\t"$9}' \
    $E/ref/genomic.gff > A_igf1_exons.tsv
# total mapped reads per run, for scaling
printf 'run\tnum_processed\tnum_mapped\n' > A_run_mapping.tsv
for d in "$Q"/SRR*; do
  python3 -c "import json,sys;m=json.load(open('$d/aux_info/meta_info.json'));print('$(basename $d)',m['num_processed'],m['num_mapped'],sep='\t')" \
    >> A_run_mapping.tsv
done

# ---------- B. ptprc mapping QC ----------
PT=NC_052316.1:43844726-43870075
FL1=NC_052316.1:43300000-43800000
FL2=NC_052316.1:43900000-44400000
bam() { echo "$L/analyses/05-pacbio-align/$1.bam"; }
printf 'fish\tregion\treads_all\treads_mapq_lt20\treads_mapq0\tmean_depth_q0\tmean_depth_q20\n' > B_ptprc_mapq.tsv
for s in $FISH; do
  for R in "$PT" "$FL1" "$FL2"; do
    n=$($SAMTOOLS view -c -F 0x904 "$(bam $s)" "$R")
    lo=$($SAMTOOLS view -F 0x904 "$(bam $s)" "$R" | awk '$5<20' | wc -l)
    z=$($SAMTOOLS view -F 0x904 "$(bam $s)" "$R" | awk '$5==0' | wc -l)
    d0=$($SAMTOOLS depth -a -Q 0  -r "$R" "$(bam $s)" | awk '{s+=$3}END{printf "%.2f", s/NR}')
    d20=$($SAMTOOLS depth -a -Q 20 -r "$R" "$(bam $s)" | awk '{s+=$3}END{printf "%.2f", s/NR}')
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$R" "$n" "$lo" "$z" "$d0" "$d20" >> B_ptprc_mapq.tsv
  done
done
# the 17 missense sites (positions from analyses/04-variant-effects/peak_effects.variants.tsv)
for p in 43845597 43852121 43852758 43853798 43853799 43858238 43858243 43858258 43858286 \
         43858291 43858298 43858678 43858681 43858750 43858767 43860070 43860081; do
  printf 'NC_052316.1\t%s\n' "$p"; done > B_missense_sites.tsv
for q in 0 20; do
  $BCFTOOLS mpileup -f "$REF" -R B_missense_sites.tsv -q $q -Q 13 -a FORMAT/AD -d 1000 --ignore-RG \
      $(for s in $FISH; do bam $s; done) 2>/dev/null \
    | $BCFTOOLS query -H -f '%POS\t%REF\t%ALT[\t%AD]\n' > B_missense_AD_q$q.tsv
done
# other copies of ptprc in the reference (ohnolog or paralog)
$SAMTOOLS faidx "$REF" "$PT" > ptprc_genomic.fa
$MINIMAP2 -x asm20 -c -t $T -N 50 -p 0.1 "$REF" ptprc_genomic.fa > B_ptprc_vs_genome.paf 2> /dev/null

# ---------- C. structural variants ----------
J=$P/phase2/sv/SaNama_1.0/joint.vcf.gz
for R in NC_052344.1:17000000-22000000 NC_052316.1:43700000-44000000; do
  $BCFTOOLS query -H -r "$R" -f '%CHROM\t%POS\t%ID\t%INFO/SVTYPE\t%INFO/SVLEN\t%INFO/END\t%FILTER[\t%GT:%DR:%DV]\n' "$J"
done > C_sniffles_regions.tsv
$SAMTOOLS faidx "$REF" NC_052344.1:16500000-22100000 > chr38_region.fa
for eco in lean siscowet; do
  A=$L/data/genome/pb-hifiasm-$eco-assembly.fa
  if [ -f "$A" ]; then
    $MINIMAP2 -x asm5 -c -t $T --secondary=no chr38_region.fa "$A" > C_${eco}_vs_chr38.paf 2> /dev/null
  else
    echo "missing $A" | tee -a C_missing.txt
  fi
done
# lean v siscowet contigs directly, for the contigs that cover the region
for eco in lean siscowet; do
  awk '$11>=10000{print $1}' C_${eco}_vs_chr38.paf 2>/dev/null | sort -u > C_${eco}_contigs.txt || true
  if [ -s C_${eco}_contigs.txt ]; then
    $SAMTOOLS faidx $L/data/genome/pb-hifiasm-$eco-assembly.fa -r C_${eco}_contigs.txt > C_${eco}_contigs.fa
  fi
done
if [ -s C_lean_contigs.fa ] && [ -s C_siscowet_contigs.fa ]; then
  $MINIMAP2 -x asm5 -c -t $T C_lean_contigs.fa C_siscowet_contigs.fa > C_siscowet_vs_lean_contigs.paf 2> /dev/null
fi

rm -f ptprc_genomic.fa chr38_region.fa C_*_contigs.fa
cd ..; tar czf "$O.tar.gz" "$(basename "$O")"
echo "done $(date)  $O.tar.gz"
