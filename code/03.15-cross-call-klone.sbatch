#!/bin/bash
# Phase 3: call SNPs on klone in 5 Mb pieces, one array task per piece. Whole
# chromosomes do not finish: the checkpoint queue restarts a job after about
# four hours. Used for the 742 cross-experiment RAD-seq samples (PRJNA795963,
# Euclide et al. 2022) and for the five largest chromosomes of the GBS set.
#   P=PRJNA795963; CHR='NC_0523'            # pattern of chromosomes to call
#   grep "^$CHR" ref/*.fa.fai | awk '{for(s=0;s<$2;s+=5e6){e=s+5e6;if(e>$2)e=$2;printf "%s:%d-%d\n",$1,s+1,e}}' > vcf/$P/regions.txt
#   j=$(sbatch --parsable --array=0-$(($(wc -l < vcf/$P/regions.txt)-1)) --export=ALL,P=$P 03.15-cross-call-klone.sbatch)
#   sbatch --dependency=afterok:$j --export=ALL,P=$P,JOIN=1 --array=0 03.15-cross-call-klone.sbatch
# Pieces can also go to the lab's own nodes, which are not restarted, by adding
# e.g. --account=srlab --partition=cpu-g2-mem2x --cpus-per-task=2 --mem=8G.
# Output: vcf/<dataset>/<chrom>.vcf.gz  (biallelic SNPs, QUAL >= 20, with AD)
#SBATCH --job-name=namacush-xcall
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=logs/xcall-%A_%a.out
set -euo pipefail
W=/gscratch/scrubbed/$USER/nama-cush/phase3
FA=ref/GCF_016432855.1_SaNama_1.0_genomic.fa
cd $W
module load coenv/bcftools/1.17
p=$P
if [ -n "${JOIN:-}" ]; then                      # join the pieces of each chromosome
  for r in $(cat vcf/$p/regions.txt); do           # stop unless every piece is finished
    [ -f vcf/$p/chunks/$(echo $r | tr ':-' '__').done ] || { echo "missing $r"; exit 1; }
  done
  for c in $(cut -d: -f1 vcf/$p/regions.txt | uniq); do
    [ -f vcf/$p/$c.done ] && continue
    grep "^$c:" vcf/$p/regions.txt | tr ':-' '__' | sed "s|^|vcf/$p/chunks/|; s|$|.vcf.gz|" > vcf/$p/join.$c.txt
    bcftools concat -f vcf/$p/join.$c.txt -Oz -o vcf/$p/$c.vcf.gz.tmp
    mv vcf/$p/$c.vcf.gz.tmp vcf/$p/$c.vcf.gz
    bcftools index -t vcf/$p/$c.vcf.gz
    rm vcf/$p/join.$c.txt
    touch vcf/$p/$c.done
  done
  exit 0
fi
r=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" vcf/$p/regions.txt)
o=vcf/$p/chunks/$(echo $r | tr ':-' '__')
mkdir -p vcf/$p/chunks
[ -f $o.done ] && exit 0
ls bam/$p/*.bam > $o.bams.txt
bcftools mpileup -f $FA -r $r -b $o.bams.txt -q 20 -Q 20 -d 1000 -a AD,DP -Ou --threads 2 \
  | bcftools call -mv -Ou \
  | bcftools view -v snps -m2 -M2 -i 'QUAL>=20' -Oz -o $o.vcf.gz.tmp
mv $o.vcf.gz.tmp $o.vcf.gz
rm $o.bams.txt
touch $o.done
