#!/bin/bash
# Phase 3: SNV ecotype scans (02.6) that use the six public whole genomes.
#   wgs3v3   the public fish alone, 3 lean v 3 siscowet (10 splits) - an
#            independent replicate of the HiFi 4 v 4 scan
#   all7v7   HiFi and public fish together, 7 v 7 (1,716 splits)
# Both ask for 2 or more reads in every fish. Run on raven after 03.12.
set -euo pipefail
cd /home/shared/16TB_HDD_01/sr320/nama-cush
G=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout/data/GCF_016432855.1_SaNama_1.0_genomic.fa.fai
D=phase2/deepvariant_all/SaNama_1.0; mkdir -p $D
ln -sf $PWD/phase2/deepvariant/SaNama_1.0/bc20*.vcf.gz* $PWD/phase2/deepvariant_wgs/SaNama_1.0/LS*.vcf.gz* $D/
export MIN_FISH_READS=2
run() {  # name
  O=phase2/snv_scan_$1/SaNama_1.0; mkdir -p $O
  grep "^NC_0523" $G | cut -f1 | xargs -P 6 -I{} sh -c "[ -f $O/{}.done ] || python3 scripts/02.6-snv-ecotype-scan.py scan $D {} $O"
  python3 scripts/02.6-snv-ecotype-scan.py combine $O SaNama_1.0 $G
  touch $O/all.done
}
LEAN_FISH=LS01,LS02,LS07 SISC_FISH=LS05,LS08,LS09 run wgs3v3
LEAN_FISH=bc2041,bc2068,bc2069,bc2070,LS01,LS02,LS07 SISC_FISH=bc2071,bc2072,bc2073,bc2096,LS05,LS08,LS09 run all7v7
