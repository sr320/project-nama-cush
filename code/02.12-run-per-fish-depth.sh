#!/bin/bash
# Rerun the SNV scan (02.6) on both references asking for reads in every fish
# at each site, e.g.  bash 02.12-run-per-fish-depth.sh 2
# Run on raven. Output: phase2/snv_scan_perfish<n>/<REF>/
set -euo pipefail
export MIN_FISH_READS=${1:?minimum reads per fish}
cd /home/shared/16TB_HDD_01/sr320/nama-cush
G=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout/data/GCF_016432855.1_SaNama_1.0_genomic.fa.fai
B=phase2/snv_scan/siscowet_prepurge          # batch.*.txt and contigs.fai of the first scan
T=phase2/snv_scan_perfish$MIN_FISH_READS
O=$T/SaNama_1.0; mkdir -p $O
grep "^NC_0523" $G | cut -f1 | xargs -P 6 -I{} sh -c "[ -f $O/{}.done ] || python3 scripts/02.6-snv-ecotype-scan.py scan phase2/deepvariant/SaNama_1.0 {} $O"
python3 scripts/02.6-snv-ecotype-scan.py combine $O SaNama_1.0 $G
touch $O/all.done
O=$T/siscowet_prepurge; mkdir -p $O
ls $B/batch.*.txt | xargs -P 6 -I{} python3 scripts/02.6-snv-ecotype-scan.py scan phase2/deepvariant/siscowet_prepurge @{} $O
python3 scripts/02.6-snv-ecotype-scan.py combine $O siscowet_prepurge $B/contigs.fai
touch $O/all.done
