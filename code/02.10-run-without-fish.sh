#!/bin/bash
# Rerun the SNV scan (02.6) and the methylation comparison (02.8) on both
# references with one fish left out, e.g.  bash 02.10-run-without-fish.sh bc2073
# Seven fish give 4 v 3 groups and again 35 splits. Methylation reuses the
# per-window counts of the eight-fish scan (NPZ_FROM); the SNV scan reads the
# DeepVariant files again. Run on raven.
set -euo pipefail
export DROP_FISH=${1:?fish to leave out}
cd /home/shared/16TB_HDD_01/sr320/nama-cush
G=/home/shared/16TB_HDD_01/sr320/github/project-lake-trout/data/GCF_016432855.1_SaNama_1.0_genomic.fa.fai
B=phase2/snv_scan/siscowet_prepurge          # batch.*.txt and contigs.fai of the eight-fish scan
T=no_$DROP_FISH

# methylation
for REF in SaNama_1.0 siscowet_prepurge; do
  O=phase2/meth_scan_$T/$REF; mkdir -p $O
  export NPZ_FROM=phase2/meth_scan/$REF
  if [ $REF = SaNama_1.0 ]; then
    grep "^NC_0523" $G | cut -f1 | xargs -P 6 -I{} python3 scripts/02.8-methylation-ecotype.py scan - {} $O
    python3 scripts/02.8-methylation-ecotype.py combine $O $REF $G
  else
    ls $B/batch.*.txt | xargs -P 6 -I{} python3 scripts/02.8-methylation-ecotype.py scan - @{} $O
    python3 scripts/02.8-methylation-ecotype.py combine $O $REF $B/contigs.fai
  fi
  touch $O/all.done
done
unset NPZ_FROM

# SNVs
O=phase2/snv_scan_$T/SaNama_1.0; mkdir -p $O
grep "^NC_0523" $G | cut -f1 | xargs -P 6 -I{} sh -c "[ -f $O/{}.done ] || python3 scripts/02.6-snv-ecotype-scan.py scan phase2/deepvariant/SaNama_1.0 {} $O"
python3 scripts/02.6-snv-ecotype-scan.py combine $O SaNama_1.0 $G
touch $O/all.done
O=phase2/snv_scan_$T/siscowet_prepurge; mkdir -p $O
ls $B/batch.*.txt | xargs -P 6 -I{} python3 scripts/02.6-snv-ecotype-scan.py scan phase2/deepvariant/siscowet_prepurge @{} $O
python3 scripts/02.6-snv-ecotype-scan.py combine $O siscowet_prepurge $B/contigs.fai
touch $O/all.done
