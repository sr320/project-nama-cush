#!/bin/bash
# Methylation ecotype comparison on the pre-purge siscowet assembly: contigs over 10 kb in six batches, then combine
cd /home/shared/16TB_HDD_01/sr320/nama-cush
S=phase2/snv_scan/siscowet_prepurge
O=phase2/meth_scan/siscowet_prepurge
mkdir -p $O
ls $S/batch.*.txt | xargs -P 6 -I{} python3 scripts/02.8-methylation-ecotype.py scan phase2/methylation/siscowet_prepurge @{} $O
python3 scripts/02.8-methylation-ecotype.py combine $O siscowet_prepurge $S/contigs.fai
touch $O/all.done
