#!/usr/bin/env python3
"""Lean v siscowet comparison of CpG methylation in 1 kb windows.

  02.8-methylation-ecotype.py scan    <meth_dir> <chrom | @file_of_names> <out_dir>
  02.8-methylation-ecotype.py combine <out_dir> <reference_name> <fai>

<meth_dir> holds <fish>.cpg.bed.gz from 02-methylation.sh (modkit pileup,
strands combined, one row per CpG: column 10 valid reads, column 12 methylated
reads). Reads whose base at the CpG does not match the reference are not in
the valid count, so a CpG lost to an SNV in a fish lowers its coverage and
does not look unmethylated.

Per fish and 1 kb window the methylated fraction is methylated reads over valid
reads, used when the fish has >= MIN_READS valid reads on >= MIN_CPG CpGs
there. A window is testable for a 4 v 4 split when every one of the eight fish
is usable. It is a differentially methylated window (DMW) when the group means
differ by >= MIN_DIFF and the groups do not overlap (every fish of one group is
above every fish of the other). The same count is made for all 35 splits; the
ecotype split is one of them. Each fish counts once, so the deep fish do not
dominate as they would with pooled reads.

scan writes meth.<chrom>.npz (per-window counts, kept for later use),
dmw.<chrom>.tsv and splits.<chrom>.tsv. combine joins them, merges touching
DMWs into regions, and writes the summary tables.
"""
import itertools
import os
import subprocess
import sys

import numpy as np

LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
EIGHT = LEAN + SISC                      # column order of meth.<chrom>.npz
# DROP_FISH=bc2073 (environment) leaves fish out; NPZ_FROM=<dir> reuses the
# per-window counts of an earlier scan instead of reading the bedMethyl again.
DROP = [x for x in os.environ.get("DROP_FISH", "").split(",") if x]
LEAN = [x for x in LEAN if x not in DROP]
SISC = [x for x in SISC if x not in DROP]
ALL = LEAN + SISC
KEEP = [EIGHT.index(x) for x in ALL]
SPLITS = [g for g in itertools.combinations(ALL, len(LEAN))
          if len(LEAN) != len(SISC) or ALL[0] in g]                    # 35 for 4 v 4 and for 4 v 3
WIN = 1000
MIN_READS = 10
MIN_CPG = 3
MIN_DIFF = 0.25


def scan(meth_dir, chrom, out):
    src = os.environ.get("NPZ_FROM")
    if src:
        z = np.load(f"{src}/meth.{chrom}.npz")
        valid, mod, ncpg = z["valid"][:, KEEP], z["mod"][:, KEEP], z["ncpg"][:, KEEP]
    else:
        cols = []
        for s in EIGHT:
            txt = subprocess.run(f"tabix {meth_dir}/{s}.cpg.bed.gz {chrom} | cut -f2,10,12", shell=True,
                                 capture_output=True, text=True, check=True).stdout
            cols.append(np.array(txt.split(), dtype=np.int64).reshape(-1, 3))
        nwin = max((int(a[:, 0].max()) for a in cols if len(a)), default=-1) // WIN + 1   # 0 for a contig with no CpG rows
        valid = np.zeros((nwin, 8), dtype=np.int32)
        mod = np.zeros((nwin, 8), dtype=np.int32)
        ncpg = np.zeros((nwin, 8), dtype=np.int32)
        for j, a in enumerate(cols):
            w = a[:, 0] // WIN
            np.add.at(valid[:, j], w, a[:, 1])
            np.add.at(mod[:, j], w, a[:, 2])
            np.add.at(ncpg[:, j], w, a[:, 1] > 0)
        np.savez_compressed(f"{out}/meth.{chrom}.npz", valid=valid, mod=mod, ncpg=ncpg)
        valid, mod, ncpg = valid[:, KEEP], mod[:, KEEP], ncpg[:, KEEP]

    usable = (valid >= MIN_READS) & (ncpg >= MIN_CPG)
    ok = usable.all(1)
    frac = np.where(usable, mod / np.maximum(valid, 1), np.nan)
    f = frac[ok]
    idx = np.flatnonzero(ok)
    with open(f"{out}/splits.{chrom}.tsv", "w") as o:
        o.write("chrom\tgroup_a\ttestable\tdmw\tis_ecotype_split\n")
        for g in SPLITS:
            a = np.array([x in g for x in ALL])
            A, B = f[:, a], f[:, ~a]
            d = A.mean(1) - B.mean(1)
            sep = (A.min(1) > B.max(1)) | (B.min(1) > A.max(1))
            hit = sep & (np.abs(d) >= MIN_DIFF)
            eco = set(g) == set(LEAN)
            o.write(f"{chrom}\t{','.join(g)}\t{len(f)}\t{int(hit.sum())}\t{int(eco)}\n")
            if eco:
                keep = (idx[hit], -d[hit])          # siscowet - lean
    with open(f"{out}/dmw.{chrom}.tsv", "w") as o:
        o.write("chrom\tstart\tend\tlean_mean\tsiscowet_mean\tdiff\t" + "\t".join(ALL) + "\tcpgs\n")
        for i, d in zip(*keep):
            o.write(f"{chrom}\t{i * WIN}\t{(i + 1) * WIN}\t{frac[i, :len(LEAN)].mean():.3f}\t{frac[i, len(LEAN):].mean():.3f}\t{d:.3f}\t"
                    + "\t".join(f"{x:.3f}" for x in frac[i]) + f"\t{int(ncpg[i].max())}\n")
    open(f"{out}/{chrom}.done", "w").close()


def combine(out, ref, fai):
    chroms = [l.split("\t")[0] for l in open(fai) if os.path.exists(f"{out}/{l.split(chr(9))[0]}.done")]
    rows, head = [], ""
    for c in chroms:
        lines = open(f"{out}/dmw.{c}.tsv").read().splitlines()
        head = lines[0]
        rows += [l.split("\t") for l in lines[1:]]
    with open(f"{out}/meth_dmw.{ref}.tsv", "w") as o:
        o.write(head + "\n")
        o.writelines("\t".join(r) + "\n" for r in rows)
    # merge DMWs that touch and point the same way
    regions = []
    for r in rows:
        c, s, e, d = r[0], int(r[1]), int(r[2]), float(r[5])
        if regions and regions[-1][0] == c and regions[-1][2] == s and (regions[-1][4][-1] > 0) == (d > 0):
            regions[-1][2] = e
            regions[-1][3] += 1
            regions[-1][4].append(d)
        else:
            regions.append([c, s, e, 1, [d]])
    with open(f"{out}/meth_dmr.{ref}.tsv", "w") as o:
        o.write("reference\tchrom\tstart\tend\twindows\tmean_diff_siscowet_minus_lean\n")
        for c, s, e, n, d in sorted(regions, key=lambda x: (-x[3], -abs(np.mean(x[4])))):
            o.write(f"{ref}\t{c}\t{s}\t{e}\t{n}\t{np.mean(d):.3f}\n")
    tot, per = {}, {}
    for c in chroms:
        for l in open(f"{out}/splits.{c}.tsv").read().splitlines()[1:]:
            _, g, t, n, e = l.split("\t")
            x = tot.setdefault(g, [0, 0, int(e)])
            x[0] += int(t)
            x[1] += int(n)
            per.setdefault(c, []).append((int(n), int(e), int(t)))
    with open(f"{out}/meth_splits.{ref}.tsv", "w") as o:
        o.write("reference\tgroup_a\ttestable\tdmw\tis_ecotype_split\n")
        for g, (t, n, e) in sorted(tot.items(), key=lambda kv: -kv[1][1]):
            o.write(f"{ref}\t{g}\t{t}\t{n}\t{e}\n")
    with open(f"{out}/meth_chrom.{ref}.tsv", "w") as o:
        o.write("reference\tchrom\ttestable\tdmw\tbest_other_split\tmedian_other_split\trank_of_ecotype_split\n")
        for c in chroms:
            eco = [x for x in per[c] if x[1]][0]
            oth = sorted((x[0] for x in per[c] if not x[1]), reverse=True)
            o.write(f"{ref}\t{c}\t{eco[2]}\t{eco[0]}\t{oth[0]}\t{int(np.median(oth))}\t{1 + sum(x > eco[0] for x in oth)}\n")
    eco = [v for v in tot.values() if v[2]][0]
    oth = sorted((v[1] for v in tot.values() if not v[2]), reverse=True)
    up = sum(float(r[5]) > 0 for r in rows)
    with open(f"{out}/meth_summary.{ref}.tsv", "w") as o:
        o.write("reference\tmetric\tvalue\n")
        for k, v in (("sequences", len(chroms)), ("testable_windows", eco[0]), ("dmw", eco[1]),
                     ("dmw_higher_in_siscowet", up), ("dmw_higher_in_lean", len(rows) - up),
                     ("dmr_regions", len(regions)), ("dmr_regions_2plus_windows", sum(r[3] >= 2 for r in regions)),
                     ("best_other_split", oth[0]), ("median_other_split", int(np.median(oth))),
                     ("rank_of_ecotype_split", 1 + sum(x > eco[1] for x in oth))):
            o.write(f"{ref}\t{k}\t{v}\n")


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        os.makedirs(sys.argv[4], exist_ok=True)
        if sys.argv[3].startswith("@"):        # a file of sequence names, for assemblies of many contigs
            for c in open(sys.argv[3][1:]).read().split():
                if not os.path.exists(f"{sys.argv[4]}/{c}.done"):
                    scan(sys.argv[2], c, sys.argv[4])
        else:
            scan(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "combine":
        combine(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        sys.exit(__doc__)
