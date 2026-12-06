#!/usr/bin/env python3
"""Does sequencing depth drive the methylation splits?

  02.11-methylation-depth-test.py <meth_scan_dir> <fai> <reference_name> <out.tsv>

Reads the per-window counts saved by 02.8 (meth.<chrom>.npz) and repeats the
35-split comparison of 02.8 in four settings:

  all8            the eight fish as sequenced (reproduces 02.8)
  all8_equal      every fish thinned to the read count of the shallowest
  no_bc2069       the shallowest fish left out, as sequenced (3 lean v 4 siscowet)
  no_bc2069_equal the other seven thinned to the shallowest of them

Thinning works on the window counts: a fish keeps each of its CpG read
observations with probability p (its share needed to match the shallowest fish),
and the methylated ones among those kept are drawn without replacement. Whole
reads are not removed, and the count of CpGs covered in a window is left as it
was, so thinning is a little kinder than real shallow sequencing would be.
Thinned settings are run with three seeds.

For every setting the table also gives the Spearman correlation, over the 35
splits, between the number of differing windows and the gap in mean depth
between the two groups. A strong correlation means depth decides which splits
score high.
"""
import itertools
import os
import sys

import numpy as np

LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
EIGHT = LEAN + SISC
MIN_READS, MIN_CPG, MIN_DIFF = 10, 3, 0.25

scan_dir, fai, ref, out = sys.argv[1:5]
V, M, N = [], [], []
for line in open(fai):
    c = line.split("\t")[0]
    if os.path.exists(f"{scan_dir}/meth.{c}.npz"):
        z = np.load(f"{scan_dir}/meth.{c}.npz")
        V.append(z["valid"]); M.append(z["mod"]); N.append(z["ncpg"])
V, M, N = (np.concatenate(x).astype(np.int64) for x in (V, M, N))
keep = N.max(1) > 0
V, M, N = V[keep], M[keep], N[keep]


def rank(a):
    return np.argsort(np.argsort(a)).astype(float)


def run(drop, equal, seed):
    fish = [f for f in EIGHT if f not in drop]
    k = [EIGHT.index(f) for f in fish]
    v, m, n = V[:, k], M[:, k], N[:, k]
    if equal:
        rng = np.random.default_rng(seed)
        tot = v.sum(0)
        p = tot.min() / tot
        v2 = rng.binomial(v, p[None, :])
        m = rng.hypergeometric(m, v - m, v2)
        v = v2
    depth = v.sum(0) / v.sum(0).mean()
    usable = (v >= MIN_READS) & (n >= MIN_CPG)
    ok = usable.all(1)
    f = m[ok] / np.maximum(v[ok], 1)
    lean = [x for x in LEAN if x in fish]
    sisc = [x for x in SISC if x in fish]
    splits = [g for g in itertools.combinations(fish, len(lean)) if len(lean) != len(sisc) or fish[0] in g]
    res = []
    for g in splits:
        a = np.array([x in g for x in fish])
        A, B = f[:, a], f[:, ~a]
        d = A.mean(1) - B.mean(1)
        sep = (A.min(1) > B.max(1)) | (B.min(1) > A.max(1))
        res.append((int((sep & (np.abs(d) >= MIN_DIFF)).sum()), abs(depth[a].mean() - depth[~a].mean()), g))
    eco = [r for r in res if set(r[2]) == set(lean)][0]
    oth = sorted((r for r in res if r is not eco), key=lambda r: -r[0])
    cnt, gap = np.array([r[0] for r in res]), np.array([r[1] for r in res])
    rho = np.corrcoef(rank(cnt), rank(gap))[0, 1]
    return (len(fish), int(ok.sum()), eco[0], oth[0][0], ",".join(oth[0][2]), int(np.median([r[0] for r in oth])),
            1 + sum(r[0] > eco[0] for r in oth), f"{eco[1]:.2f}", f"{rho:.2f}",
            " ".join(f"{d:.2f}" for d in depth))


with open(out, "w") as o:
    o.write("reference\tsetting\tseed\tfish\ttestable\tecotype_dmw\tbest_other_dmw\tbest_other_split\tmedian_other_dmw\t"
            "rank_of_ecotype_split\tecotype_depth_gap\tspearman_dmw_v_depth_gap\trelative_depth_per_fish\n")
    for name, drop, equal, seeds in (("all8", [], False, [0]), ("all8_equal", [], True, [1, 2, 3]),
                                     ("no_bc2069", ["bc2069"], False, [0]),
                                     ("no_bc2069_equal", ["bc2069"], True, [1, 2, 3])):
        for s in seeds:
            o.write(f"{ref}\t{name}\t{s}\t" + "\t".join(map(str, run(drop, equal, s))) + "\n")
            o.flush()
