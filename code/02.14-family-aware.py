#!/usr/bin/env python3
"""Ecotype tests that respect the families among the eight HiFi fish.

  02.14-family-aware.py snv  <relatedness_dir> <fai> <out_dir>
  02.14-family-aware.py meth <meth_scan_dir>   <fai> <out_dir>

The parentage results (metadata/hifi_crosses.tsv) and 02.13-relatedness.py put
the fish in four families:

  siscowet  bc2071, bc2072, bc2096   full sibs
  siscowet  bc2073                   unrelated to them
  lean      bc2041, bc2069           full sibs
  lean      bc2068, bc2070           maternal half sibs

So the 35 splits of 02.6 and 02.8 are not exchangeable: most of them break up
sibs. The test here uses fish that share no parent. Differences are found
between the siscowet sib trio and one lean family (discovery), then read in the
three fish left out: the unrelated siscowet and the two leans of the other
family. If lean and siscowet differ, bc2073 should side with the trio and the
held-out leans should not. If the differences belong to the trio's family, all
three held-out fish should look alike. Both lean families take a turn as the
discovery family.

snv   reads counts.<chrom>.npz from 02.13 (sites with >= 2 reads in every
      fish). Discovery sites: >= 8 reads in each discovery group and variant
      read fractions differing by >= 0.9. For each held-out fish, the share of
      its reads at those sites that carry the trio's allele.
meth  reads meth.<chrom>.npz from 02.8 (1 kb windows usable in all eight
      fish). Discovery windows: the two groups do not overlap and their means
      differ by >= 0.25. For each held-out fish, where it lies between the
      lean family (0) and the trio (1). Also counts windows that separate the
      three males from the five females, against all 56 ways to pick three fish.
"""
import itertools
import os
import sys

import numpy as np

FISH = ["bc2041", "bc2068", "bc2069", "bc2070", "bc2071", "bc2072", "bc2073", "bc2096"]
ECO = dict(zip(FISH, ["lean"] * 4 + ["siscowet"] * 4))
TRIO = ["bc2071", "bc2072", "bc2096"]
DESIGNS = [("lean full sibs", ["bc2041", "bc2069"]), ("lean half sibs", ["bc2068", "bc2070"])]
MALES = ["bc2068", "bc2069", "bc2071"]          # reads on the sdY contig; agrees with the hatchery record
MIN_READS, NEAR, WIN = 8, 0.9, 1_000_000
M_READS, M_CPG, M_DIFF = 10, 3, 0.25


def ix(names):
    return [FISH.index(x) for x in names]


def chroms(fai, d, pattern):
    return [c for c in (l.split("\t")[0] for l in open(fai)) if os.path.exists(f"{d}/{pattern.format(c)}")]


def snv(src, fai, out):
    tot_rows, win_rows = {}, []
    for c in chroms(fai, src, "counts.{}.npz"):
        z = np.load(f"{src}/counts.{c}.npz")
        assert list(z["fish"]) == FISH
        pos, alt, tot = z["pos"], z["alt"].astype(np.int64), z["tot"].astype(np.int64)
        for name, fam in DESIGNS:
            a, b = ix(TRIO), ix(fam)
            an, bn = tot[:, a].sum(1), tot[:, b].sum(1)
            ok = (an >= MIN_READS) & (bn >= MIN_READS)
            d = np.zeros(len(pos))
            d[ok] = alt[ok][:, a].sum(1) / an[ok] - alt[ok][:, b].sum(1) / bn[ok]
            hit = ok & (np.abs(d) >= NEAR)
            trio_alt = d > 0                     # which allele the trio carries
            held = [f for f in FISH if f not in TRIO + fam]
            w = pos // WIN
            for f in held:
                j = FISH.index(f)
                same = np.where(trio_alt, alt[:, j], tot[:, j] - alt[:, j])
                x = tot_rows.setdefault((name, f), [0, 0, 0, 0])
                x[0] += int(ok.sum()); x[1] += int(hit.sum())
                x[2] += int(same[hit].sum()); x[3] += int(tot[hit, j].sum())
            for k in np.unique(w[hit]):
                m = hit & (w == k)
                row = [c, k * WIN, name, int(m.sum())]
                for f in held:
                    j = FISH.index(f)
                    same = np.where(trio_alt, alt[:, j], tot[:, j] - alt[:, j])
                    row += [f, f"{same[m].sum() / tot[m, j].sum():.3f}"]
                win_rows.append(row)
    with open(f"{out}/family_snv_heldout.tsv", "w") as o:
        o.write("discovery\ttestable\tdiscovery_sites\theld_out_fish\tecotype\treads\ttrio_allele_reads\ttrio_allele_share\n")
        for (name, f), (t, n, s, r) in tot_rows.items():
            o.write(f"siscowet sib trio v {name}\t{t}\t{n}\t{f}\t{ECO[f]}\t{r}\t{s}\t{s / r:.3f}\n")
    with open(f"{out}/family_snv_heldout_windows_1Mb.tsv", "w") as o:
        o.write("chrom\tstart\tdiscovery\tdiscovery_sites\tfish_1\tshare_1\tfish_2\tshare_2\tfish_3\tshare_3\n")
        for r in win_rows:
            o.write("\t".join(str(x) for x in r) + "\n")


def meth(src, fai, out):
    held_vals = {}
    sex_counts = {g: 0 for g in itertools.combinations(FISH, 3)}
    testable = 0
    for c in chroms(fai, src, "meth.{}.npz"):
        z = np.load(f"{src}/meth.{c}.npz")
        valid, mod, ncpg = z["valid"], z["mod"], z["ncpg"]
        ok = ((valid >= M_READS) & (ncpg >= M_CPG)).all(1)
        f = mod[ok] / valid[ok]
        testable += len(f)
        for name, fam in DESIGNS:
            A, B = f[:, ix(TRIO)], f[:, ix(fam)]
            d = A.mean(1) - B.mean(1)
            hit = ((A.min(1) > B.max(1)) | (B.min(1) > A.max(1))) & (np.abs(d) >= M_DIFF)
            for h in (x for x in FISH if x not in TRIO + fam):
                held_vals.setdefault((name, h), []).append((f[hit, FISH.index(h)] - B.mean(1)[hit]) / d[hit])
        for g in sex_counts:
            a = np.array([x in g for x in FISH])
            A, B = f[:, a], f[:, ~a]
            hit = ((A.min(1) > B.max(1)) | (B.min(1) > A.max(1))) & (np.abs(A.mean(1) - B.mean(1)) >= M_DIFF)
            sex_counts[g] += int(hit.sum())
    with open(f"{out}/family_meth_heldout.tsv", "w") as o:
        o.write("discovery\ttestable_windows\tdiscovery_windows\theld_out_fish\tecotype\tmedian_position\tmean_position\tshare_nearer_trio\n")
        for (name, h), v in held_vals.items():
            v = np.concatenate(v)
            o.write(f"siscowet sib trio v {name}\t{testable}\t{len(v)}\t{h}\t{ECO[h]}\t{np.median(v):.3f}\t{v.mean():.3f}\t{(v > 0.5).mean():.3f}\n")
    ranked = sorted(sex_counts.items(), key=lambda kv: -kv[1])
    with open(f"{out}/meth_splits_3v5.tsv", "w") as o:
        o.write("rank\tgroup_of_three\ttestable_windows\tdmw\tnote\n")
        for r, (g, n) in enumerate(ranked, 1):
            note = "the three males" if set(g) == set(MALES) else "siscowet sib trio" if set(g) == set(TRIO) else ""
            o.write(f"{r}\t{','.join(g)}\t{testable}\t{n}\t{note}\n")


if __name__ == "__main__":
    if len(sys.argv) != 5 or sys.argv[1] not in ("snv", "meth"):
        sys.exit(__doc__)
    os.makedirs(sys.argv[4], exist_ok=True)
    {"snv": snv, "meth": meth}[sys.argv[1]](*sys.argv[2:])
