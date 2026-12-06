#!/usr/bin/env python3
"""Pairwise relatedness of the eight HiFi fish from their DeepVariant calls.

  02.13-relatedness.py scan    <dv_dir> <chrom> <out_dir>
  02.13-relatedness.py combine <out_dir> <reference_name> <fai>

Sites and read counts are taken exactly as in the SNV scan (02.6): single-base
substitutions passing DeepVariant's filter in at least one fish, allele depths
from each fish's record, or the gVCF reference-block depth where it has none.
Only sites with MIN_FISH_READS (default 2) or more reads in every fish are used.

Depth runs from 3.8x to 15.6x, so genotypes are not trusted. Instead, for each
pair of fish the script takes the chance that one read drawn from each differs,

    m_ij = p_i (1 - p_j) + p_j (1 - p_i),   p = variant reads / reads,

and for a fish with itself the chance that two different reads differ,
2 a (n - a) / (n (n - 1)). Neither depends on depth. For two fish with kinship
k the expected value is (1 - k) times that of an unrelated pair from the same
population: 0.75 for full sibs, 0.875 for half sibs.

scan writes, in <out_dir>:
  counts.<chrom>.npz   pos, alt, tot (sites x fish) for the sites used
  pairs.<chrom>.tsv    sites and summed mismatch per pair, per 1 Mb window
combine writes relatedness_pairs.<ref>.tsv (one row per pair, genome-wide and
the spread over chromosomes) and relatedness_windows_1Mb.<ref>.tsv.
"""
import bisect
import itertools
import os
import subprocess
import sys

import numpy as np

LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
ALL = LEAN + SISC
PAIRS = list(itertools.combinations_with_replacement(range(len(ALL)), 2))
MIN_FISH = int(os.environ.get("MIN_FISH_READS", "2"))
WIN = 1_000_000


def tabix(path, chrom):
    p = subprocess.Popen(["tabix", path, chrom], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait() != 0:
        sys.exit(f"tabix failed on {path} {chrom}")


def load(dv_dir, chrom):
    """Sites, and variant and total reads per fish, as in 02.6-snv-ecotype-scan.py."""
    recs, blocks, sites = {}, {}, set()
    for s in ALL:
        r = {}
        for line in tabix(f"{dv_dir}/{s}.vcf.gz", chrom):
            f = line.rstrip("\n").split("\t")
            keys = f[8].split(":")
            if "AD" not in keys:
                continue
            try:
                ad = [int(x) for x in f[9].split(":")[keys.index("AD")].split(",")]
            except ValueError:
                continue
            pos, ref, alts = int(f[1]), f[3], f[4].split(",")
            r[pos] = (ref, alts, ad)
            if f[6] == "PASS" and len(ref) == 1:
                for a in alts:
                    if len(a) == 1 and a in "ACGT":
                        sites.add((pos, ref, a))
        recs[s] = r
        st, en, dp = [], [], []
        for line in tabix(f"{dv_dir}/{s}.g.vcf.gz", chrom):
            f = line.split("\t", 10)
            if f[4] != "<*>":
                continue
            keys = f[8].split(":")
            try:
                d = int(f[9].split(":")[keys.index("MIN_DP")])
            except ValueError:
                continue
            st.append(int(f[1]))
            en.append(int(f[7].split("END=")[1].split(";")[0]))
            dp.append(d)
        blocks[s] = (st, en, dp)
    sites = sorted(sites)
    n = len(sites)
    alt = np.zeros((n, len(ALL)), dtype=np.int32)
    tot = np.zeros((n, len(ALL)), dtype=np.int32)
    for j, s in enumerate(ALL):
        st, en, dp = blocks[s]
        r = recs[s]
        for i, (pos, ref, a) in enumerate(sites):
            rec = r.get(pos)
            if rec is not None:
                tot[i, j] = sum(rec[2])
                if rec[0] == ref and a in rec[1]:
                    k = rec[1].index(a) + 1
                    if k < len(rec[2]):
                        alt[i, j] = rec[2][k]
            else:
                b = bisect.bisect_right(st, pos) - 1
                if b >= 0 and en[b] >= pos:
                    tot[i, j] = dp[b]
    return np.array([x[0] for x in sites], dtype=np.int64), alt, tot


def mismatch(alt, tot):
    """Sites x pairs: chance that one read from each fish differs (two reads of one fish on the diagonal)."""
    a, n = alt.astype(float), tot.astype(float)
    p = a / n
    out = np.empty((len(a), len(PAIRS)))
    for k, (i, j) in enumerate(PAIRS):
        if i == j:
            out[:, k] = 2 * a[:, i] * (n[:, i] - a[:, i]) / (n[:, i] * (n[:, i] - 1))
        else:
            out[:, k] = p[:, i] * (1 - p[:, j]) + p[:, j] * (1 - p[:, i])
    return out


def scan(dv_dir, chrom, out):
    pos, alt, tot = load(dv_dir, chrom)
    keep = (tot >= max(MIN_FISH, 2)).all(1)
    pos, alt, tot = pos[keep], alt[keep], tot[keep]
    np.savez_compressed(f"{out}/counts.{chrom}.npz", pos=pos, alt=alt.astype(np.int16), tot=tot.astype(np.int16),
                        fish=np.array(ALL))
    m = mismatch(alt, tot)
    w = pos // WIN
    with open(f"{out}/pairs.{chrom}.tsv", "w") as o:
        o.write("chrom\tstart\tsites\t" + "\t".join(f"{ALL[i]}:{ALL[j]}" for i, j in PAIRS) + "\n")
        for k in range(int(w.max()) + 1 if len(pos) else 0):
            s = w == k
            o.write(f"{chrom}\t{k * WIN}\t{int(s.sum())}\t" + "\t".join(f"{x:.3f}" for x in m[s].sum(0)) + "\n")
    open(f"{out}/{chrom}.done", "w").close()


def combine(out, ref, fai):
    chroms = [l.split("\t")[0] for l in open(fai)]
    chroms = [c for c in chroms if os.path.exists(f"{out}/{c}.done")]
    names, per = None, []
    with open(f"{out}/relatedness_windows_1Mb.{ref}.tsv", "w") as o:
        for c in chroms:
            lines = open(f"{out}/pairs.{c}.tsv").readlines()
            if names is None:
                names = lines[0].rstrip("\n").split("\t")[3:]
                o.write(lines[0])
            o.writelines(lines[1:])
            x = np.array([[float(v) for v in l.split("\t")[2:]] for l in lines[1:]])
            per.append(x.sum(0))
    per = np.array(per)                        # chromosomes x (sites, pairs...)
    rate = per[:, 1:].sum(0) / per[:, 0].sum()
    by_chrom = per[:, 1:] / per[:, :1]
    eco = {s: "lean" for s in LEAN} | {s: "siscowet" for s in SISC}
    with open(f"{out}/relatedness_pairs.{ref}.tsv", "w") as o:
        o.write("reference\tfish_a\tfish_b\tcomparison\tsites\tmismatch\tmismatch_chrom_min\tmismatch_chrom_max\n")
        for k, nm in enumerate(names):
            a, b = nm.split(":")
            kind = "self" if a == b else (f"within {eco[a]}" if eco[a] == eco[b] else "between ecotypes")
            o.write(f"{ref}\t{a}\t{b}\t{kind}\t{int(per[:, 0].sum())}\t{rate[k]:.5f}\t{by_chrom[:, k].min():.5f}\t{by_chrom[:, k].max():.5f}\n")


if __name__ == "__main__":
    if sys.argv[1] == "scan":
        os.makedirs(sys.argv[4], exist_ok=True)
        scan(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "combine":
        combine(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        sys.exit(__doc__)
