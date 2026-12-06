#!/usr/bin/env python3
"""Lean v siscowet scan of the per-fish DeepVariant calls, one sequence at a time.

  02.6-snv-ecotype-scan.py scan    <dv_dir> <chrom | @file_of_names> <out_dir>
  02.6-snv-ecotype-scan.py combine <out_dir> <reference_name> <fai>

<dv_dir> holds <fish>.vcf.gz and <fish>.g.vcf.gz from 02.5-deepvariant-collect.sh.

Sites are single-base substitutions that pass DeepVariant's filter in at least
one fish. Each fish was called on its own, so a fish with no record at a site
is given the depth of its gVCF reference block there (MIN_DP) and no variant
reads; a fish with a record gives its allele depths, whatever its filter.
Reads are then pooled over the four fish of each group, as in the chr1 scan
(01.2) and the SV summary (02.4): a site is testable with >= MIN_READS reads in
each group and near-fixed when the variant read fraction differs by >= 0.9.
The same count is made for all 35 ways of splitting the eight fish 4 v 4.
Set DROP_FISH=<fish>[,<fish>] in the environment to leave fish out, and
MIN_FISH_READS=<n> to require n reads in every fish at a site.

scan writes, in <out_dir>:
  sites.<chrom>.tsv    near-fixed sites for the ecotype split
  windows.<chrom>.tsv  testable and near-fixed sites per 1 Mb window
  splits.<chrom>.tsv   testable and near-fixed sites for each of the 35 splits
combine joins them over sequences and adds snv_scan_chrom.<ref>.tsv and
snv_scan_summary.<ref>.tsv.
"""
import bisect
import glob
import itertools
import os
import subprocess
import sys

import numpy as np

LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
# LEAN_FISH / SISC_FISH (environment, comma separated) replace the two groups,
# e.g. to scan the public whole genomes or them and the HiFi fish together.
if os.environ.get("LEAN_FISH"):
    LEAN = os.environ["LEAN_FISH"].split(",")
    SISC = os.environ["SISC_FISH"].split(",")
# DROP_FISH=bc2073 (environment) leaves fish out. With seven fish the groups are
# 4 v 3 and there are again 35 splits (every choice of four).
DROP = [x for x in os.environ.get("DROP_FISH", "").split(",") if x]
LEAN = [x for x in LEAN if x not in DROP]
SISC = [x for x in SISC if x not in DROP]
ALL = LEAN + SISC
SPLITS = [g for g in itertools.combinations(ALL, len(LEAN))
          if len(LEAN) != len(SISC) or ALL[0] in g]                    # 35 for 4 v 4 and for 4 v 3
MIN_READS = 8
# MIN_FISH_READS=2 (environment) also asks for that many reads in every fish, so
# a group cannot be carried by one fish (as in the satellite arrays of the
# siscowet assembly, where two fish hold nearly all the reads). Default 0: off.
MIN_FISH = int(os.environ.get("MIN_FISH_READS", "0"))
NEAR = 0.9
WIN = 1_000_000


def tabix(path, chrom):
    p = subprocess.Popen(["tabix", path, chrom], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait() != 0:
        sys.exit(f"tabix failed on {path} {chrom}")


def scan(dv_dir, chrom, out):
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

    pos = np.array([x[0] for x in sites], dtype=np.int64)
    every = (tot >= MIN_FISH).all(1)
    with open(f"{out}/splits.{chrom}.tsv", "w") as o:
        o.write("chrom\tgroup_a\ttestable\tnear_fixed\tis_ecotype_split\n")
        for g in SPLITS:
            a = np.array([x in g for x in ALL])
            an, bn = tot[:, a].sum(1), tot[:, ~a].sum(1)
            ok = (an >= MIN_READS) & (bn >= MIN_READS) & every
            d = np.zeros(n)
            d[ok] = alt[ok][:, a].sum(1) / an[ok] - alt[ok][:, ~a].sum(1) / bn[ok]
            near = ok & (np.abs(d) >= NEAR)
            o.write(f"{chrom}\t{','.join(g)}\t{int(ok.sum())}\t{int(near.sum())}\t{int(set(g) == set(LEAN))}\n")
            if set(g) == set(LEAN):
                eco = (ok, near, -d, alt[:, a].sum(1), an, alt[:, ~a].sum(1), bn)   # d as siscowet - lean
    ok, near, d, la, ln, sa, sn = eco
    with open(f"{out}/sites.{chrom}.tsv", "w") as o:
        o.write("chrom\tpos\tref\talt\tlean_alt\tlean_reads\tsisc_alt\tsisc_reads\tdiff\n")
        for i in np.flatnonzero(near):
            p, ref, a = sites[i]
            o.write(f"{chrom}\t{p}\t{ref}\t{a}\t{la[i]}\t{ln[i]}\t{sa[i]}\t{sn[i]}\t{d[i]:.3f}\n")
    w = pos // WIN
    with open(f"{out}/windows.{chrom}.tsv", "w") as o:
        o.write("chrom\tstart\tend\tsites\ttestable\tnear_fixed\tnear_fixed_siscowet_allele\tnear_fixed_lean_allele\n")
        for k in range(int(w.max()) + 1 if n else 0):
            m = w == k
            o.write(f"{chrom}\t{k * WIN}\t{(k + 1) * WIN}\t{int(m.sum())}\t{int((m & ok).sum())}\t{int((m & near).sum())}"
                    f"\t{int((m & near & (d > 0)).sum())}\t{int((m & near & (d < 0)).sum())}\n")
    open(f"{out}/{chrom}.done", "w").close()


def combine(out, ref, fai):
    order = [l.split("\t")[0] for l in open(fai)]
    chroms = [c for c in order if os.path.exists(f"{out}/{c}.done")]
    for kind, name in (("sites", "snv_scan_near_fixed"), ("windows", "snv_scan_windows_1Mb")):
        with open(f"{out}/{name}.{ref}.tsv", "w") as o:
            for i, c in enumerate(chroms):
                lines = open(f"{out}/{kind}.{c}.tsv").readlines()
                o.writelines(lines if i == 0 else lines[1:])
    per = {}          # chrom -> list of (group, testable, near, is_eco)
    for c in chroms:
        rows = [l.rstrip("\n").split("\t") for l in open(f"{out}/splits.{c}.tsv")][1:]
        per[c] = [(r[1], int(r[2]), int(r[3]), int(r[4])) for r in rows]
    tot = {}
    for c in chroms:
        for g, t, nf, e in per[c]:
            x = tot.setdefault(g, [0, 0, e])
            x[0] += t
            x[1] += nf
    with open(f"{out}/snv_scan_splits.{ref}.tsv", "w") as o:
        o.write("reference\tgroup_a\ttestable\tnear_fixed\tis_ecotype_split\n")
        for g, (t, nf, e) in sorted(tot.items(), key=lambda kv: -kv[1][1]):
            o.write(f"{ref}\t{g}\t{t}\t{nf}\t{e}\n")
    with open(f"{out}/snv_scan_chrom.{ref}.tsv", "w") as o:
        o.write("reference\tchrom\ttestable\tnear_fixed\tnear_fixed_per_100k_testable\tbest_other_split\tmedian_other_split\trank_of_ecotype_split\n")
        for c in chroms:
            eco = [r for r in per[c] if r[3]][0]
            others = sorted((r[2] for r in per[c] if not r[3]), reverse=True)
            rank = 1 + sum(x > eco[2] for x in others)
            rate = 1e5 * eco[2] / eco[1] if eco[1] else 0
            o.write(f"{ref}\t{c}\t{eco[1]}\t{eco[2]}\t{rate:.1f}\t{others[0]}\t{int(np.median(others))}\t{rank}\n")
    eco = [v for v in tot.values() if v[2]][0]
    others = sorted((v[1] for v in tot.values() if not v[2]), reverse=True)
    with open(f"{out}/snv_scan_summary.{ref}.tsv", "w") as o:
        o.write("reference\tmetric\tvalue\n")
        for k, v in (("sequences", len(chroms)), ("testable", eco[0]), ("near_fixed", eco[1]),
                     ("best_other_split", others[0]), ("median_other_split", int(np.median(others))),
                     ("rank_of_ecotype_split", 1 + sum(x > eco[1] for x in others))):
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
