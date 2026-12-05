#!/usr/bin/env python3
"""Summarise the Sniffles2 joint SV calls for one reference.

Usage: 02.4-sv-summary.py <sv_dir> <reference_name> <out_dir>

<sv_dir> holds joint.vcf.gz and <sample>.vcf.gz from 02.2-sv-sniffles.sh.
Writes to <out_dir>:
  sv_per_fish.<ref>.tsv   calls per fish by type, from each fish's own VCF
  sv_ecotype.<ref>.tsv    every joint site with pooled read support per ecotype
                          (DR = reads for the reference allele, DV = for the SV)
  sv_summary.<ref>.tsv    counts: sites, testable sites, differentiated sites
  sv_splits.<ref>.tsv     near-fixed count for each of the 35 ways to split the
                          eight fish 4 v 4; the true ecotype split is marked

Per-fish genotypes are weak at 4-16x, so ecotypes are compared on reads pooled
over the four fish of each. A site is "testable" with >= MIN_READS reads in
each ecotype, and "near-fixed" when the SV read fraction differs by >= 0.9.
"""
import collections
import gzip
import itertools
import re
import sys

LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
MIN_READS = 8

sv_dir, ref, out = sys.argv[1:4]


def info(s, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", s)
    return m.group(1) if m else ""


# per fish, own calls
types = ["DEL", "INS", "DUP", "INV", "BND"]
with open(f"{out}/sv_per_fish.{ref}.tsv", "w") as o:
    o.write("sample\tecotype\treference\ttotal\t" + "\t".join(types) + "\n")
    for s in LEAN + SISC:
        c = collections.Counter()
        for line in gzip.open(f"{sv_dir}/{s}.vcf.gz", "rt"):
            if line[0] != "#":
                c[info(line.split("\t", 8)[7], "SVTYPE")] += 1
        o.write(f"{s}\t{'lean' if s in LEAN else 'siscowet'}\t{ref}\t{sum(c.values())}\t"
                + "\t".join(str(c[t]) for t in types) + "\n")

# joint sites, pooled support
ALL = LEAN + SISC
SPLITS = [g for g in itertools.combinations(ALL, 4) if ALL[0] in g]   # 35 unordered splits
split_n = collections.Counter()
n = collections.Counter()
bytype = collections.Counter()
with open(f"{out}/sv_ecotype.{ref}.tsv", "w") as o:
    o.write("chrom\tpos\tend\tsvtype\tsvlen\tlean_sv\tlean_reads\tsisc_sv\tsisc_reads\tdiff\n")
    for line in gzip.open(f"{sv_dir}/joint.vcf.gz", "rt"):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line[0] == "#":
            names = f[9:]
            continue
        t = info(f[7], "SVTYPE")
        n["sites"] += 1
        bytype[t] += 1
        k = f[8].split(":")
        iR, iV = k.index("DR"), k.index("DV")
        tot = {"L": [0, 0], "S": [0, 0]}
        per = {}
        for name, g in zip(names, f[9:]):
            g = g.split(":")
            try:
                r, v = int(g[iR]), int(g[iV])
            except (ValueError, IndexError):
                continue
            per[name] = (v, r + v)
            e = tot["L" if name in LEAN else "S"]
            e[0] += v
            e[1] += r + v
        for g in SPLITS:
            av = sum(per.get(x, (0, 0))[0] for x in g)
            an = sum(per.get(x, (0, 0))[1] for x in g)
            bv = sum(v for x, (v, _) in per.items() if x not in g)
            bn = sum(t_ for x, (_, t_) in per.items() if x not in g)
            if an >= MIN_READS and bn >= MIN_READS and abs(av / an - bv / bn) >= 0.9:
                split_n[g] += 1
        (lv, ln), (sv, sn) = tot["L"], tot["S"]
        if ln < MIN_READS or sn < MIN_READS:
            continue
        n["testable"] += 1
        d = sv / sn - lv / ln
        if abs(d) >= 0.9:
            n["near_fixed"] += 1
            n["near_fixed_siscowet" if d > 0 else "near_fixed_lean"] += 1
        if abs(d) >= 0.5:
            o.write(f"{f[0]}\t{f[1]}\t{info(f[7], 'END')}\t{t}\t{info(f[7], 'SVLEN')}\t{lv}\t{ln}\t{sv}\t{sn}\t{d:.3f}\n")

with open(f"{out}/sv_summary.{ref}.tsv", "w") as o:
    o.write("reference\tmetric\tvalue\n")
    for k in ["sites", "testable", "near_fixed", "near_fixed_siscowet", "near_fixed_lean"]:
        o.write(f"{ref}\t{k}\t{n[k]}\n")
    for t in types:
        o.write(f"{ref}\tsites_{t}\t{bytype[t]}\n")

with open(f"{out}/sv_splits.{ref}.tsv", "w") as o:
    o.write("reference\tgroup_a\tnear_fixed\tis_ecotype_split\n")
    for g in sorted(SPLITS, key=lambda g: -split_n[g]):
        o.write(f"{ref}\t{','.join(g)}\t{split_n[g]}\t{int(set(g) == set(LEAN))}\n")
