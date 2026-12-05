#!/usr/bin/env python3
"""Allele-frequency difference between lean and siscowet along a chromosome, from pooled read counts.

Input: multi-sample VCF from bcftools mpileup/call with FORMAT/AD (8 HiFi fish), called
with --ignore-RG so that each BAM is one sample (see 02.1-snv-mpileup.sh).
For each biallelic SNV with >= MIN_READS reads per ecotype, the alternate-allele frequency
in each ecotype is taken from reads pooled over its four fish (depth is too low and too
uneven for per-fish genotypes). Output per window: number of SNVs, mean |AF difference|,
count of near-fixed differences (|dAF| >= 0.9), and SNV density.
Usage: 01.2-ecotype-differentiation.py <vcf.gz> <window_bp> > windows.tsv
"""
import gzip, sys
LEAN = {"bc2041", "bc2068", "bc2069", "bc2070"}
MIN_READS = 8
win = int(sys.argv[2]); agg = {}
for line in gzip.open(sys.argv[1], "rt"):
    if line.startswith("##"): continue
    f = line.rstrip().split("\t")
    if line.startswith("#"):
        names = [n.split("/")[-1].split(".")[0].removeprefix("s-") for n in f[9:]]
        if not all(n.startswith("bc") for n in names) or len(names) != 8:
            sys.exit(f"expected eight per-fish samples, got {names}")
        continue
    if len(f[3]) != 1 or len(f[4]) != 1 or float(f[5]) < 30: continue
    i = f[8].split(":").index("AD")
    c = {"L": [0, 0], "S": [0, 0]}
    for n, g in zip(names, f[9:]):
        ad = g.split(":")[i].split(",")
        if len(ad) < 2 or "." in ad: continue
        e = "L" if n in LEAN else "S"
        c[e][0] += int(ad[0]); c[e][1] += int(ad[1])
    nl, ns = sum(c["L"]), sum(c["S"])
    if nl < MIN_READS or ns < MIN_READS: continue
    d = abs(c["L"][1] / nl - c["S"][1] / ns)
    a = agg.setdefault((f[0], int(f[1]) // win), [0, 0.0, 0])
    a[0] += 1; a[1] += d; a[2] += d >= 0.9
print("chrom\tstart\tend\tsnvs\tmean_abs_daf\tnear_fixed\tnear_fixed_per_100kb")
for (ch, w), (n, s, nf) in sorted(agg.items()):
    print(f"{ch}\t{w*win}\t{(w+1)*win}\t{n}\t{s/n:.3f}\t{nf}\t{nf*1e5/win:.1f}")
