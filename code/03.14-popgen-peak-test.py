#!/usr/bin/env python3
"""Lean v siscowet differentiation in a public population set, at the scan peaks.

  03.14-popgen-peak-test.py freq  <vcf_dir> <public_samples.tsv> <bioproject> <out_prefix>
  03.14-popgen-peak-test.py peaks <out_prefix> <snv_scan_peaks.tsv> <fai>

freq reads the per-chromosome VCFs of 03.11 and writes, per SNP, the alternate
allele frequency in lean and in siscowet (genotypes with depth >= MIN_DP; the
SNP is kept when >= MIN_N fish are genotyped in each group) and the numerator
and denominator of Hudson's Fst. Where a collection site has both ecotypes the
same is done inside each site and summed, so that a difference between sites
is not counted as a difference between ecotypes (columns *_within).

peaks gives, for each scan peak region, the number of SNPs, Fst as a ratio of
sums, and the share of random genome windows of the same length (with at least
MIN_SNP SNPs) whose Fst is as high or higher.
"""
import collections
import csv
import glob
import random
import subprocess
import sys

MIN_DP, MIN_N, MIN_SNP = 5, 20, 5


def hudson(p1, n1, p2, n2):          # n = allele copies
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    return num, p1 * (1 - p2) + p2 * (1 - p1)


if sys.argv[1] == "freq":
    vdir, meta, proj, out = sys.argv[2:6]
    info = {r["run"]: (r["group"], r["site_or_source"]) for r in csv.DictReader(open(meta), delimiter="\t")
            if r["bioproject"] == proj}
    with open(out + ".snps.tsv", "w") as o:
        o.write("chrom\tpos\tref\talt\tn_lean\tp_lean\tn_siscowet\tp_siscowet\tfst_num\tfst_den\tfst_num_within\tfst_den_within\tsites_used\n")
        for vcf in sorted(glob.glob(f"{vdir}/NC_*.vcf.gz")):
            names = subprocess.run(["bcftools", "query", "-l", vcf], stdout=subprocess.PIPE, universal_newlines=True).stdout.split()
            grp = [info.get(s.split("/")[-1].replace(".bam", ""), ("", "")) for s in names]
            p = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP]\n", vcf],
                                 stdout=subprocess.PIPE, universal_newlines=True, bufsize=1 << 20)   # klone has Python 3.6
            for line in p.stdout:
                f = line.rstrip("\n").split("\t")
                c = collections.defaultdict(lambda: [0, 0])          # (ecotype, site) -> [alt, total]
                for (e, s), g in zip(grp, f[4:]):
                    if e not in ("lean", "siscowet"):
                        continue
                    gt, dp = g.split(":")
                    if gt[0] == "." or dp == "." or int(dp) < MIN_DP:
                        continue
                    a = gt.count("1")
                    c[(e, s)][0] += a
                    c[(e, s)][1] += 2
                tot = {e: [sum(v[0] for k, v in c.items() if k[0] == e), sum(v[1] for k, v in c.items() if k[0] == e)]
                       for e in ("lean", "siscowet")}
                if tot["lean"][1] < 2 * MIN_N or tot["siscowet"][1] < 2 * MIN_N:
                    continue
                pl, ps = tot["lean"][0] / tot["lean"][1], tot["siscowet"][0] / tot["siscowet"][1]
                num, den = hudson(pl, tot["lean"][1], ps, tot["siscowet"][1])
                wn = wd = 0.0
                used = 0
                for s in {k[1] for k in c}:
                    a, b = c.get(("lean", s)), c.get(("siscowet", s))
                    if a and b and a[1] >= 10 and b[1] >= 10:
                        x, y = hudson(a[0] / a[1], a[1], b[0] / b[1], b[1])
                        wn += x; wd += y; used += 1
                o.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{f[3]}\t{tot['lean'][1] // 2}\t{pl:.4f}\t{tot['siscowet'][1] // 2}\t{ps:.4f}"
                        f"\t{num:.5f}\t{den:.5f}\t{wn:.5f}\t{wd:.5f}\t{used}\n")
else:
    out, peaks_f, fai = sys.argv[2:5]
    snp = collections.defaultdict(list)
    for r in csv.DictReader(open(out + ".snps.tsv"), delimiter="\t"):
        snp[r["chrom"]].append((int(r["pos"]), float(r["fst_num"]), float(r["fst_den"]), float(r["fst_num_within"]),
                                float(r["fst_den_within"]), abs(float(r["p_lean"]) - float(r["p_siscowet"]))))
    length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.startswith("NC_0523")}

    def stat(c, a, b):
        x = [s for s in snp[c] if a < s[0] <= b]
        if len(x) < MIN_SNP:
            return len(x), None, None, None
        d, dw = sum(s[2] for s in x), sum(s[4] for s in x)
        return len(x), sum(s[1] for s in x) / d if d else 0, sum(s[3] for s in x) / dw if dw else 0, max(s[5] for s in x)

    al = [s for c in snp for s in snp[c]]
    g = sum(s[1] for s in al) / sum(s[2] for s in al)
    gw = sum(s[3] for s in al) / sum(s[4] for s in al)
    random.seed(1)
    chroms = list(length)
    null = {}
    with open(out + ".peaks.tsv", "w") as o:
        o.write(f"# SNPs {len(al)}; genome-wide Fst {g:.4f}; within-site Fst {gw:.4f}\n")
        o.write("peak\tchromosome\tstart\tend\tnear_fixed_hifi\tsnps\tfst\tfst_within_site\tmax_freq_diff\tshare_of_random_windows_as_high\tshare_as_high_within_site\n")
        for r in csv.DictReader(open(peaks_f), delimiter="\t"):
            a, b = int(r["start"]), int(r["end"])
            n, f, fw, mx = stat(r["accession"], a, b)
            if f is None:
                o.write(f"{r['peak']}\t{r['chromosome']}\t{a}\t{b}\t{r['near_fixed']}\t{n}\t\t\t\t\t\n")
                continue
            L = b - a
            if L not in null:
                v = []
                while len(v) < 5000:
                    c = random.choice(chroms)
                    s = random.randrange(0, max(1, length[c] - L))
                    k = stat(c, s, s + L)
                    if k[1] is not None:
                        v.append((k[1], k[2]))
                null[L] = v
            v = null[L]
            o.write(f"{r['peak']}\t{r['chromosome']}\t{a}\t{b}\t{r['near_fixed']}\t{n}\t{f:.3f}\t{fw:.3f}\t{mx:.2f}"
                    f"\t{sum(x[0] >= f for x in v) / len(v):.4f}\t{sum(x[1] >= fw for x in v) / len(v):.4f}\n")
