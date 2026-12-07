#!/usr/bin/env python3
"""Do the scan peaks predict fat, weight or condition in the common-garden crosses?

  03.16-cross-trait-test.py scan  <vcf_dir> <cross_fish_runs.tsv> <DataS3_biodat.csv> <out_prefix>
  03.16-cross-trait-test.py peaks <out_prefix> <snv_scan_peaks.tsv> <fai>

Fish: the F1 offspring of Euclide et al. 2022 (PRJNA795963; lean x lean,
siscowet x siscowet and both hybrids, reared together). Genotypes come from the
per-chromosome VCFs of 03.15 (depth >= MIN_DP). Traits come from Dryad
doi:10.5061/dryad.fxpnvx0sv, Data S3:

  fat        Fatmeter reading
  weight     log weight
  condition  1e5 * weight / length^3
  length     log total length (the growth measure; fish are one year class)

Each trait is turned into a z-score within year, averaged over a fish's years
(fat and condition 2015-2019, weight and length 2014-2019), and the mean of its sex is
removed. The year step keeps a fish measured in few years comparable with one
measured in many.

scan tests every SNP twice, by regressing the trait on the count of alternate
alleles after removing group means from both:

  family  groups are sire x dam families. Free of any difference between
          families or cross types, but offspring of one pair inherit long
          blocks, so a signal marks a chromosome region, not a gene.
  cross   groups are the four cross types. Uses differences between families
          as well, so it is finer in position but families are not independent
          and the statistic is inflated; read it against the genome, not as a
          p-value.

A SNP is tested when >= MIN_N fish are genotyped and the alternate allele count
varies enough inside groups (sum of squares >= MIN_SS). t is the usual
regression statistic.

peaks gives, per scan peak, the largest |t| for each trait and test, and the
share of random genome windows of the same length (>= MIN_SNP tested SNPs)
whose largest |t| is as high. It also writes the largest |t| in 1 Mb windows
(<out_prefix>.windows.tsv).
"""
import collections
import csv
import glob
import random
import subprocess
import sys

import numpy as np

MIN_DP, MIN_N, MIN_SS, MIN_SNP = 5, 200, 20.0, 5
TRAITS = ("fat", "weight", "condition", "length")
TESTS = ("family", "cross")
YEARS = {"fat": range(2015, 2020), "weight": range(2014, 2020), "condition": range(2015, 2020), "length": range(2014, 2020)}


def traits(biodat):
    raw = collections.defaultdict(lambda: collections.defaultdict(list))   # trait -> year -> [(fish, value)]
    for r in csv.DictReader(open(biodat)):
        try:
            w, l = float(r["weight_g"]), float(r["length_mm"])
        except ValueError:
            w = l = None
        y = int(r["year"])
        if w and l:
            raw["weight"][y].append((r["SampleID"], np.log(w)))
            raw["length"][y].append((r["SampleID"], np.log(l)))
            raw["condition"][y].append((r["SampleID"], 1e5 * w / l ** 3))
        try:
            raw["fat"][y].append((r["SampleID"], float(r["fatmeter"])))
        except ValueError:
            pass
    out = {}
    for t in TRAITS:
        z = collections.defaultdict(list)
        for y in YEARS[t]:
            per = collections.defaultdict(list)          # a fish measured twice in a year: use its mean
            for f, v in raw[t][y]:
                per[f].append(v)
            v = {f: np.mean(x) for f, x in per.items()}
            if len(v) < 30:
                continue
            m, s = np.mean(list(v.values())), np.std(list(v.values()))
            for f in v:
                z[f].append((v[f] - m) / s)
        out[t] = {f: float(np.mean(x)) for f, x in z.items()}
    return out


def within(G, M, y, grp):
    """t of y on G (snps x fish) after removing group means; M marks called genotypes."""
    ok = M & ~np.isnan(y)[None, :]
    yy = np.where(np.isnan(y), 0.0, y)
    F = np.zeros((len(grp), max(grp) + 1), dtype=np.float32)
    F[np.arange(len(grp)), grp] = 1
    okf = ok.astype(np.float32)
    n = okf @ F                                           # snps x groups
    n1 = np.maximum(n, 1)
    g0 = np.where(ok, G, 0.0).astype(np.float32)
    gm = (g0 @ F) / n1
    ym = ((okf * yy[None, :]) @ F) / n1
    gd = np.where(ok, g0 - gm @ F.T, 0.0)
    yd = np.where(ok, yy[None, :] - ym @ F.T, 0.0)
    sgg, sgy, syy = (gd * gd).sum(1), (gd * yd).sum(1), (yd * yd).sum(1)
    N = ok.sum(1)
    df = N - (n > 0).sum(1) - 1
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = sgy / sgg
        r2 = np.clip(sgy ** 2 / (sgg * syy), 0, 0.999999)
        t = np.sign(sgy) * np.sqrt(r2 * df / (1 - r2))
    bad = (N < MIN_N) | (sgg < MIN_SS) | (df < 10)
    t[bad] = np.nan
    beta[bad] = np.nan
    return N, beta, t


if sys.argv[1] == "scan":
    vdir, runs_f, biodat, out = sys.argv[2:6]
    fish = {r["run"]: r for r in csv.DictReader(open(runs_f), delimiter="\t") if r["type"] == "F1"}
    tr = traits(biodat)
    with open(out + ".snps.tsv", "w") as o:
        o.write("chrom\tpos\tref\talt\tn\talt_freq\t" + "\t".join(f"{k}_{t}_{x}" for t in TRAITS for x in TESTS for k in ("beta", "t")) + "\n")
        for vcf in sorted(glob.glob(f"{vdir}/NC_*.vcf.gz")):
            names = subprocess.run(["bcftools", "query", "-l", vcf], stdout=subprocess.PIPE, universal_newlines=True).stdout.split()
            runs = [s.split("/")[-1].replace(".bam", "") for s in names]
            keep = [i for i, r in enumerate(runs) if r in fish]
            meta = [fish[runs[i]] for i in keep]
            fam = {k: j for j, k in enumerate(sorted({(m["sire_colony"], m["dam_colony"]) for m in meta}))}
            crs = {k: j for j, k in enumerate(sorted({m["cross"] for m in meta}))}
            grp = {"family": np.array([fam[(m["sire_colony"], m["dam_colony"])] for m in meta]),
                   "cross": np.array([crs[m["cross"]] for m in meta])}
            Y = {}
            for t in TRAITS:
                y = np.array([tr[t].get(m["sample_id"], np.nan) for m in meta])
                for s in {m["sex"] for m in meta}:
                    k = np.array([m["sex"] == s for m in meta]) & ~np.isnan(y)
                    if k.sum():
                        y[k] -= y[k].mean()
                Y[t] = y
            p = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP]\n", vcf],
                                 stdout=subprocess.PIPE, universal_newlines=True, bufsize=1 << 20)   # klone has Python 3.6

            def flush(head, rows):
                G = np.array(rows, dtype=np.float32)
                M = G >= 0
                res = [within(G, M, Y[t], grp[x]) for t in TRAITS for x in TESTS]
                N = M.sum(1)
                af = np.where(M, G, 0).sum(1) / np.maximum(2 * N, 1)
                for i, h in enumerate(head):
                    if all(np.isnan(r[2][i]) for r in res):
                        continue
                    o.write("\t".join(h) + f"\t{N[i]}\t{af[i]:.4f}\t" +
                            "\t".join(f"{r[1][i]:.4f}\t{r[2][i]:.3f}" for r in res) + "\n")

            head, rows = [], []
            for line in p.stdout:
                f = line.rstrip("\n").split("\t")
                g = []
                for i in keep:
                    gt, dp = f[4 + i].split(":")
                    g.append(-1 if gt[0] == "." or dp == "." or int(dp) < MIN_DP else gt.count("1"))
                if sum(x >= 0 for x in g) < MIN_N:
                    continue
                head.append(f[:4]); rows.append(g)
                if len(rows) == 5000:
                    flush(head, rows); head, rows = [], []
            if rows:
                flush(head, rows)
else:
    out, peaks_f, fai = sys.argv[2:5]
    cols = [f"t_{t}_{x}" for t in TRAITS for x in TESTS]
    snp = {}
    tmp = collections.defaultdict(list)
    for r in csv.DictReader(open(out + ".snps.tsv"), delimiter="\t"):
        tmp[r["chrom"]].append([int(r["pos"])] + [abs(float(r[c])) for c in cols])
    for c in tmp:
        snp[c] = np.array(tmp[c])
    length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.startswith("NC_0523")}
    allt = np.concatenate(list(snp.values()))[:, 1:]

    def stat(c, a, b):
        x = snp.get(c)
        if x is None:
            return 0, None
        x = x[(x[:, 0] > a) & (x[:, 0] <= b)]
        if len(x) < MIN_SNP:
            return len(x), None
        with np.errstate(all="ignore"):
            return len(x), np.nan_to_num(np.nanmax(x[:, 1:], axis=0), nan=0.0), x[np.nan_to_num(x[:, 1:], nan=0.0).argmax(0), 0]

    random.seed(1)
    chroms = list(length)
    null = {}
    with open(out + ".peaks.tsv", "w") as o:
        o.write(f"# SNPs tested {len(allt)}; median t^2 / 0.455 (inflation): " +
                "; ".join(f"{c[2:]} {np.nanmedian(allt[:, i] ** 2) / 0.455:.2f}" for i, c in enumerate(cols)) + "\n")
        o.write("peak\tchromosome\tstart\tend\tsnps\t" + "\t".join(f"max_{c}\tpos_{c[2:]}\tshare_random_{c[2:]}" for c in cols) + "\n")
        for r in csv.DictReader(open(peaks_f), delimiter="\t"):
            a, b = int(r["start"]), int(r["end"])
            k = stat(r["accession"], a, b)
            if k[1] is None:
                o.write(f"{r['peak']}\t{r['chromosome']}\t{a}\t{b}\t{k[0]}" + "\t" * (3 * len(cols)) + "\n")
                continue
            L = b - a
            if L not in null:
                v = []
                while len(v) < 5000:
                    c = random.choice(chroms)
                    s = random.randrange(0, max(1, length[c] - L))
                    q = stat(c, s, s + L)
                    if q[1] is not None:
                        v.append(q[1])
                null[L] = np.array(v)
            v = null[L]
            o.write(f"{r['peak']}\t{r['chromosome']}\t{a}\t{b}\t{k[0]}\t" +
                    "\t".join(f"{k[1][i]:.2f}\t{int(k[2][i])}\t{(v[:, i] >= k[1][i]).mean():.4f}" for i in range(len(cols))) + "\n")
    with open(out + ".windows.tsv", "w") as o:
        o.write("chrom\tstart\tend\tsnps\t" + "\t".join("max_" + c for c in cols) + "\n")
        for c in length:
            for s in range(0, length[c], 1000000):
                k = stat(c, s, s + 1000000)
                if k[1] is not None:
                    o.write(f"{c}\t{s}\t{s + 1000000}\t{k[0]}\t" + "\t".join(f"{x:.2f}" for x in k[1]) + "\n")
