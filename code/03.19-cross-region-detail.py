#!/usr/bin/env python3
"""One region of the common-garden crosses in detail: who carries each SNP, and its effect family by family.

  03.19-cross-region-detail.py <cross.vcf.gz> <chrom:start-end> <cross_fish_runs.tsv> <DataS3_biodat.csv> <out_prefix> [pos,pos,...]

The fish, traits and trait scaling are those of 03.16 (Euclide et al. 2022,
PRJNA795963; z-score within year, mean over years, sex mean removed). For every
SNP of the region with >= MIN_N F1 fish genotyped at depth >= MIN_DP it writes
<out_prefix>.snps.tsv: the alternate allele's frequency in lean and siscowet
parents and in each cross type, and the within-family regression of fat,
weight and length on the allele count (beta in SD per allele, and t).

For the positions listed last it writes <out_prefix>.families.tsv: per family
(sire x dam) with both genotype classes present, the fish, the allele
frequency and the slope of each trait, so one can see whether an effect is
spread over families or comes from one or two.
"""
import collections
import csv
import subprocess
import sys

import numpy as np

MIN_DP, MIN_N = 5, 200
TRAITS = ("fat", "weight", "length")
YEARS = {"fat": range(2015, 2020), "weight": range(2014, 2020), "length": range(2014, 2020)}
vcf, region, runs_f, biodat, out = sys.argv[1:6]
detail = set(sys.argv[6].split(",")) if len(sys.argv) > 6 else set()

raw = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open(biodat)):
    y = int(r["year"])
    try:
        w, l = float(r["weight_g"]), float(r["length_mm"])
        raw["weight"][y].append((r["SampleID"], np.log(w)))
        raw["length"][y].append((r["SampleID"], np.log(l)))
    except ValueError:
        pass
    try:
        raw["fat"][y].append((r["SampleID"], float(r["fatmeter"])))
    except ValueError:
        pass
tr = {}
for t in TRAITS:
    z = collections.defaultdict(list)
    for y in YEARS[t]:
        per = collections.defaultdict(list)
        for f, v in raw[t][y]:
            per[f].append(v)
        v = {f: np.mean(x) for f, x in per.items()}
        if len(v) < 30:
            continue
        m, s = np.mean(list(v.values())), np.std(list(v.values()))
        for f in v:
            z[f].append((v[f] - m) / s)
    tr[t] = {f: float(np.mean(x)) for f, x in z.items()}

meta = {r["run"]: r for r in csv.DictReader(open(runs_f), delimiter="\t")}
names = subprocess.run(["bcftools", "query", "-l", vcf], stdout=subprocess.PIPE, universal_newlines=True).stdout.split()
runs = [s.split("/")[-1].replace(".bam", "") for s in names]
f1 = [i for i, r in enumerate(runs) if r in meta and meta[r]["type"] == "F1"]
par = {e: [i for i, r in enumerate(runs) if r in meta and meta[r]["type"] == "Parent" and meta[r]["cross"] == e] for e in ("L", "S")}
m1 = [meta[runs[i]] for i in f1]
crosses = ["LxL", "LxS", "SxL", "SxS"]
fams = sorted({(m["cross"], m["sire_colony"], m["dam_colony"]) for m in m1})
fam = np.array([fams.index((m["cross"], m["sire_colony"], m["dam_colony"])) for m in m1])
Y = {}
for t in TRAITS:
    y = np.array([tr[t].get(m["sample_id"], np.nan) for m in m1])
    for s in {m["sex"] for m in m1}:
        k = np.array([m["sex"] == s for m in m1]) & ~np.isnan(y)
        if k.sum():
            y[k] -= y[k].mean()
    Y[t] = y

def slope(g, y):
    k = (g >= 0) & ~np.isnan(y)
    if k.sum() < 4 or g[k].std() == 0:
        return None
    gd, yd = g[k] - g[k].mean(), y[k] - y[k].mean()
    return k.sum(), (gd * yd).sum() / (gd * gd).sum(), (gd * gd).sum(), (gd * yd).sum(), (yd * yd).sum()

freq = lambda g: f"{g[g >= 0].sum() / (2 * (g >= 0).sum()):.2f}" if (g >= 0).sum() else ""
p = subprocess.run(["bcftools", "query", "-r", region, "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP]\n", vcf], stdout=subprocess.PIPE, universal_newlines=True)
with open(out + ".snps.tsv", "w") as o, open(out + ".families.tsv", "w") as of:
    o.write("chrom\tpos\tref\talt\tlean_parents\tfreq_lean_parents\tsiscowet_parents\tfreq_siscowet_parents\tf1_fish\t" +
            "\t".join("freq_" + c for c in crosses) + "\t" + "\t".join(f"{k}_{t}" for t in TRAITS for k in ("beta", "t", "families")) + "\n")
    of.write("pos\tcross\tsire\tdam\tfish\talt_freq\t" + "\t".join(f"slope_{t}" for t in TRAITS) + "\n")
    for line in p.stdout.splitlines():
        f = line.split("\t")
        def geno(idx):
            g = []
            for i in idx:
                gt, dp = f[4 + i].split(":")
                g.append(-1 if gt[0] == "." or dp == "." or int(dp) < MIN_DP else gt.count("1"))
            return np.array(g, dtype=float)
        g = geno(f1)
        if (g >= 0).sum() < MIN_N:
            continue
        gp = {e: geno(par[e]) for e in par}
        row = f[:4] + [str(int((gp["L"] >= 0).sum())), freq(gp["L"]), str(int((gp["S"] >= 0).sum())), freq(gp["S"]), str(int((g >= 0).sum()))]
        row += [freq(g[np.array([m["cross"] == c for m in m1])]) for c in crosses]
        for t in TRAITS:
            sgg = sgy = syy = n = nf = 0
            for j in range(len(fams)):
                s = slope(g[fam == j], Y[t][fam == j])
                if s:
                    n += s[0]; sgg += s[2]; sgy += s[3]; syy += s[4]; nf += 1
            if sgg > 0 and syy > 0 and n - 2 * nf > 5:
                r2 = min(sgy ** 2 / (sgg * syy), 0.999999)
                row += [f"{sgy / sgg:.3f}", f"{np.sign(sgy) * np.sqrt(r2 * (n - nf - 1) / (1 - r2)):.2f}", str(nf)]
            else:
                row += ["", "", str(nf)]
        o.write("\t".join(row) + "\n")
        if f[1] in detail:
            for j, (c, sire, dam) in enumerate(fams):
                k = fam == j
                ss = [slope(g[k], Y[t][k]) for t in TRAITS]
                if any(ss):
                    of.write(f"{f[1]}\t{c}\t{sire}\t{dam}\t{int((g[k] >= 0).sum())}\t{freq(g[k])}\t" + "\t".join(f"{s[1]:.2f}" if s else "" for s in ss) + "\n")
