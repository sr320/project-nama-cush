#!/usr/bin/env python3
"""Parent-by-parent test: do offspring that inherit a parent's siscowet-like
chromosome segment differ in fat, weight or condition?

  03.17-cross-parent-test.py geno <vcf_dir> <out_prefix>
  03.17-cross-parent-test.py test <out_prefix> <cross_fish_runs.tsv> <DataS3_biodat.csv> <snv_scan_peaks.tsv> <fai>

Fish and traits are those of 03.16 (Euclide et al. 2022; 638 F1 in 45 sire x
dam families, and their 74 wild parents). 03.16 tested one SNP at a time and
needs the same allele to mark the same chromosome in every family. This test
follows chromosomes instead, as a linkage scan does.

geno   reads the VCFs of 03.15 once and saves genotypes (depth >= MIN_DP) for
       SNPs called in >= MIN_N of the F1 fish.

test   1. Parentage. The Dryad files name each family by sire and dam number
          but do not say which sequenced parent is which. Each number is given
          the sequenced parent with the fewest impossible genotype pairs
          (parent and offspring homozygous for different alleles) at common
          SNPs, among parents of the right sex. It is kept when that rate
          is under three quarters of the runner-up's and the parent has five
          or more offspring. Genotypes come from low depth, so even a true
          parent shows a few per cent of impossible pairs.
       2. For a window and a parent, take SNPs where the parent is heterozygous
          and its mate homozygous, so an offspring's genotype shows which
          allele came from the parent. Over a 2 Mb window an offspring gets one
          of the parent's two segments nearly intact, so the SNPs are put in
          phase by their agreement across offspring and each offspring is
          scored as carrying one segment or the other (>= 2 informative SNPs).
       3. Trait difference between the two groups of offspring, within family,
          as a z score per parent and trait.
       4. Per window, over parents:
            any      (sum z^2 - k) / sqrt(2k). Is anything segregating here
                     that affects the trait, whatever its direction? This is
                     the usual QTL question.
            ecotype  sum(D z) / sqrt(sum D^2), where D says how much more
                     siscowet-like one of the parent's segments is than the
                     other (mean over its SNPs of the alternate allele
                     frequency in the wild siscowet parents minus that in the
                     wild lean parents). Positive when the siscowet-like
                     segment raises the trait.
       Windows are 2 Mb every 1 Mb across the genome, plus one of 2 Mb centred
       on each scan peak; a peak is ranked against the genome windows.
"""
import collections
import csv
import glob
import subprocess
import sys

import numpy as np

MIN_DP, MIN_N = 5, 200
WIN, STEP = 2000000, 1000000
MIN_SNP, MIN_OFF, MIN_GROUP = 3, 12, 5
MIN_PAIRS, KEEP, MIN_KIDS = 300, 0.75, 5
TRAITS = ("fat", "weight", "condition", "length")
YEARS = {"fat": range(2015, 2020), "weight": range(2014, 2020), "condition": range(2015, 2020), "length": range(2014, 2020)}


def traits(biodat):                                  # as in 03.16
    raw = collections.defaultdict(lambda: collections.defaultdict(list))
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
            per = collections.defaultdict(list)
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


if sys.argv[1] == "geno":
    vdir, out = sys.argv[2:4]
    chrom, pos, rows, runs = [], [], [], None
    for vcf in sorted(glob.glob(f"{vdir}/NC_*.vcf.gz")):
        names = subprocess.run(["bcftools", "query", "-l", vcf], stdout=subprocess.PIPE, universal_newlines=True).stdout.split()
        r = [s.split("/")[-1].replace(".bam", "") for s in names]
        assert runs is None or runs == r
        runs = r
        p = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS[\t%GT:%DP]\n", vcf],
                             stdout=subprocess.PIPE, universal_newlines=True, bufsize=1 << 20)   # klone has Python 3.6
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            g = []
            for x in f[2:]:
                gt, dp = x.split(":")
                g.append(-1 if gt[0] == "." or dp == "." or int(dp) < MIN_DP else gt.count("1"))
            if sum(x >= 0 for x in g) < MIN_N:          # loose here; the F1 count is applied in test
                continue
            chrom.append(f[0]); pos.append(int(f[1])); rows.append(g)
    np.savez_compressed(out + ".geno.npz", chrom=np.array(chrom), pos=np.array(pos),
                        G=np.array(rows, dtype=np.int8), runs=np.array(runs))
    sys.exit()

out, runs_f, biodat, peaks_f, fai = sys.argv[2:7]
z = np.load(out + ".geno.npz")
chrom, pos, G, runs = z["chrom"], z["pos"], z["G"], list(z["runs"])
meta = {r["run"]: r for r in csv.DictReader(open(runs_f), delimiter="\t")}
col = {meta[r]["sample_id"]: i for i, r in enumerate(runs) if r in meta}
f1 = [r for r in meta.values() if r["type"] == "F1" and r["sample_id"] in col and r["sire_colony"] != "NA"]
par = [r for r in meta.values() if r["type"] == "Parent" and r["sample_id"] in col]
keep = (G[:, [col[r["sample_id"]] for r in f1]] >= 0).sum(1) >= MIN_N
chrom, pos, G = chrom[keep], pos[keep], G[keep]

# ---- 1. which sequenced parent is which sire or dam number
gf = G[:, [col[r["sample_id"]] for r in f1]].astype(float)
gf[gf < 0] = np.nan
af = np.nanmean(gf, 1) / 2
common = (af >= 0.2) & (af <= 0.8)                 # rare alleles say nothing about parentage
del gf
assign = {}
with open(out + ".parentage.tsv", "w") as o:
    o.write("role\tnumber\toffspring\texpected_ecotype\tparent\tparent_ecotype\tparent_sex\timpossible_rate\trunner_up_rate\tkept\n")
    for role, key, morph, wrong in (("sire", "sire_colony", 1, "F"), ("dam", "dam_colony", 0, "M")):
        groups = collections.defaultdict(list)
        for r in f1:
            groups[r[key]].append(r)
        for num, kids in sorted(groups.items()):
            O = G[common][:, [col[k["sample_id"]] for k in kids]]
            rate = []
            for p in par:
                if p["sex"] == wrong:                      # a sire is not a female, nor a dam a male
                    continue
                g = G[common, col[p["sample_id"]]]
                a0, a2 = O[g == 0], O[g == 2]
                den = (a0 >= 0).sum() + (a2 >= 0).sum()
                if den >= MIN_PAIRS:                       # a parent with few genotypes cannot be judged
                    rate.append((((a0 == 2).sum() + (a2 == 0).sum()) / den, p))
            if len(rate) < 2:
                continue
            rate.sort(key=lambda x: x[0])
            (b, p), (b2, _) = rate[0], rate[1]
            exp = kids[0]["cross"].split("x")[morph]       # cross is written dam x sire
            ok = b < KEEP * b2 and len(kids) >= MIN_KIDS
            if ok:
                assign[(role, num)] = p["sample_id"]
            o.write(f"{role}\t{num}\t{len(kids)}\t{exp}\t{p['sample_id']}\t{p['cross']}\t{p['sex']}\t{b:.4f}\t{b2:.4f}\t{'yes' if ok else 'no'}\n")

# ---- traits, sex removed
tr = traits(biodat)
Y = {}
for t in TRAITS:
    y = np.full(G.shape[1], np.nan)
    for r in f1:
        y[col[r["sample_id"]]] = tr[t].get(r["sample_id"], np.nan)
    for s in {r["sex"] for r in f1}:
        k = np.array([col[r["sample_id"]] for r in f1 if r["sex"] == s])
        k = k[~np.isnan(y[k])]
        if len(k):
            y[k] -= y[k].mean()
    Y[t] = y

# ---- allele frequency in the wild parents of each ecotype
def freq(e):
    g = G[:, [col[p["sample_id"]] for p in par if p["cross"] == e]].astype(float)
    g[g < 0] = np.nan
    n = (~np.isnan(g)).sum(1)
    with np.errstate(all="ignore"):
        return np.where(n >= 10, np.nanmean(g, 1) / 2, np.nan)


with np.errstate(all="ignore"):
    dfreq = np.nan_to_num(freq("S") - freq("L"), nan=0.0)

# ---- parents with their families: parent column, [(mate column, offspring columns)]
fams = collections.defaultdict(list)
for r in f1:
    fams[(r["sire_colony"], r["dam_colony"])].append(col[r["sample_id"]])
units = []
for (s, d), kids in fams.items():
    if ("sire", s) in assign and ("dam", d) in assign:
        ps, pd = col[assign[("sire", s)]], col[assign[("dam", d)]]
        units.append((("sire", s), ps, pd, np.array(kids)))
        units.append((("dam", d), pd, ps, np.array(kids)))
parents = collections.defaultdict(list)
for k, p, m, kids in units:
    parents[(k, p)].append((m, kids))
eco = {p["sample_id"]: p["cross"] for p in par}

idx = {c: np.where(chrom == c)[0] for c in dict.fromkeys(chrom)}


def window(c, a, b, detail=None):
    if c not in idx:
        return None
    rows = idx[c][(pos[idx[c]] > a) & (pos[idx[c]] <= b)]
    res = collections.defaultdict(list)                       # trait -> [(z, D)]
    for (k, p), fl in parents.items():
        s = rows[G[rows, p] == 1]
        if len(s) < MIN_SNP:
            continue
        kids = np.concatenate([x[1] for x in fl])
        fam = np.concatenate([np.full(len(x[1]), i) for i, x in enumerate(fl)])
        X = np.zeros((len(kids), len(s)))                     # +1 alternate allele from this parent, -1 reference, 0 unknown
        at = 0
        for m, kk in fl:
            gm = G[s, m][None, :]
            go = G[np.ix_(s, kk)].T
            inh = go - gm // 2
            good = (go >= 0) & ((gm == 0) | (gm == 2)) & ((inh == 0) | (inh == 1))
            X[at:at + len(kk)] = np.where(good, 2 * inh - 1, 0)
            at += len(kk)
        use = (X != 0).sum(0) >= 8
        if use.sum() < MIN_SNP:
            continue
        X, s = X[:, use], s[use]
        c0 = X[:, np.argmax((X != 0).sum(0))].copy()
        for _ in range(4):                                    # put the SNPs in phase
            o_ = np.sign(X.T @ c0)
            o_[o_ == 0] = 1
            n = (X != 0).sum(1)
            c0 = (X @ o_) / np.maximum(n, 1)
        h = np.where((n >= 2) & (np.abs(c0) >= 0.6), np.sign(c0), 0)
        if (h != 0).sum() < MIN_OFF:
            continue
        D = float((o_ * dfreq[s]).mean())
        for t in TRAITS:
            y = Y[t][kids].copy()
            ok = (h != 0) & ~np.isnan(y)
            for i in set(fam):
                q = ok & (fam == i)
                if q.sum() >= 2:
                    y[q] -= y[q].mean()
                else:
                    ok &= fam != i
            a_, b_ = y[ok & (h > 0)], y[ok & (h < 0)]
            if len(a_) < MIN_GROUP or len(b_) < MIN_GROUP:
                continue
            se = np.sqrt(a_.var(ddof=1) / len(a_) + b_.var(ddof=1) / len(b_))
            if se > 0:
                zz = (a_.mean() - b_.mean()) / se
                res[t].append((zz, D))
                if detail is not None:
                    detail.append((k[0], k[1], assign[k], eco[assign[k]], t, len(s), len(a_), len(b_),
                                   round(D, 3), round(float(zz), 2), round(float(np.abs(c0[h != 0]).mean()), 2)))
    r = {}
    for t in TRAITS:
        v = np.array(res[t]) if res[t] else np.zeros((0, 2))
        k = len(v)
        if k < 5:
            r[t] = (k, np.nan, np.nan)
            continue
        sd = np.sqrt((v[:, 1] ** 2).sum())
        r[t] = (k, ((v[:, 0] ** 2).sum() - k) / np.sqrt(2 * k), (v[:, 0] * v[:, 1]).sum() / sd if sd > 0 else np.nan)
    return len(rows), r


length = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai) if l.startswith("NC_0523")}
name = lambda c: "chr%d" % (int(c[3:9]) - 52306)
gen = []
with open(out + ".parent_windows.tsv", "w") as o:
    o.write("chrom\tchromosome\tstart\tend\tsnps\t" + "\t".join(f"parents_{t}\tany_{t}\tecotype_{t}" for t in TRAITS) + "\n")
    for c in length:
        for a in range(0, max(1, length[c] - STEP), STEP):
            w = window(c, a, a + WIN)
            if w is None:
                continue
            gen.append(w[1])
            o.write(f"{c}\t{name(c)}\t{a}\t{a + WIN}\t{w[0]}\t" +
                    "\t".join(f"{w[1][t][0]}\t{w[1][t][1]:.2f}\t{w[1][t][2]:.2f}" for t in TRAITS) + "\n")

null = {t: (np.array([g[t][1] for g in gen]), np.array([g[t][2] for g in gen])) for t in TRAITS}
detail = []
with open(out + ".parent_peaks.tsv", "w") as o:
    o.write(f"# parents placed {len(assign)}; parents tested {len(parents)}; genome windows {len(gen)}\n")
    o.write("peak\tchromosome\tstart\tend\tsnps\t" +
            "\t".join(f"parents_{t}\tany_{t}\tshare_genome_any_{t}\tecotype_{t}\tshare_genome_ecotype_{t}" for t in TRAITS) + "\n")
    for r in csv.DictReader(open(peaks_f), delimiter="\t"):
        mid = (int(r["start"]) + int(r["end"])) // 2
        d = []
        w = window(r["accession"], mid - WIN // 2, mid + WIN // 2, d)
        detail += [(r["peak"], r["chromosome"]) + x for x in d]
        cells = []
        for t in TRAITS:
            k, any_, ec = w[1][t] if w else (0, np.nan, np.nan)
            if np.isnan(any_):
                cells.append(f"{k}\t\t\t\t")
                continue
            A, E = null[t]
            cells.append(f"{k}\t{any_:.2f}\t{np.nanmean(A[~np.isnan(A)] >= any_):.4f}\t{ec:.2f}"
                         f"\t{np.nanmean(np.abs(E[~np.isnan(E)]) >= abs(ec)):.4f}")
        o.write(f"{r['peak']}\t{r['chromosome']}\t{mid - WIN // 2}\t{mid + WIN // 2}\t{w[0] if w else 0}\t" + "\t".join(cells) + "\n")
with open(out + ".parent_detail.tsv", "w") as o:
    o.write("peak\tchromosome\trole\tnumber\tparent\tparent_ecotype\ttrait\tsnps\toffspring_segment_a\toffspring_segment_b\tsiscowet_likeness_a_minus_b\tz_a_minus_b\tphase_agreement\n")
    for x in detail:
        o.write("\t".join(map(str, x)) + "\n")
