#!/usr/bin/env python3
"""Does the haplotype at a scan peak change expression of the genes in it? Two tests in 24 livers.

  04.18-rnaseq-haplotype-expression.py <run.read_counts.tsv.gz> <gene_counts_per_fish.tsv.gz> <peak_effects.peaks.tsv> <out_prefix>

run.read_counts.tsv.gz: 04.12 run on the HISAT2 alignments of PRJNA316738 (04.17) at
every near-fixed SNV in the scan peaks; label = peak, effect, gene, siscowet allele;
sample = run, group = fish (three runs per fish, summed here).

Each fish is given a haplotype genotype per peak from its own RNA reads: the share
of reads with the siscowet allele over the peak's SNVs, needing MIN_GT reads -
lean/lean at <= 0.15, siscowet/siscowet at >= 0.85, both otherwise. The ecotype
labels are not used; many "siscowet" fish carry lean haplotypes and some the reverse.

  between fish   log2(cpm + 1) of each gene in the peak (mean cpm >= 1) regressed
                 on siscowet-haplotype copies (0, 1, 2) with lamprey parasitism as
                 covariate. The genotype for this test leaves out reads in the
                 gene itself, so a silent allele cannot hide its own carriers.
  within fish    in fish carrying both haplotypes, the siscowet allele's share of
                 the gene's reads, pooled over those fish, against one half
                 (binomial). This is free of differences between fish.

Writes <out_prefix>.genotypes.tsv, <out_prefix>.between.tsv, <out_prefix>.within.tsv and
<out_prefix>.labels.tsv (fish of each ecotype label by genotype, for peaks with >= 10
fish genotyped; LL in a fish name is lean, SL siscowet).
"""
import collections
import csv
import gzip
import sys

import numpy as np
from scipy import stats

MIN_GT, MIN_CPM = 4, 1.0
counts_f, expr_f, peaks_f, out = sys.argv[1:5]
name = {p["peak"]: f"{p['chromosome']} {int(p['start']) / 1e6:.1f}-{int(p['end']) / 1e6:.1f} Mb" for p in csv.DictReader(open(peaks_f), delimiter="\t")}
rd = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))      # (peak, gene) -> fish -> [siscowet, all]
for r in csv.DictReader(gzip.open(counts_f, "rt"), delimiter="\t"):
    lab = r["label"].split()
    sa = lab[-1].split("=")[1]
    a, rf = int(r["alt_reads"]), int(r["ref_reads"])
    x = rd[(lab[0][4:], lab[2])][r["group"]]
    x[0] += a if sa == r["alt"] else rf
    x[1] += a + rf
rows = list(csv.reader(gzip.open(expr_f, "rt"), delimiter="\t"))
fish = rows[0][1:]
C = {r[0]: np.array(r[1:], float) for r in rows[1:]}
lib = sum(C.values())
par = np.array([0.0 if f.startswith("NP") else 1.0 for f in fish])

def genotype(pk, skip=None):
    g = []
    for f in fish:
        s = sum(v[f][0] for (p, gn), v in rd.items() if p == pk and gn != skip)
        n = sum(v[f][1] for (p, gn), v in rd.items() if p == pk and gn != skip)
        g.append(np.nan if n < MIN_GT else 0.0 if s <= 0.15 * n else 2.0 if s >= 0.85 * n else 1.0)
    return np.array(g)

with open(out + ".genotypes.tsv", "w") as og, open(out + ".between.tsv", "w") as ob, open(out + ".within.tsv", "w") as ow:
    og.write("region\tfish\tsiscowet_allele_reads\treads\tgenotype\n")
    ob.write("region\tgene\tmean_cpm\tfish_lean_lean\tfish_both\tfish_siscowet_siscowet\tcpm_lean_lean\tcpm_both\tcpm_siscowet_siscowet\tlog2_change_per_copy\tt\tp\n")
    ow.write("region\tgene\tfish_with_both\tsiscowet_allele_reads\treads\tshare\tp_against_half\tper_fish\n")
    ol = open(out + ".labels.tsv", "w")
    ol.write("region\tlabel\tlean_lean\tboth\tsiscowet_siscowet\tnot_genotyped\n")
    for pk in sorted(name, key=int):
        g = genotype(pk)
        if (~np.isnan(g)).sum() >= 10:
            for lab, tag in (("lean", "LL"), ("siscowet", "SL")):
                x = g[[tag in f for f in fish]]
                ol.write(f"{name[pk]}\t{lab}\t{int((x == 0).sum())}\t{int((x == 1).sum())}\t{int((x == 2).sum())}\t{int(np.isnan(x).sum())}\n")
        for i, f in enumerate(fish):
            s = sum(v[f][0] for (p, _), v in rd.items() if p == pk)
            n = sum(v[f][1] for (p, _), v in rd.items() if p == pk)
            og.write(f"{name[pk]}\t{f}\t{s}\t{n}\t{'' if np.isnan(g[i]) else ['lean/lean', 'both', 'siscowet/siscowet'][int(g[i])]}\n")
        for gene in sorted(gn for (p, gn) in rd if p == pk):
            if gene in C and (1e6 * C[gene] / lib).mean() >= MIN_CPM:
                cpm = 1e6 * C[gene] / lib
                gx = genotype(pk, skip=gene)
                k = ~np.isnan(gx)
                if k.sum() >= 10 and len(set(gx[k])) >= 2 and min(sum(gx[k] == 0), sum(gx[k] > 0)) >= 3:
                    X = np.column_stack([np.ones(k.sum()), gx[k], par[k]])
                    y = np.log2(cpm[k] + 1)
                    b, res, _, _ = np.linalg.lstsq(X, y, rcond=None)
                    df = k.sum() - 3
                    se = np.sqrt((((y - X @ b) ** 2).sum() / df) * np.linalg.inv(X.T @ X)[1, 1])
                    t = b[1] / se
                    m = lambda v: f"{cpm[k][gx[k] == v].mean():.1f}" if (gx[k] == v).any() else ""
                    ob.write(f"{name[pk]}\t{gene}\t{cpm.mean():.1f}\t{int(sum(gx[k] == 0))}\t{int(sum(gx[k] == 1))}\t{int(sum(gx[k] == 2))}\t{m(0)}\t{m(1)}\t{m(2)}\t"
                             f"{b[1]:.2f}\t{t:.2f}\t{2 * stats.t.sf(abs(t), df):.3g}\n")
            het = [f for i, f in enumerate(fish) if g[i] == 1 and rd[(pk, gene)][f][1] > 0]
            s = sum(rd[(pk, gene)][f][0] for f in het)
            n = sum(rd[(pk, gene)][f][1] for f in het)
            if n >= 10:
                ow.write(f"{name[pk]}\t{gene}\t{len(het)}\t{s}\t{n}\t{s / n:.2f}\t{stats.binom_test(s, n, 0.5):.3g}\t" +
                         " ".join(f"{rd[(pk, gene)][f][0]}/{rd[(pk, gene)][f][1]}" for f in het) + "\n")
