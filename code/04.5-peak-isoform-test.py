#!/usr/bin/env python3
"""Per-fish isoform test for genes in the scan peaks (PRJNA316738 liver).

  04.5-peak-isoform-test.py <quant_dir> <tx2gene.tsv> <mapping.tsv> <peak_gene_expression.tsv> <out.tsv>

Low power, run for completeness: reads are 36 bp single-end, so salmon infers
isoform shares mostly from coverage and rarely from a read across a junction.

For each gene in a peak with two or more transcripts, salmon read counts
(03.4) are summed over a fish's lanes and each transcript's share of the gene's
reads is taken per fish. Fish with fewer than MIN_READS reads for the gene are
left out; the gene is tested when >= MIN_FISH fish of each ecotype remain.
Share is regressed on parasitism and ecotype, and the gene's statistic is the
largest |t| for ecotype over its transcripts. Its p-value comes from N_PERM
shuffles of ecotype within parasitized and within non-parasitized fish, so it
needs no assumption about how shares are distributed.
"""
import collections
import csv
import os
import sys

import numpy as np

MIN_READS, MIN_FISH, N_PERM = 20, 8, 5000

qdir, tx2g_f, map_f, genes_f, out = sys.argv[1:6]
want = {}
for r in csv.DictReader(open(genes_f), delimiter="\t"):
    want.setdefault(r["gene"], r)
tx2g = {}
for l in open(tx2g_f):
    t, g = l.split()[:2]
    if g in want:
        tx2g[t] = g
runs = list(csv.DictReader(open(map_f), delimiter="\t"))
fish = sorted({r["fish"] for r in runs})
info = {r["fish"]: (r["ecotype"], r["treatment"]) for r in runs}
cnt = collections.defaultdict(lambda: np.zeros(len(fish)))
for r in runs:
    q = os.path.join(qdir, r["run"], "quant.sf")
    j = fish.index(r["fish"])
    for l in open(q):
        f = l.split("\t")
        if f[0] in tx2g:
            cnt[f[0]][j] += float(f[4])
eco = np.array([info[f][0] == "siscowet" for f in fish], dtype=float)
trt = np.array([info[f][1] == "parasitized" for f in fish], dtype=float)
rng = np.random.default_rng(1)


def tstat(Y, e, t):
    X = np.column_stack([np.ones(len(e)), t, e])
    b, *_ = np.linalg.lstsq(X, Y, rcond=None)
    res = Y - X @ b
    s2 = (res ** 2).sum(0) / (len(e) - 3)
    v = np.linalg.inv(X.T @ X)[2, 2]
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.nan_to_num(b[2] / np.sqrt(s2 * v))


rows = []
for g in want:
    txs = sorted(t for t in tx2g if tx2g[t] == g)
    if len(txs) < 2:
        rows.append((g, len(txs), 0, "", "", "", "", "", "one transcript"))
        continue
    C = np.array([cnt[t] for t in txs]).T                     # fish x transcripts
    tot = C.sum(1)
    k = tot >= MIN_READS
    if (k & (eco == 1)).sum() < MIN_FISH or (k & (eco == 0)).sum() < MIN_FISH:
        rows.append((g, len(txs), int(k.sum()), "", "", "", "", "", "too few reads"))
        continue
    S = C[k] / tot[k][:, None]
    e, t = eco[k], trt[k]
    obs = tstat(S, e, t)
    top = int(np.argmax(np.abs(obs)))
    hits = 0
    for _ in range(N_PERM):
        p = e.copy()
        for v in (0, 1):
            i = np.where(t == v)[0]
            p[i] = rng.permutation(p[i])
        hits += np.abs(tstat(S, p, t)).max() >= np.abs(obs).max() - 1e-12
    rows.append((g, len(txs), int(k.sum()), txs[top].replace("rna-", ""), f"{S[e == 0, top].mean():.3f}",
                 f"{S[e == 1, top].mean():.3f}", f"{obs[top]:.2f}", f"{(hits + 1) / (N_PERM + 1):.4f}", ""))

with open(out, "w") as o:
    o.write("peak\tchromosome\tconfirmed_in_wild\tgene\tproduct\ttranscripts\tfish_used\ttranscript_most_changed"
            "\tshare_lean\tshare_siscowet\tt_ecotype\tp_permutation\tnote\n")
    for r in sorted(rows, key=lambda r: float(r[7]) if r[7] else 9):
        w = want[r[0]]
        o.write(f"{w['peak']}\t{w['chromosome']}\t{w['confirmed_in_wild']}\t{r[0]}\t{w['product']}\t" + "\t".join(map(str, r[1:])) + "\n")
