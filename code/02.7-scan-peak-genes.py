#!/usr/bin/env python3
"""Genes under the peaks of the SNV ecotype scan.

  02.7-scan-peak-genes.py <snv_scan_near_fixed.tsv> <genomic.gff> <reference_name> <out_dir>

Near-fixed SNVs (from 02.6) are counted in 100 kb windows. A window with at
least MIN_SITES of them is a peak window; peak windows that touch are merged
into one region. Every annotated gene overlapping a region is listed with the
number of near-fixed SNVs inside the gene itself.

Writes snv_scan_peaks.<ref>.tsv (one row per region) and
snv_scan_peak_genes.<ref>.tsv (one row per gene).
"""
import bisect
import collections
import re
import sys
import urllib.parse

WIN = 100_000
MIN_SITES = 50

sites_f, gff, ref, out = sys.argv[1:5]

pos = collections.defaultdict(list)       # chrom -> sorted positions
sign = collections.defaultdict(list)      # +1 siscowet carries the variant, -1 lean
for line in list(open(sites_f))[1:]:
    f = line.rstrip("\n").split("\t")
    pos[f[0]].append(int(f[1]))
    sign[f[0]].append(1 if float(f[8]) > 0 else -1)

regions = []                              # (chrom, start, end)
for c in pos:
    n = collections.Counter(p // WIN for p in pos[c])
    run = None
    for w in sorted(k for k, v in n.items() if v >= MIN_SITES):
        if run and w == run[1] + 1:
            run[1] = w
        else:
            if run:
                regions.append((c, run[0] * WIN, (run[1] + 1) * WIN))
            run = [w, w]
    if run:
        regions.append((c, run[0] * WIN, (run[1] + 1) * WIN))


def count(c, a, b):
    i, j = bisect.bisect_left(pos[c], a), bisect.bisect_right(pos[c], b)
    s = sign[c][i:j]
    return j - i, s.count(1), s.count(-1)


chrname, genes, product = {}, collections.defaultdict(list), {}
for line in open(gff):
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    if f[2] == "region":
        m = re.search(r"chromosome=([^;]+)", f[8])
        if m:
            chrname[f[0]] = "chr" + m.group(1)
    elif f[2] in ("gene", "pseudogene") and f[0] in pos:
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        genes[f[0]].append((int(f[3]), int(f[4]), a.get("Name", ""), a.get("gene_biotype", f[2]),
                            a.get("ID", "")))
    elif f[2] in ("mRNA", "lnc_RNA", "transcript") and f[0] in pos:
        # RefSeq puts the product name on the transcript, not the gene
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if "product" in a:
            p_ = re.sub(r"%2C transcript variant X\d+", "", a["product"])
            product.setdefault(a.get("Parent", ""), urllib.parse.unquote(p_))

regions.sort(key=lambda r: -count(r[0], r[1] + 1, r[2])[0])
with open(f"{out}/snv_scan_peaks.{ref}.tsv", "w") as o, open(f"{out}/snv_scan_peak_genes.{ref}.tsv", "w") as g:
    o.write("reference\tpeak\tchromosome\taccession\tstart\tend\tnear_fixed\tsiscowet_allele\tlean_allele\tgenes\tprotein_coding\tgene_names\n")
    g.write("reference\tpeak\tchromosome\taccession\tgene\tbiotype\tstart\tend\tnear_fixed_in_gene\tdescription\n")
    for k, (c, a, b) in enumerate(regions, 1):
        n, ns, nl = count(c, a + 1, b)
        hit = sorted(x for x in genes[c] if x[0] <= b and x[1] > a)
        pc = [x for x in hit if x[3] == "protein_coding"]
        o.write(f"{ref}\t{k}\t{chrname.get(c, c)}\t{c}\t{a}\t{b}\t{n}\t{ns}\t{nl}\t{len(hit)}\t{len(pc)}\t"
                + ",".join(x[2] for x in pc) + "\n")
        for s, e, name, bt, gid in hit:
            desc = product.get(gid, "")
            g.write(f"{ref}\t{k}\t{chrname.get(c, c)}\t{c}\t{name}\t{bt}\t{s}\t{e}\t{count(c, s, e)[0]}\t{desc}\n")
