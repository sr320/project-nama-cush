#!/usr/bin/env python3
"""chr38 IGF1 region (SaNama_1.0 NC_052344.1): methylation and genotypes per fish.

The literature pass (metadata/literature_notes.md) put four independent signals here: SNV scan
peak 2 (18.8-19.1 Mb, 73 near-fixed SNVs in IGF1), a Smith et al. 2026 siscowet SNP with infinite
-log10 p at 18,907,951, the Euclide et al. 2022 lipid QTL naming igf1, and Bernos et al. 2024
Great Slave Lake outliers at 18.08-18.65 Mb. This asks, for 17.0-21.6 Mb:

  1. Do the four lean and four siscowet fish differ in CpG methylation, in 1 kb windows and at
     each gene's promoter (TSS -2 kb to +0.5 kb, strand aware) and body?
  2. Per fish, at the near-fixed SNVs from the scan, what does DeepVariant call? This shows whether
     every fish carries its ecotype's haplotype or some are heterozygous (bc2073 in particular).
  3. Which near-fixed SNVs fall in IGF1 exons, CDS or promoter, and which create or destroy a CpG?

Inputs in <in_dir> (cut from the gannet files on raven with tabix and samtools faidx):
  <fish>.cpg.chr38.bed.gz   modkit pileup rows (col 10 valid reads, col 12 methylated reads)
  <fish>.chr38.g.vcf.gz     DeepVariant gVCF (reference blocks give hom-ref calls; GQ >= MIN_GQ)
  near_fixed.tsv            variants/snv_scan/SaNama_1.0/snv_scan_near_fixed.SaNama_1.0.tsv
  chr38.gff                 RefSeq genomic.gff rows for the region
  region.fa                 reference sequence of the region (header NC_052344.1:START-END)
Usage: 03.2-chr38-igf1.py <in_dir> <out_dir>
"""
import gzip
import os
import sys
from collections import defaultdict

import numpy as np

LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
ALL = LEAN + SISC
CHROM = "NC_052344.1"
WIN = 1000
MIN_READS = 10      # valid reads per fish over a feature (sum across its CpGs)
MIN_CPG = 3
MIN_DIFF = 0.25
IGF1 = "LOC120031740"

ind, outd = sys.argv[1], sys.argv[2]
os.makedirs(outd, exist_ok=True)

# reference
hdr, *seq = open(f"{ind}/region.fa").read().split("\n")
r0 = int(hdr.split(":")[1].split("-")[0])          # 1-based start of region
ref = "".join(seq).upper()
def base(pos):                                     # 1-based
    return ref[pos - r0]
r1 = r0 + len(ref) - 1

# genes and IGF1 features
genes = {}
feat = defaultdict(list)
for line in open(f"{ind}/chr38.gff"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
    s, e = int(f[3]), int(f[4])
    if f[2] == "gene" and a.get("gene_biotype") == "protein_coding":
        genes[a["Name"]] = {"start": s, "end": e, "strand": f[6], "product": ""}
    if f[2] == "mRNA" and a.get("gene") in genes and not genes[a["gene"]]["product"]:
        genes[a["gene"]]["product"] = a.get("product", "").split(" isoform")[0]
    if a.get("gene") == IGF1 and f[2] in ("exon", "CDS"):
        feat[f[2]].append((s, e))

# methylation: per fish, CpG -> (valid, methylated)
meth = {}
for fish in ALL:
    d = {}
    with gzip.open(f"{ind}/{fish}.cpg.chr38.bed.gz", "rt") as fh:
        for line in fh:
            f = line.split("\t")
            d[int(f[1]) + 1] = (int(f[9]), int(f[11]))   # 1-based C position
    meth[fish] = d
pos_all = np.array(sorted(set().union(*[set(m) for m in meth.values()])))

def frac(fish, s, e):
    """methylated fraction over CpGs in [s, e]; None if too few reads or CpGs."""
    m = meth[fish]
    v = mm = n = 0
    lo, hi = np.searchsorted(pos_all, [s, e + 1])
    for p in pos_all[lo:hi]:
        if p in m and m[p][0] > 0:
            v += m[p][0]; mm += m[p][1]; n += 1
    if n < MIN_CPG or v < MIN_READS:
        return None, v
    return mm / v, v

def compare(vals):
    l = [vals[f] for f in LEAN]; s = [vals[f] for f in SISC]
    if None in l or None in s:
        return None, None, None, ""
    lm, sm = np.mean(l), np.mean(s)
    sep = "yes" if (min(s) > max(l) or min(l) > max(s)) else "no"
    return lm, sm, sm - lm, sep

def fmt(x):
    return "" if x is None else f"{x:.3f}"

# 1. 1 kb windows
wrows = []
for ws in range(r0 // WIN * WIN, r1, WIN):
    vals = {f: frac(f, ws + 1, ws + WIN)[0] for f in ALL}
    lm, sm, d, sep = compare(vals)
    if d is None:
        continue
    dmw = "yes" if (abs(d) >= MIN_DIFF and sep == "yes") else "no"
    wrows.append([ws, ws + WIN] + [fmt(vals[f]) for f in ALL] + [fmt(lm), fmt(sm), fmt(d), sep, dmw])
with open(f"{outd}/meth_windows_1kb.tsv", "w") as o:
    o.write("\t".join(["start", "end"] + ALL + ["lean_mean", "siscowet_mean", "diff_s_minus_l", "separated", "dmw"]) + "\n")
    for r in wrows:
        o.write("\t".join(map(str, r)) + "\n")

# 2. promoters and gene bodies
grows = []
for name, g in sorted(genes.items(), key=lambda x: x[1]["start"]):
    tss = g["start"] if g["strand"] == "+" else g["end"]
    prom = (tss - 2000, tss + 500) if g["strand"] == "+" else (tss - 500, tss + 2000)
    for part, (s, e) in (("promoter", prom), ("body", (g["start"], g["end"]))):
        vals = {f: frac(f, s, e)[0] for f in ALL}
        lm, sm, d, sep = compare(vals)
        grows.append([name, g["product"], g["strand"], part, s, e] + [fmt(vals[f]) for f in ALL]
                     + [fmt(lm), fmt(sm), fmt(d), sep])
with open(f"{outd}/meth_genes.tsv", "w") as o:
    o.write("\t".join(["gene", "product", "strand", "part", "start", "end"] + ALL
                      + ["lean_mean", "siscowet_mean", "diff_s_minus_l", "separated"]) + "\n")
    for r in grows:
        o.write("\t".join(map(str, r)) + "\n")

# 3. genotypes at near-fixed SNVs
nf = []
for line in open(f"{ind}/near_fixed.tsv"):
    f = line.rstrip("\n").split("\t")
    if f[0] == CHROM and r0 <= int(f[1]) <= r1:
        nf.append((int(f[1]), f[2], f[3], f[4], f[5], f[6], f[7]))
MIN_GQ = 10
gt = {fish: {} for fish in ALL}       # variant records
blocks = {fish: [] for fish in ALL}   # hom-ref blocks (start, end)
for fish in ALL:
    with gzip.open(f"{ind}/{fish}.chr38.g.vcf.gz", "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            p = int(f[1])
            val = dict(zip(f[8].split(":"), f[9].split(":")))
            g = val.get("GT", "./.").replace("|", "/")
            gq = int(val["GQ"]) if val.get("GQ", ".").isdigit() else 0
            alts = [a for a in f[4].split(",") if a != "<*>"]
            if not alts:
                if g == "0/0" and gq >= MIN_GQ:
                    end = int(f[7].split("END=")[1].split(";")[0]) if "END=" in f[7] else p
                    blocks[fish].append((p, end))
                continue
            if gq >= MIN_GQ:
                gt[fish][p] = (f[3], alts, g)
    blocks[fish].sort()
bstart = {fish: np.array([b[0] for b in blocks[fish]]) for fish in ALL}

def call(fish, p, rb, ab):
    """copies of the alt allele ab at p, or None if no confident call."""
    c = gt[fish].get(p)
    if c:
        if c[0] != rb:
            return None
        a = c[2].split("/")
        if "." in a:
            return None
        if c[2] == "0/0":
            return 0
        if ab not in c[1]:
            return None
        ai = str(c[1].index(ab) + 1)
        if not all(x in ("0", ai) for x in a):
            return None
        return a.count(ai)
    i = np.searchsorted(bstart[fish], p, side="right") - 1
    if i >= 0 and blocks[fish][i][0] <= p <= blocks[fish][i][1]:
        return 0
    return None

def in_any(p, ivs):
    return any(s <= p <= e for s, e in ivs)
ig = genes[IGF1]
ig_prom = (ig["end"] - 500, ig["end"] + 2000)       # minus strand
srows = []
for p, rb, ab, la, lr, sa, sr in nf:
    # which allele is siscowet: the alt if siscowet carries it
    sisc_alt = int(sa) / max(int(sr), 1) > int(la) / max(int(lr), 1)
    row = [p, rb, ab, "alt" if sisc_alt else "ref"]
    calls = []
    for fish in ALL:
        n = call(fish, p, rb, ab)
        calls.append("." if n is None else str(n if sisc_alt else 2 - n))
    # context
    where = []
    if ig["start"] <= p <= ig["end"]:
        where.append("IGF1:" + ("CDS" if in_any(p, feat["CDS"]) else "exon" if in_any(p, feat["exon"]) else "intron"))
    elif ig_prom[0] <= p <= ig_prom[1]:
        where.append("IGF1:promoter")
    for name, g in genes.items():
        if name != IGF1 and g["start"] <= p <= g["end"]:
            where.append(name)
    # CpG change: is either allele part of a CpG?
    left, right = base(p - 1), base(p + 1)
    cpg_ref = (rb == "C" and right == "G") or (rb == "G" and left == "C")
    cpg_alt = (ab == "C" and right == "G") or (ab == "G" and left == "C")
    cpg = "lost_in_alt" if cpg_ref and not cpg_alt else "gained_in_alt" if cpg_alt and not cpg_ref else ""
    srows.append(row + calls + [";".join(where), cpg])
with open(f"{outd}/near_fixed_genotypes.tsv", "w") as o:
    o.write("\t".join(["pos", "ref", "alt", "siscowet_allele"] + [f"{f}_sisc_copies" for f in ALL] + ["location", "cpg_change"]) + "\n")
    for r in srows:
        o.write("\t".join(map(str, r)) + "\n")

# summary
summ = []
summ.append(("region", f"{CHROM}:{r0}-{r1}"))
summ.append(("windows_testable", len(wrows)))
summ.append(("windows_dmw", sum(r[-1] == "yes" for r in wrows)))
summ.append(("near_fixed_snvs", len(srows)))
for i, fish in enumerate(ALL):
    c = [r[4 + i] for r in srows]
    called = [x for x in c if x in ("0", "1", "2")]
    summ.append((f"{fish}_called", len(called)))
    for k in ("0", "1", "2"):
        summ.append((f"{fish}_sisc_copies_{k}", sum(x == k for x in called)))
loc = defaultdict(int)
for r in srows:
    for w in r[-2].split(";"):
        if w.startswith("IGF1"):
            loc[w] += 1
for k, v in sorted(loc.items()):
    summ.append((f"near_fixed_{k}", v))
summ.append(("near_fixed_cpg_lost_in_alt", sum(r[-1] == "lost_in_alt" for r in srows)))
summ.append(("near_fixed_cpg_gained_in_alt", sum(r[-1] == "gained_in_alt" for r in srows)))
with open(f"{outd}/summary.tsv", "w") as o:
    o.write("metric\tvalue\n")
    for k, v in summ:
        o.write(f"{k}\t{v}\n")
print(open(f"{outd}/summary.tsv").read())
