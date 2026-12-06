#!/usr/bin/env python3
"""Within-fish (cis) test at chr38 differentially methylated windows, using siscowet bc2071.

bc2071 is heterozygous (one lean, one siscowet haplotype) at near-fixed SNVs from 19.17 to
20.31 Mb (analyses/03-chr38-igf1/near_fixed_genotypes.tsv); the other seven fish are homozygous for
their ecotype's haplotype. Inside one fish, tissue, age and environment are shared, so if the reads
carrying the lean haplotype are methylated like leans and those carrying the siscowet haplotype like
siscowets, the difference follows the sequence on that chromosome copy (cis).

Each read overlapping a window (+- FLANK) is assigned to a haplotype by the alleles it shows at
bc2071's heterozygous near-fixed SNVs: lean or siscowet when at least MIN_SITES sites agree and at
most one disagrees, otherwise unassigned. CpG 5mC calls come from the read's MM/ML tags (pysam
modified_bases, 5mC on C+ and C-), counted at reference CpGs: methylated when the call probability
is >= 0.7, unmethylated when <= 0.3; calls in between are dropped as ambiguous.
Strands are combined onto the C of the CpG.

Usage (raven, python with pysam):
  03.3-chr38-cis-bc2071.py <bam_or_url> <near_fixed_genotypes.tsv> <region.fa> <out.tsv> START:END [START:END ...]
Writes <out.tsv> (per window and haplotype) and <out>.reads.tsv (per read: haplotype evidence and 5mC).
START:END are 0-based half-open, as the 1 kb window starts in meth_windows_1kb.tsv.
"""
import sys
from collections import defaultdict

import pysam

CHROM = "NC_052344.1"
FLANK = 0
MIN_SITES = 2
MIN_MAPQ = 20

bam_path, nf_path, fa_path, out_path = sys.argv[1:5]
windows = [tuple(int(x) for x in w.split(":")) for w in sys.argv[5:]]

hdr, *seq = open(fa_path).read().split("\n")
r0 = int(hdr.split(":")[1].split("-")[0])
ref = "".join(seq).upper()
def is_cpg_c(p0):                       # 0-based reference position of a C in CpG
    i = p0 + 1 - r0
    return 0 <= i < len(ref) - 1 and ref[i] == "C" and ref[i + 1] == "G"

# heterozygous near-fixed sites in bc2071: pos(1-based) -> (lean base, siscowet base)
het = {}
for line in open(nf_path):
    f = line.rstrip("\n").split("\t")
    if f[0] == "pos":
        cols = f; continue
    row = dict(zip(cols, f))
    if row["bc2071_sisc_copies"] != "1" or len(row["ref"]) != 1 or len(row["alt"]) != 1:
        continue
    sisc_is_alt = row["siscowet_allele"] == "alt"
    lean_b = row["ref"] if sisc_is_alt else row["alt"]
    sisc_b = row["alt"] if sisc_is_alt else row["ref"]
    het[int(row["pos"]) - 1] = (lean_b, sisc_b)
het_pos = sorted(het)

bam = pysam.AlignmentFile(bam_path, "rb")
rows = []
reads_out = []
for ws, we in windows:
    counts = defaultdict(lambda: [0, 0])      # hap -> [methylated, total] calls in window
    nreads = defaultdict(int)
    for rd in bam.fetch(CHROM, ws - FLANK, we + FLANK):
        if rd.is_secondary or rd.is_supplementary or rd.mapping_quality < MIN_MAPQ:
            continue
        pairs = dict((r, q) for q, r in rd.get_aligned_pairs(matches_only=True))
        qs = rd.query_sequence
        agree = defaultdict(int)
        for p in het_pos:
            if p < rd.reference_start or p >= rd.reference_end:
                continue
            q = pairs.get(p)
            if q is None:
                continue
            b = qs[q]
            if b == het[p][0]:
                agree["lean"] += 1
            elif b == het[p][1]:
                agree["siscowet"] += 1
        if agree["lean"] >= MIN_SITES and agree["siscowet"] <= 1:
            hap = "lean"
        elif agree["siscowet"] >= MIN_SITES and agree["lean"] <= 1:
            hap = "siscowet"
        else:
            hap = "unassigned"
        nreads[hap] += 1
        q2r = {q: r for r, q in pairs.items()}
        rm = [0, 0]
        mb = rd.modified_bases or {}
        for (base, strand, code), calls in mb.items():
            if code != "m":
                continue
            for q, prob in calls:
                r = q2r.get(q)
                if r is None:
                    continue
                c = r if strand == 0 else r - 1           # C of the CpG on the forward strand
                if not (ws <= c < we) or not is_cpg_c(c):
                    continue
                pr = (prob + 0.5) / 256
                if 0.3 < pr < 0.7:
                    continue
                counts[hap][0] += pr >= 0.5
                counts[hap][1] += 1
                rm[0] += pr >= 0.5
                rm[1] += 1
        if rm[1]:
            reads_out.append([ws, we, rd.query_name, hap, agree['lean'], agree['siscowet'], rm[1], rm[0], f'{rm[0] / rm[1]:.3f}'])
    for hap in ("lean", "siscowet", "unassigned"):
        m, t = counts[hap]
        rows.append([ws, we, hap, nreads[hap], t, m, f"{m / t:.3f}" if t else ""])
with open(out_path, "w") as o:
    o.write("start\tend\thaplotype\treads\tcpg_calls\tmethylated_calls\tfraction\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
with open(out_path.replace('.tsv', '') + '.reads.tsv', 'w') as o:
    o.write("start\tend\tread\thaplotype\tlean_sites\tsiscowet_sites\tcpg_calls\tmethylated_calls\tfraction\n")
    for r in reads_out:
        o.write("\t".join(map(str, r)) + "\n")
print(open(out_path).read())
