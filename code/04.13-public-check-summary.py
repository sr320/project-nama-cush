#!/usr/bin/env python3
"""Do the protein, coding-indel and splice-region differences hold in the public genomes?

  04.13-public-check-summary.py <hifi.read_counts.tsv> <wgs.read_counts.tsv> <out.tsv>

Both inputs come from 04.12 run on analyses/04-public-check/variants.tsv, once
on our eight HiFi fish and once on the six public genomes (PRJNA1077361, three
lean and three siscowet). For each variant the share of reads carrying the
siscowet allele is taken per fish (fish with fewer than MIN reads are left
out) and averaged within ecotype. A variant "holds" in the public genomes when
that mean is at least HOLD higher in the siscowet than in the lean fish. With
three fish a side this is coarse: 0.5 is, for example, three siscowet
homozygotes against one lean homozygote, one heterozygote and one fish without
the allele.
"""
import collections
import csv
import sys

MIN, HOLD = 2, 0.5
hifi_f, wgs_f, out = sys.argv[1:4]

def load(f):
    d = collections.OrderedDict()
    for r in csv.DictReader(open(f), delimiter="\t"):
        lab = r["label"].split()
        sa = lab[-1].split("=")[1]
        a, rf = int(r["alt_reads"]), int(r["ref_reads"])
        s = a if sa == r["alt"] else rf
        d.setdefault((r["chrom"], r["pos"], r["ref"], r["alt"]) + tuple(lab[:4]), []).append((r["sample"], r["group"], s, a + rf))
    return d

hifi, wgs = load(hifi_f), load(wgs_f)
mean = lambda v, g: (lambda x: sum(x) / len(x) if x else float("nan"))([s / n for _, gg, s, n in v if gg == g and n >= MIN])
with open(out, "w") as o:
    o.write("peak\tchromosome\tpos\tref\talt\teffect\tgene\tdetail\tour_lean\tour_siscowet\tpublic_lean\tpublic_siscowet\t"
            "public_lean_share\tpublic_siscowet_share\tholds_in_public\n")
    for k, v in wgs.items():
        cells = lambda v, g: " ".join(f"{s}/{n}" for _, gg, s, n in v if gg == g)
        ml, ms = mean(v, "lean"), mean(v, "siscowet")
        o.write(f"{k[4][4:]}\tchr{int(k[0][7:9]) - 6}\t{k[1]}\t{k[2]}\t{k[3]}\t{k[5]}\t{k[6]}\t{k[7].replace('_', ' ')}\t"
                f"{cells(hifi[k], 'lean')}\t{cells(hifi[k], 'siscowet')}\t{cells(v, 'lean')}\t{cells(v, 'siscowet')}\t"
                f"{ml:.2f}\t{ms:.2f}\t{'yes' if ms - ml >= HOLD else 'no'}\n")
