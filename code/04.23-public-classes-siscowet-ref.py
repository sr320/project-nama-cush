#!/usr/bin/env python3
"""The public-genome classes of 04.14, for the scan run on the siscowet assembly.

  04.23-public-classes-siscowet-ref.py <wgs.read_counts.siscowet.tsv> <regions_on_siscowet.cores.tsv> <out_prefix>

The input is 04.12 run on the near-fixed SNVs of the siscowet-reference scan
(02.6 on siscowet_prepurge) in the six public genomes aligned to that assembly
(04.20). Classes and thresholds are those of 04.14: per SNV the share of reads
with the siscowet allele, per fish with >= 2 reads, averaged within ecotype (at
least two fish each) to L and S; holds when S - L >= 0.5, and so on.

cores.tsv gives the four top regions in contig coordinates (region, contig,
start, end), lifted from SaNama_1.0 with the alignment blocks of 04.19.

Writes <out_prefix>.sites.tsv.gz and <out_prefix>.summary.tsv (all SNVs, each
region, and SNVs outside the four regions).
"""
import collections
import csv
import gzip
import sys

MIN = 2
CLASSES = ["holds", "all siscowet allele", "all lean allele", "reversed", "mixed", "not covered"]
counts_f, cores_f, out = sys.argv[1:4]
cores = [(r["contig"], int(r["start"]), int(r["end"]), r["region"]) for r in csv.DictReader(open(cores_f), delimiter="\t")]

site = collections.OrderedDict()
for r in csv.DictReader(open(counts_f), delimiter="\t"):
    sa = r["label"].split("=")[1]
    a, rf = int(r["alt_reads"]), int(r["ref_reads"])
    site.setdefault((r["chrom"], int(r["pos"]), r["ref"], r["alt"], sa), {"lean": [], "siscowet": []})[r["group"]].append((a if sa == r["alt"] else rf, a + rf))

by = collections.defaultdict(collections.Counter)
with gzip.open(out + ".sites.tsv.gz", "wt") as o:
    o.write("contig\tpos\tref\talt\tsiscowet_allele\tregion\tlean_share\tsiscowet_share\tclass\n")
    for (c, pos, ref, alt, sa), g in site.items():
        sh = {k: [s / n for s, n in v if n >= MIN] for k, v in g.items()}
        if len(sh["lean"]) < 2 or len(sh["siscowet"]) < 2:
            cl, L, S = "not covered", float("nan"), float("nan")
        else:
            L, S = sum(sh["lean"]) / len(sh["lean"]), sum(sh["siscowet"]) / len(sh["siscowet"])
            cl = ("holds" if S - L >= 0.5 else "all siscowet allele" if min(L, S) >= 0.75 else
                  "all lean allele" if max(L, S) <= 0.25 else "reversed" if L - S >= 0.5 else "mixed")
        reg = next((n for k, s, e, n in cores if k == c and s <= pos <= e), "")
        for k in ("all near-fixed SNVs", reg or "outside the four regions"):
            by[k][cl] += 1
        o.write(f"{c}\t{pos}\t{ref}\t{alt}\t{sa}\t{reg}\t{L:.2f}\t{S:.2f}\t{cl}\n")

with open(out + ".summary.tsv", "w") as o:
    o.write("set\tsnvs\tcovered\t" + "\t".join(c.replace(" ", "_") for c in CLASSES[:-1]) + "\tshare_holding\n")
    for k in ["all near-fixed SNVs"] + [n for _, _, _, n in cores] + ["outside the four regions"]:
        n = sum(by[k].values())
        cov = n - by[k]["not covered"]
        o.write(f"{k}\t{n}\t{cov}\t" + "\t".join(str(by[k][c]) for c in CLASSES[:-1]) + f"\t{by[k]['holds'] / cov if cov else float('nan'):.2f}\n")
