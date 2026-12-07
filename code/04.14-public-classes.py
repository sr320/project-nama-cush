#!/usr/bin/env python3
"""Sort every near-fixed SNV by what the six public genomes carry.

  04.14-public-classes.py <wgs.read_counts.tsv> <peak_effects.peaks.tsv> <out_prefix>

The input is 04.12 run on all near-fixed SNVs of the scan (02.6) in the six
public genomes (PRJNA1077361; three lean, three siscowet, wild Lake Superior
fish). Per SNV the share of reads with the siscowet allele is taken per fish
(fish with fewer than MIN reads left out; at least two fish needed per ecotype)
and averaged within ecotype, giving L for the public leans and S for the
public siscowet.

  holds                 S - L >= 0.5
  all siscowet allele   L and S both >= 0.75: the public leans carry what our
                        siscowet carry, so our leans (and the reference fish)
                        are the odd ones out
  all lean allele       L and S both <= 0.25: our siscowet are the odd ones out
  reversed              L - S >= 0.5
  mixed                 anything else (the allele is at middling frequency in
                        both public groups)
  not covered

Writes <out_prefix>.sites.tsv.gz, <out_prefix>.by_peak.tsv (the 34 scan peaks,
plus all peaks confirmed in wild fish, other peaks, and outside peaks) and
<out_prefix>.by_chrom.tsv.
"""
import collections
import csv
import gzip
import sys

MIN = 2
CLASSES = ["holds", "all siscowet allele", "all lean allele", "reversed", "mixed", "not covered"]
counts_f, peaks_f, out = sys.argv[1:4]
acc = lambda c: "NC_0523%02d.1" % (6 + int(c.replace("chr", "")))
peaks = collections.defaultdict(list)
order = []
for p in csv.DictReader(open(peaks_f), delimiter="\t"):
    name = f"{p['chromosome']} {int(p['start']) / 1e6:.1f}-{int(p['end']) / 1e6:.1f} Mb"
    peaks[acc(p["chromosome"])].append((int(p["start"]), int(p["end"]), name, p["confirmed_in_wild"]))
    order.append(name)

site = collections.OrderedDict()
for r in csv.DictReader(open(counts_f), delimiter="\t"):
    sa = r["label"].split("=")[1]
    a, rf = int(r["alt_reads"]), int(r["ref_reads"])
    site.setdefault((r["chrom"], int(r["pos"]), r["ref"], r["alt"], sa), {"lean": [], "siscowet": []})[r["group"]].append((a if sa == r["alt"] else rf, a + rf))

by = collections.defaultdict(collections.Counter)
with gzip.open(out + ".sites.tsv.gz", "wt") as o:
    o.write("chrom\tpos\tref\talt\tsiscowet_allele\tpeak\tpublic_lean\tpublic_siscowet\tlean_share\tsiscowet_share\tclass\n")
    for (c, pos, ref, alt, sa), g in site.items():
        sh = {k: [s / n for s, n in v if n >= MIN] for k, v in g.items()}
        if len(sh["lean"]) < 2 or len(sh["siscowet"]) < 2:
            cl, L, S = "not covered", float("nan"), float("nan")
        else:
            L, S = sum(sh["lean"]) / len(sh["lean"]), sum(sh["siscowet"]) / len(sh["siscowet"])
            cl = ("holds" if S - L >= 0.5 else "all siscowet allele" if min(L, S) >= 0.75 else
                  "all lean allele" if max(L, S) <= 0.25 else "reversed" if L - S >= 0.5 else "mixed")
        pk = next(((n, w) for s, e, n, w in peaks.get(c, []) if s < pos <= e), None)
        keys = ["all near-fixed SNVs", f"chr{int(c[7:9]) - 6}"] + ([pk[0], "peaks confirmed in wild fish" if pk[1] == "yes" else "other peaks"] if pk else ["outside peaks"])
        for k in keys:
            by[k][cl] += 1
        cells = lambda v: " ".join(f"{s}/{n}" for s, n in v)
        o.write(f"{c}\t{pos}\t{ref}\t{alt}\t{sa}\t{pk[0] if pk else ''}\t{cells(g['lean'])}\t{cells(g['siscowet'])}\t{L:.2f}\t{S:.2f}\t{cl}\n")

def write(f, keys, first):
    with open(f, "w") as o:
        o.write(first + "\tsnvs\t" + "\t".join(c.replace(" ", "_") for c in CLASSES) + "\tshare_holds\tshare_all_siscowet_allele\tshare_all_lean_allele\n")
        for k in keys:
            n = sum(by[k].values())
            cov = n - by[k]["not covered"]
            o.write(f"{k}\t{n}\t" + "\t".join(str(by[k][c]) for c in CLASSES) +
                    "".join(f"\t{by[k][c] / cov:.2f}" if cov else "\t" for c in CLASSES[:3]) + "\n")

write(out + ".by_peak.tsv", ["all near-fixed SNVs", "outside peaks", "peaks confirmed in wild fish", "other peaks"] + order, "region")
write(out + ".by_chrom.tsv", [f"chr{i}" for i in range(1, 43) if by[f"chr{i}"]], "chromosome")
