#!/usr/bin/env python3
"""Per scan peak: which haplotype do the charr outgroups share alleles with?

  04.9-outgroup-by-peak.py <baseline.sites.tsv> <peak_effects.peaks.tsv> <out.tsv>

From the per-SNV outgroup patterns of 04.8 (brook trout, Arctic charr, Dolly
Varden; L = lean allele, S = siscowet allele). Counts, per peak and outside
peaks, the SNVs where all three agree and those where exactly one outgroup
carries the other allele. SNVs in one peak are linked, so a peak is close to a
single observation; read the columns across peaks, not as independent sites.
"""
import collections
import csv
import sys

sites, peaks_f, out = sys.argv[1:4]
pk = {r["peak"]: r for r in csv.DictReader(open(peaks_f), delimiter="\t")}
g = collections.defaultdict(collections.Counter)
for r in csv.DictReader(open(sites), delimiter="\t"):
    g[r["peak"] or "outside"][r["pattern"][:3]] += 1
with open(out, "w") as o:
    o.write("region\tconfirmed_in_wild\tsnvs\tinformative\tall_lean_allele\tall_siscowet_allele\tarctic_charr_with_lean\tarctic_charr_with_siscowet"
            "\tbrook_trout_with_siscowet\tbrook_trout_with_lean\tdolly_varden_with_siscowet\tdolly_varden_with_lean\tshare_one_outgroup_differs\n")
    def key(k):
        c = g[k]
        return (k != "outside", -(c["SLS"] + c["LSL"]))
    for k in sorted(g, key=key):
        c = g[k]
        inf = sum(v for p, v in c.items() if set(p) <= set("LS"))
        split = inf - c["LLL"] - c["SSS"]
        p = pk.get(k)
        name = "Outside peaks" if k == "outside" else f"{p['chromosome']} {int(p['start']) / 1e6:.1f}-{int(p['end']) / 1e6:.1f} Mb"
        o.write(f"{name}\t{p['confirmed_in_wild'] if p else ''}\t{sum(c.values())}\t{inf}\t{c['LLL']}\t{c['SSS']}\t{c['SLS']}\t{c['LSL']}"
                f"\t{c['SLL']}\t{c['LSS']}\t{c['LLS']}\t{c['SSL']}\t{split / inf if inf else 0:.2f}\n")
