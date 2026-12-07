#!/usr/bin/env python3
"""Display tables for the cross detail (03.19) and the methylation-by-haplotype test (04.15).

  04.16-display-tables.py        (run from the repository root)

markers_display.tsv: per peak, the cross SNPs that mark the ecotype haplotype -
alternate allele frequency differing by >= 0.3 between lean and siscowet
parents, >= 10 parents genotyped a side - and the range of their within-family
t for each trait, turned so that positive means more with the siscowet-enriched
allele.

differing_windows_display.tsv: the 1 kb windows of 04.15 whose methylation
differs by >= 0.25 between fish carrying the siscowet haplotype and fish
carrying the lean one with no overlap, with the within-fish comparison where a
fish carrying both haplotypes has enough reads.
"""
import csv

A = "analyses/"
PEAKS = [("igf1peak", "chr38 18.9-19.0 Mb (IGF-I)"), ("chr38bpeak", "chr38 19.8-20.1 Mb"), ("ptprcpeak", "chr10 43.8-43.9 Mb (ptprc)"), ("chr23peak", "chr23 28.5-28.6 Mb")]
rng = lambda v: f"{min(v):.2f} to {max(v):.2f}" if v else ""
with open(A + "04-cross-detail/markers_display.tsv", "w") as o:
    o.write("region\tcross_snps\tmarker_snps\tlean_parents\tsiscowet_parents\tt_fat\tt_weight\tt_length\n")
    for f, name in PEAKS:
        rows = list(csv.DictReader(open(A + f"04-cross-detail/{f}.snps.tsv"), delimiter="\t"))
        lo, hi = (28500000, 28600000) if f == "chr23peak" else (0, 1e12)
        rows = [r for r in rows if lo < int(r["pos"]) <= hi]
        mk = []
        for r in rows:
            if int(r["lean_parents"]) < 10 or int(r["siscowet_parents"]) < 10:
                continue
            d = float(r["freq_siscowet_parents"]) - float(r["freq_lean_parents"])
            if abs(d) >= 0.3:
                s = 1 if d > 0 else -1
                fl, fs = float(r["freq_lean_parents"]), float(r["freq_siscowet_parents"])
                mk.append((fl if s > 0 else 1 - fl, fs if s > 0 else 1 - fs) + tuple(s * float(r[f"t_{t}"]) if r[f"t_{t}"] else None for t in ("fat", "weight", "length")))
        col = lambda i: [m[i] for m in mk if m[i] is not None]
        o.write(f"{name}\t{len(rows)}\t{len(mk)}\t{rng(col(0))}\t{rng(col(1))}\t{rng(col(2))}\t{rng(col(3))}\t{rng(col(4))}\n")

with open(A + "04-methylation-cis/differing_windows_display.tsv", "w") as o:
    o.write("region\twindow\tfish_siscowet_hap\tfish_lean_hap\tmeth_siscowet_hap\tmeth_lean_hap\tdifference\twithin_fish\twithin_siscowet_hap\twithin_lean_hap\twithin_difference\treads\n")
    for r in csv.DictReader(open(A + "04-methylation-cis/windows.tsv"), delimiter="\t"):
        if r["diff_fish"] and abs(float(r["diff_fish"])) >= 0.25 and r["no_overlap"] == "yes":
            s = int(r["window_start"])
            o.write("\t".join([r["region"], f"{s / 1e6:.3f}-{(s + 1000) / 1e6:.3f} Mb", r["siscowet_hap_fish"], r["lean_hap_fish"], r["mean_siscowet_hap"],
                               r["mean_lean_hap"], r["diff_fish"], r["within_fish"], r["siscowet_hap_in_fish"], r["lean_hap_in_fish"], r["diff_within"],
                               f"{r['reads_siscowet_hap']} and {r['reads_lean_hap']}" if r["within_fish"] else ""]) + "\n")
