#!/usr/bin/env python3
"""Liver methylation at the scan peaks: does it differ by ecotype, and does it follow the haplotype?

  04.15-peak-methylation-cis.py <near_fixed_variants.tsv> <peak_effects.peaks.tsv> <bam_dir> <out_prefix>

near_fixed_variants.tsv: chrom, pos, ref, alt, siscowet_allele=<base> (the 10,898 near-fixed SNVs)
bam_dir: <fish>.bam, HiFi reads with MM/ML 5mC tags, aligned to SaNama_1.0 (python needs pysam)

Every read with mapping quality >= 20 in a peak is given a haplotype from the
near-fixed SNVs it covers: siscowet when >= MIN_MARK are covered and >= 80 %
carry the siscowet allele, lean when >= 80 % carry the lean allele, otherwise
unassigned. CpG calls come from the read's MM/ML tags: methylated at
probability >= 0.7, unmethylated at <= 0.3, others dropped; a call is placed
in the 1 kb window of its reference position.

Two comparisons per window:

  between fish   fish that carry one haplotype only (>= 90 % of assigned
                 reads) are grouped by that haplotype, whatever their ecotype
                 label, and the window's methylated fraction is taken per
                 fish (>= MIN_CALLS calls). diff_fish = mean of siscowet-
                 haplotype fish minus mean of lean-haplotype fish; needs
                 >= 2 fish a side. no_overlap says every fish of one group is
                 above every fish of the other.
  within fish    in a fish carrying both haplotypes (each >= 25 % of assigned
                 reads) the same fraction is taken per haplotype (>= MIN_READS
                 reads and >= MIN_CALLS calls each). diff_within = siscowet
                 haplotype minus lean haplotype, in one liver.

If methylation follows the haplotype (cis), diff_within tracks diff_fish. If
it follows the fish (trans, or family), diff_within is near zero where
diff_fish is large.

Writes <out_prefix>.fish.tsv (reads per haplotype per fish and peak),
<out_prefix>.windows.tsv and <out_prefix>.peaks.tsv (per peak: windows, windows
with |diff_fish| >= 0.25 and no overlap, and over those and over all windows
the within-fish differences set against the between-fish ones).
"""
import collections
import csv
import sys

import numpy as np
import pysam

FISH = ["bc2041", "bc2068", "bc2069", "bc2070", "bc2071", "bc2072", "bc2073", "bc2096"]
MIN_MARK, MIN_READS, MIN_CALLS, WIN, BIG = 2, 3, 10, 1000, 0.25
var_f, peaks_f, bam_dir, out = sys.argv[1:5]
acc = lambda c: "NC_0523%02d.1" % (6 + int(c.replace("chr", "")))
mark = collections.defaultdict(dict)
for r in csv.reader(open(var_f), delimiter="\t"):
    sa = r[4].split("=")[1]
    mark[r[0]][int(r[1]) - 1] = (sa, r[3] if sa == r[2] else r[2])        # 0-based -> (siscowet, lean)

fo = open(out + ".fish.tsv", "w")
fo.write("region\tfish\treads\tsiscowet_haplotype\tlean_haplotype\tunassigned\tcarries\n")
wo = open(out + ".windows.tsv", "w")
wo.write("region\twindow_start\tsiscowet_hap_fish\tlean_hap_fish\tmean_siscowet_hap\tmean_lean_hap\tdiff_fish\tno_overlap\t"
         "within_fish\tsiscowet_hap_in_fish\tlean_hap_in_fish\tdiff_within\treads_siscowet_hap\treads_lean_hap\n")
po = open(out + ".peaks.tsv", "w")
po.write("region\tconfirmed_in_wild\tfish_siscowet_hap\tfish_lean_hap\tfish_both\twindows_compared\twindows_differing\t"
         "differing_with_within_fish\tsame_sign\tmean_diff_fish_there\tmean_diff_within_there\tall_windows_with_both\tcorrelation_all\n")
bams = {f: pysam.AlignmentFile(f"{bam_dir}/{f}.bam") for f in FISH}

for p in csv.DictReader(open(peaks_f), delimiter="\t"):
    c, a, b = acc(p["chromosome"]), int(p["start"]), int(p["end"])
    name = f"{p['chromosome']} {a / 1e6:.1f}-{b / 1e6:.1f} Mb"
    m = {k: v for k, v in mark[c].items() if a <= k < b}
    nwin = (b - a) // WIN
    cnt = {}                                              # fish -> hap -> [meth, unmeth, reads] per window
    carries = {}
    for fish in FISH:
        t = {h: np.zeros((3, nwin), dtype=np.int32) for h in "SL"}
        n = collections.Counter()
        for rd in bams[fish].fetch(c, a, b):
            if rd.mapping_quality < 20 or rd.is_secondary or rd.is_supplementary:
                continue
            ref = rd.get_reference_positions(full_length=True)
            seq = rd.query_sequence
            s = l = 0
            for q, rp in enumerate(ref):
                if rp in m:
                    s += seq[q] == m[rp][0]; l += seq[q] == m[rp][1]
            h = "S" if s + l >= MIN_MARK and s >= 0.8 * (s + l) else "L" if s + l >= MIN_MARK and l >= 0.8 * (s + l) else "U"
            n[h] += 1
            if h == "U":
                continue
            seen = set()
            for (base, strand, mod), calls in rd.modified_bases.items():
                if mod != "m":
                    continue
                for q, ml in calls:
                    rp = ref[q]
                    if rp is None or not a <= rp < b or not (ml >= 178 or ml <= 77):
                        continue
                    w = (rp - a) // WIN
                    t[h][0 if ml >= 178 else 1, w] += 1
                    seen.add(w)
            for w in seen:
                t[h][2, w] += 1
        cnt[fish] = t
        tot = n["S"] + n["L"]
        carries[fish] = ("none" if tot < 4 else "siscowet" if n["S"] >= 0.9 * tot else "lean" if n["L"] >= 0.9 * tot else
                         "both" if min(n["S"], n["L"]) >= 0.25 * tot else "unclear")
        fo.write(f"{name}\t{fish}\t{sum(n.values())}\t{n['S']}\t{n['L']}\t{n['U']}\t{carries[fish]}\n")
    Sf = [f for f in FISH if carries[f] == "siscowet"]
    Lf = [f for f in FISH if carries[f] == "lean"]
    Bf = [f for f in FISH if carries[f] == "both"]
    frac = lambda x, w: x[0, w] / (x[0, w] + x[1, w]) if x[0, w] + x[1, w] >= MIN_CALLS else None
    rows = []
    for w in range(nwin):
        vs = [v for v in (frac(cnt[f]["S"], w) for f in Sf) if v is not None]
        vl = [v for v in (frac(cnt[f]["L"], w) for f in Lf) if v is not None]
        d = no = None
        if len(vs) >= 2 and len(vl) >= 2:
            d = np.mean(vs) - np.mean(vl)
            no = min(vs) > max(vl) or max(vs) < min(vl)
        within = []
        for f in Bf:
            x, y = cnt[f]["S"], cnt[f]["L"]
            if x[2, w] >= MIN_READS and y[2, w] >= MIN_READS and frac(x, w) is not None and frac(y, w) is not None:
                within.append((f, frac(x, w), frac(y, w), x[2, w], y[2, w]))
        if d is None and not within:
            continue
        for f, fs, fl, rs, rl in within or [("", None, None, "", "")]:
            g = lambda v: "" if v is None else f"{v:.2f}"
            wo.write(f"{name}\t{a + w * WIN}\t{len(vs)}\t{len(vl)}\t{g(np.mean(vs) if vs else None)}\t{g(np.mean(vl) if vl else None)}\t{g(d)}\t"
                     f"{'' if no is None else 'yes' if no else 'no'}\t{f}\t{g(fs)}\t{g(fl)}\t{g(None if fs is None else fs - fl)}\t{rs}\t{rl}\n")
        rows.append((d, no, np.mean([fs - fl for _, fs, fl, _, _ in within]) if within else None))
    comp = [r for r in rows if r[0] is not None]
    dif = [r for r in comp if abs(r[0]) >= BIG and r[1]]
    dw = [r for r in dif if r[2] is not None]
    both = [r for r in comp if r[2] is not None]
    cor = np.corrcoef([r[0] for r in both], [r[2] for r in both])[0, 1] if len(both) >= 10 else float("nan")
    po.write(f"{name}\t{p['confirmed_in_wild']}\t{' '.join(Sf)}\t{' '.join(Lf)}\t{' '.join(Bf)}\t{len(comp)}\t{len(dif)}\t{len(dw)}\t"
             f"{sum(np.sign(r[0]) == np.sign(r[2]) for r in dw)}\t" +
             (f"{np.mean([abs(r[0]) for r in dw]):.2f}\t{np.mean([r[2] * np.sign(r[0]) for r in dw]):.2f}" if dw else "\t") +
             f"\t{len(both)}\t{cor:.2f}\n")
    po.flush(); fo.flush(); wo.flush()
