#!/usr/bin/env python3
"""Place the peak windows of the siscowet-reference SNV scan on SaNama_1.0.

  02.9-place-siscowet-peaks.py list  <snv_scan_windows_1Mb.siscowet_prepurge.tsv>
      prints the contigs that have a 1 Mb window with >= MIN_SITES near-fixed SNVs
  02.9-place-siscowet-peaks.py place <windows.tsv> <contigs_vs_SaNama.paf> <snv_scan_peaks.SaNama_1.0.tsv> <out.tsv>

The contigs from `list` are aligned to SaNama_1.0 between the two steps:
  samtools faidx <siscowet.fa> -r contigs.txt > peak_contigs.fa
  minimap2 -x asm5 -c -t 8 <SaNama.fa> peak_contigs.fa > contigs_vs_SaNama.paf

For each peak window, alignments (mapping quality >= 20) overlapping the window
are projected onto SaNama_1.0. The window is placed on the chromosome carrying
most of its aligned bases; the interval given is the span of those alignments
on that chromosome. `sanama_peak` names the SaNama_1.0 scan peak (02.7) that
the interval overlaps, if any.
"""
import collections
import csv
import sys

MIN_SITES = 100
MIN_MAPQ = 20


def peak_windows(path):
    for r in csv.DictReader(open(path), delimiter="\t"):
        if int(r["near_fixed"]) >= MIN_SITES:
            yield r["chrom"], int(r["start"]), int(r["end"]), int(r["near_fixed"])


if sys.argv[1] == "list":
    print("\n".join(sorted({w[0] for w in peak_windows(sys.argv[2])})))
    sys.exit()

win_f, paf, peaks_f, out = sys.argv[2:6]
aln = collections.defaultdict(list)          # contig -> (qs, qe, target, ts, te)
qlen = {}
for line in open(paf):
    f = line.split("\t")
    qlen[f[0]] = int(f[1])
    if int(f[11]) >= MIN_MAPQ:
        aln[f[0]].append((int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8])))
peaks = [(r["accession"], int(r["start"]), int(r["end"]), r["peak"], r["chromosome"])
         for r in csv.DictReader(open(peaks_f), delimiter="\t")]
chrname = {p[0]: p[4] for p in peaks}

rows = []
for c, s, e, n in peak_windows(win_f):
    e = min(e, qlen.get(c, e))
    by = collections.defaultdict(lambda: [0, [], []])
    for qs, qe, t, ts, te in aln[c]:
        ov = min(qe, e) - max(qs, s)
        if ov > 0:
            by[t][0] += ov
            by[t][1].append(ts)
            by[t][2].append(te)
    if not by:
        rows.append((n, c, s, e, "", "", "", 0.0, ""))
        continue
    t, (bp, a, b) = max(by.items(), key=lambda kv: kv[1][0])
    lo, hi = min(a), max(b)
    hit = [f"{p[3]} ({p[4]} {p[1] / 1e6:.1f}-{p[2] / 1e6:.1f} Mb)" for p in peaks if p[0] == t and p[1] < hi and p[2] > lo]
    rows.append((n, c, s, e, t, lo, hi, bp / max(e - s, 1), "; ".join(hit)))

with open(out, "w") as o:
    o.write("contig\twindow_start\twindow_end\tnear_fixed\tsanama_accession\tsanama_start\tsanama_end\tfraction_of_window_aligned\tsanama_peak\n")
    for n, c, s, e, t, lo, hi, fr, hit in sorted(rows, reverse=True):
        o.write(f"{c}\t{s}\t{e}\t{n}\t{t}\t{lo}\t{hi}\t{fr:.2f}\t{hit}\n")
