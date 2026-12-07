#!/usr/bin/env python3
"""Liver methylation on and beside sequence that one ecotype has and the other lacks.

  04.21-insertion-methylation.py <sites.tsv> <samples.tsv> <out.tsv>

sites.tsv:   name, contig, start (first base of the sequence, 1-based), length - on
             the reference that carries the sequence
samples.tsv: fish, ecotype, BAM (HiFi reads with MM/ML 5mC tags on that reference;
             python needs pysam)

Each read with mapping quality >= 20 that reaches the sequence or FLANK bp either
side is classed by its own alignment: "has" when it aligns to >= 200 bp inside
the sequence, "lacks" when a single alignment gap covers >= 80 % of it. A fish
with reads of both classes carries both alleles, so the two can be compared in
one liver.

CpG calls come from MM/ML (methylated at probability >= 0.7, unmethylated at
<= 0.3) and are counted in three places: the FLANK bp before the sequence, the
sequence itself, and the FLANK bp after it. One row per site, fish and read
class: reads, then methylated fraction and calls for each place.
"""
import collections
import csv
import sys

import pysam

FLANK, MAPQ = 2000, 20
sites_f, samples_f, out = sys.argv[1:4]
sites = [(r[0], r[1], int(r[2]), int(r[3])) for r in csv.reader(open(sites_f), delimiter="\t") if r and not r[0].startswith("#")]
samples = [r for r in csv.reader(open(samples_f), delimiter="\t") if r and not r[0].startswith("#")]

with open(out, "w") as o:
    o.write("site\tfish\tecotype\tallele\treads\tmeth_before\tcalls_before\tmeth_inside\tcalls_inside\tmeth_after\tcalls_after\n")
    for name, contig, start, length in sites:
        a, b = start - 1, start - 1 + length                 # 0-based half-open
        for fish, eco, bam in samples:
            n = collections.Counter()
            cnt = collections.defaultdict(lambda: [0, 0])    # (allele, place) -> [methylated, unmethylated]
            for rd in pysam.AlignmentFile(bam).fetch(contig, max(0, a - FLANK), b + FLANK):
                if rd.mapping_quality < MAPQ or rd.is_secondary or rd.is_supplementary:
                    continue
                inside, gap, pos = 0, 0, rd.reference_start
                for op, ln in rd.cigartuples:
                    if op in (0, 7, 8):
                        inside += max(0, min(pos + ln, b) - max(pos, a)); pos += ln
                    elif op in (2, 3):
                        gap = max(gap, min(pos + ln, b) - max(pos, a)); pos += ln
                allele = "has" if inside >= 200 else "lacks" if gap >= 0.8 * length else None
                if allele is None:
                    continue
                n[allele] += 1
                r2q = dict((q, r) for q, r in rd.get_aligned_pairs(matches_only=True))
                for (base, strand, mod), calls in rd.modified_bases.items():
                    if mod != "m":
                        continue
                    for q, ml in calls:
                        r = r2q.get(q)
                        if r is None or not (ml >= 179 or ml <= 76):
                            continue
                        place = "before" if a - FLANK <= r < a else "inside" if a <= r < b else "after" if b <= r < b + FLANK else None
                        if place:
                            cnt[(allele, place)][0 if ml >= 179 else 1] += 1
            for allele in ("has", "lacks"):
                if not n[allele]:
                    continue
                cells = []
                for place in ("before", "inside", "after"):
                    m, u = cnt[(allele, place)]
                    cells += [f"{m / (m + u):.2f}" if m + u else "", str(m + u)]
                o.write(f"{name}\t{fish}\t{eco}\t{allele}\t{n[allele]}\t" + "\t".join(cells) + "\n")
