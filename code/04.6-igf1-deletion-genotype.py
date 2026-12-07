#!/usr/bin/env python3
"""Genotype known deletions from reads, long or short.

  04.6-igf1-deletion-genotype.py <sites.tsv> <samples.tsv> <out.tsv> [samtools]

sites.tsv:   name, chrom, start (first deleted base, 1-based), length
samples.tsv: sample, group, BAM or SAM path (a SAM is read whole, so cut it to
             the region first)

For each sample and site, fragments with mapping quality >= 20 are counted as
  deletion  - an alignment gap that starts within 30 bp of the site and is
              within 20 % of its length, or a read clipped by >= 5 bases
              where its alignment stops within 10 bp of a breakpoint on the
              outer side
  reference - otherwise, aligned without a gap of 50 bp or more from 20 bp
              before to 20 bp after either breakpoint
A fragment (read name) is counted once, as deletion if any of its alignments
says so. A long read crosses both breakpoints and a short read one, so the
reference count is the mean of the fragments crossing the left and the right
breakpoint, which keeps the share near 0.5 in a heterozygote. Depth is also reported: aligned bases per position inside the deletion
divided by the same in the 1 kb on either side, which is near 1 with no copy of
the deletion, 0.5 with one and 0 with two - unless the deleted sequence is a
repeat, where short reads map poorly and the ratio is low in every fish. Used for the two IGF-I intronic
deletions on chr38 found in the siscowet assembly (04-followup).
"""
import csv
import re
import subprocess
import sys

MAPQ, NEAR, CLIP, EDGE, FLANK = 20, 30, 5, 20, 1000
sites_f, samples_f, out = sys.argv[1:4]
samtools = sys.argv[4] if len(sys.argv) > 4 else "samtools"
sites = [(r[0], r[1], int(r[2]), int(r[3])) for r in csv.reader(open(sites_f), delimiter="\t") if r and not r[0].startswith("#")]
samples = [r for r in csv.reader(open(samples_f), delimiter="\t") if r and not r[0].startswith("#")]


def overlap(a, b, c, d):
    return max(0, min(b, d) - max(a, c) + 1)


with open(out, "w") as o:
    o.write("site\tsample\tgroup\tdeletion_fragments\treference_fragments\tdeletion_share\tdepth_inside\tdepth_flanks\tdepth_ratio\tgenotype\n")
    for name, chrom, s, L in sites:
        e = s + L - 1
        for sample, group, path in samples:
            cmd = [samtools, "view", "-F", "0x500", "-q", str(MAPQ), path]
            if not path.endswith(".sam"):
                cmd.append(f"{chrom}:{s - FLANK - 500}-{e + FLANK + 500}")
            dels, refs, inside, flank = set(), (set(), set()), 0, 0
            for line in subprocess.run(cmd, stdout=subprocess.PIPE, universal_newlines=True).stdout.splitlines():
                f = line.split("\t", 7)
                if f[2] != chrom:
                    continue
                ops = [(int(n), c) for n, c in re.findall(r"(\d+)([MIDNSHP=X])", f[5])]
                pos, blocks, gaps = int(f[3]), [], []
                start = pos
                for n, c in ops:
                    if c in "M=X":
                        pos += n
                    elif c in "DN":
                        if n >= 50:
                            blocks.append((start, pos - 1))
                            gaps.append((pos, n))
                            start = pos + n
                        pos += n
                blocks.append((start, pos - 1))
                first, last = blocks[0][0], blocks[-1][1]
                if last < s - FLANK - 500 or first > e + FLANK + 500:
                    continue
                for a, b in blocks:
                    inside += overlap(a, b, s + EDGE, e - EDGE)
                    flank += overlap(a, b, s - FLANK, s - EDGE - 1) + overlap(a, b, e + EDGE + 1, e + FLANK)
                lclip = ops[0][0] if ops[0][1] in "SH" else 0
                rclip = ops[-1][0] if ops[-1][1] in "SH" else 0
                is_del = any(abs(p - s) <= NEAR and abs(n - L) <= 0.2 * L for p, n in gaps)
                is_del |= rclip >= CLIP and abs(last - (s - 1)) <= 10
                is_del |= lclip >= CLIP and abs(first - (e + 1)) <= 10
                if is_del:
                    dels.add(f[0])
                for k, x in enumerate((s, e)):
                    if any(a <= x - EDGE and b >= x + EDGE for a, b in blocks):
                        refs[k].add(f[0])
            d = len(dels)
            r = (len(refs[0] - dels) + len(refs[1] - dels)) / 2
            di, df = inside / max(1, L - 2 * EDGE), flank / (2 * (FLANK - EDGE))
            share = d / (d + r) if d + r else float("nan")
            g = "too few reads" if d + r < 3 else "del/del" if share >= 0.85 else "ref/ref" if share <= 0.15 else "ref/del"
            o.write(f"{name}\t{sample}\t{group}\t{d}\t{r:g}\t{share:.2f}\t{di:.1f}\t{df:.1f}\t{di / df if df else float('nan'):.2f}\t{g}\n")
