#!/usr/bin/env python3
"""Short reads at an insertion point on the reference that lacks the inserted sequence.

  04.22-insertion-breakpoint-reads.py <sites.tsv> <samples.tsv> <out.tsv> [samtools]

sites.tsv:   name, chrom, position of the insertion point (1-based)
samples.tsv: sample, group, BAM

A fish carrying the insertion has reads that stop at the insertion point with
the rest clipped; a fish without it has reads aligned straight across. Reads
with mapping quality >= 20 are counted as
  clipped   - >= 10 clipped bases where the alignment starts or ends within
              W bp of the point
  straight  - aligned from W bp before to W bp after the point, no such clip
Used for the two insertions found on the siscowet assembly (04.19), which the
SaNama_1.0 alignments of the public genomes can only show this way.
"""
import csv
import re
import subprocess
import sys

W = 30
sites_f, samples_f, out = sys.argv[1:4]
samtools = sys.argv[4] if len(sys.argv) > 4 else "samtools"
with open(out, "w") as o:
    o.write("site\tsample\tgroup\tclipped_reads\tstraight_reads\n")
    for name, c, p in csv.reader(open(sites_f), delimiter="\t"):
        p = int(p)
        for s, g, bam in csv.reader(open(samples_f), delimiter="\t"):
            ins, ref = set(), set()
            for r in subprocess.run([samtools, "view", "-q", "20", bam, f"{c}:{p - 200}-{p + 200}"],
                                    stdout=subprocess.PIPE, universal_newlines=True).stdout.splitlines():
                f = r.split("\t")
                pos, ops = int(f[3]), re.findall(r"(\d+)([MIDNSH=X])", f[5])
                end = pos + sum(int(n) for n, x in ops if x in "MDN=X") - 1
                lc = int(ops[0][0]) if ops[0][1] in "SH" else 0
                rc = int(ops[-1][0]) if ops[-1][1] in "SH" else 0
                if (lc >= 10 and abs(pos - p) <= W) or (rc >= 10 and abs(end - p) <= W):
                    ins.add(f[0])
                elif pos <= p - W and end >= p + W and lc < 10 and rc < 10:
                    ref.add(f[0])
            o.write(f"{name}\t{s}\t{g}\t{len(ins)}\t{len(ref - ins)}\n")
