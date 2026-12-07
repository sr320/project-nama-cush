#!/usr/bin/env python3
"""Count reads carrying each allele of listed SNVs and short indels, per fish.

  04.12-variant-read-counts.py <variants.tsv> <samples.tsv> <out.tsv> [samtools]

variants.tsv: chrom, pos, ref, alt (VCF style: an indel is anchored on the base
              before it), then any label columns, which are carried through
samples.tsv:  sample, group, BAM

Reads with mapping quality >= 20, primary alignments only. For an SNV a read
counts as alt or ref by its base at the position (other bases are dropped).
For an indel a read must be aligned from 5 bp before to 5 bp after it; it is
an alt read if it has an insertion or deletion of exactly that length starting
within 5 bp of the listed position (an indel in a repeat can be written at
several positions) and a ref read otherwise. Indels longer than 50 bp are
not handled.

Used to check, in the six public genomes, the protein changes and the coding
indels and splice-region variants found in our eight fish (04.1, 04.4).
"""
import bisect
import collections
import csv
import re
import subprocess
import sys

var_f, sam_f, out = sys.argv[1:4]
samtools = sys.argv[4] if len(sys.argv) > 4 else "samtools"
variants = [r for r in csv.reader(open(var_f), delimiter="\t") if r and not r[0].startswith("#") and r[1].isdigit()]
samples = [r for r in csv.reader(open(sam_f), delimiter="\t") if r and not r[0].startswith("#")]
by_chrom = collections.defaultdict(list)
for i, v in enumerate(variants):
    by_chrom[v[0]].append((int(v[1]), v[2], v[3], i))
for c in by_chrom:
    by_chrom[c].sort()
starts = {c: [v[0] for v in vs] for c, vs in by_chrom.items()}
bed = out + ".regions.bed"                               # samtools reads the regions from a file, so any number will do
with open(bed, "w") as b:
    for c, vs in by_chrom.items():
        for pos, r, a, i in vs:
            b.write(f"{c}\t{max(0, pos - 11)}\t{pos + len(r) + 10}\n")

with open(out, "w") as o:
    o.write("chrom\tpos\tref\talt\tlabel\tsample\tgroup\talt_reads\tref_reads\n")
    for sample, group, bam in samples:
        alt, ref = collections.defaultdict(set), collections.defaultdict(set)
        p = subprocess.run([samtools, "view", "-F", "0x904", "-q", "20", "-M", "-L", bed, bam], stdout=subprocess.PIPE, universal_newlines=True)
        for line in p.stdout.splitlines():
            f = line.split("\t", 10)
            vs = by_chrom.get(f[2])
            if not vs:
                continue
            rp, qp, seq = int(f[3]), 0, f[9]
            start, blocks, indels = rp, [], []            # blocks: (ref start, ref end, query start)
            for n, c in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
                n = int(n)
                if c in "M=X":
                    blocks.append((rp, rp + n - 1, qp)); rp += n; qp += n
                elif c == "I":
                    indels.append((rp, n, "I")); qp += n
                elif c in "DN":
                    indels.append((rp, n, "D")); rp += n
                elif c == "S":
                    qp += n
            end = rp - 1
            lo = bisect.bisect_left(starts[f[2]], start - 60)
            for pos, r, a, i in vs[lo:bisect.bisect_right(starts[f[2]], end + 10)]:
                if len(r) == 1 and len(a) == 1:
                    for bs, be, bq in blocks:
                        if bs <= pos <= be:
                            b = seq[bq + pos - bs]
                            (alt if b == a else ref if b == r else collections.defaultdict(set))[i].add(f[0])
                else:
                    L, kind = abs(len(r) - len(a)), "D" if len(r) > len(a) else "I"
                    if start <= pos - 5 and end >= pos + len(r) + 5:
                        hit = any(k == kind and n == L and abs(x - (pos + 1)) <= 5 for x, n, k in indels)
                        (alt if hit else ref)[i].add(f[0])
        for i, v in enumerate(variants):
            o.write("\t".join(v[:4]) + "\t" + " ".join(v[4:]) + f"\t{sample}\t{group}\t{len(alt[i])}\t{len(ref[i] - alt[i])}\n")
