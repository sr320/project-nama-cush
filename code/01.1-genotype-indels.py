#!/usr/bin/env python3
"""Count reads supporting and not supporting given deletions/insertions, per HiFi fish.

A read supports the variant if its CIGAR has an indel of the same type within TOL bp of
the position and within 20 % of the length. A read is a reference read if it is a MAPQ>=20
primary alignment that spans the site by FLANK bp on both sides with no indel >= 30 bp of
that type in the window. Usage: 01.1-genotype-indels.py <bam_dir> <sites.tsv> > out.tsv
sites.tsv: name, type (DEL|INS), chrom, pos, length (tab-separated, no header)
"""
import re, subprocess, sys
from pathlib import Path
BAMDIR = Path(sys.argv[1])
SAMPLES = {"bc2041": "lean", "bc2068": "lean", "bc2069": "lean", "bc2070": "lean",
           "bc2071": "siscowet", "bc2072": "siscowet", "bc2073": "siscowet", "bc2096": "siscowet"}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TOL, FLANK, MINQ = 50, 100, 20
print("site\ttype\tchrom\tpos\tlength\tsample\tecotype\talt_reads\tref_reads\tother_reads\talt_fraction\tcall")
for line in open(sys.argv[2]):
    if not line.strip() or line.startswith("#"): continue
    name, typ, chrom, pos, length = line.split()[:5]
    pos, length = int(pos), int(length)
    lo, hi = pos - FLANK, pos + (length if typ == "DEL" else 0) + FLANK
    for s, eco in SAMPLES.items():
        alt = ref = other = 0
        out = subprocess.run(["samtools", "view", "-F", "0x900", "-q", str(MINQ), str(BAMDIR / f"{s}.bam"),
                              f"{chrom}:{lo}-{hi}"], capture_output=True, text=True).stdout
        for rec in out.splitlines():
            f = rec.split("\t", 6)
            r = int(f[3]); start = r; hit = big = False
            for n, o in CIG.findall(f[5]):
                n = int(n)
                if o in "ID" and n >= 30 and lo - TOL <= r <= hi + TOL:
                    if o == typ[0] and abs(r - pos) <= TOL and abs(n - length) <= 0.2 * length: hit = True
                    elif o == typ[0]: big = True
                if o in "MDN=X": r += n
            if hit: alt += 1
            elif start <= lo and r >= hi:
                if big: other += 1
                else: ref += 1
        n = alt + ref
        frac = alt / n if n else float("nan")
        call = "no_data" if n < 2 else "0/0" if frac < 0.15 else "1/1" if frac > 0.85 else "0/1"
        if n < 6 and call in ("0/0", "1/1"): call += "?"      # too few reads to exclude a heterozygote
        print(f"{name}\t{typ}\t{chrom}\t{pos}\t{length}\t{s}\t{eco}\t{alt}\t{ref}\t{other}\t{frac:.2f}\t{call}")
