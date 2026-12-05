#!/usr/bin/env python3
"""Phase 1 (PLAN.md A1): read-level scan of the chr1 block from Osborne et al. 2026.

For each HiFi fish aligned to SaNama_1.0 (pbmm2, CCS preset) this reports, for a region:
  depth.tsv    mean depth of MAPQ>=20 primary alignments in windows
  splits.tsv   every read in the region with a supplementary alignment (SA tag):
               where the other piece maps
  indels.tsv   every deletion or insertion >= MIN_SV bp inside an alignment (from CIGAR)
Needs only samtools on PATH. Usage:
  01-locus-scan.py <bam_dir> <out_dir> [chrom start end]
"""
import re, subprocess, sys
from collections import defaultdict
from pathlib import Path

BAMDIR, OUT = Path(sys.argv[1]), Path(sys.argv[2])
CHROM, START, END = (sys.argv[3], int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 3 else ("NC_052307.1", 58_500_000, 60_700_000)
WIN, MIN_SV, MINQ = 10_000, 50, 20
SAMPLES = {"bc2041": "lean", "bc2068": "lean", "bc2069": "lean", "bc2070": "lean",
           "bc2071": "siscowet", "bc2072": "siscowet", "bc2073": "siscowet", "bc2096": "siscowet"}
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
OUT.mkdir(parents=True, exist_ok=True)

with open(OUT / "depth.tsv", "w") as fd, open(OUT / "splits.tsv", "w") as fs, open(OUT / "indels.tsv", "w") as fi:
    fd.write("sample\tecotype\tchrom\twin_start\tmean_depth_q20\tmean_depth_all\n")
    fs.write("sample\tecotype\tread\tpos\tend\tmapq\tstrand\tsa_chrom\tsa_pos\tsa_strand\tsa_mapq\tsa_cigar_ref_len\tclip_left\tclip_right\n")
    fi.write("sample\tecotype\tread\ttype\tchrom\tpos\tlength\tmapq\n")
    for s, eco in SAMPLES.items():
        bam = BAMDIR / f"{s}.bam"
        cov_q, cov_a = defaultdict(int), defaultdict(int)
        p = subprocess.Popen(["samtools", "view", "-F", "0x100", str(bam), f"{CHROM}:{START}-{END}"],
                             stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            f = line.split("\t", 11)
            name, flag, pos, mapq, cigar = f[0], int(f[1]), int(f[3]), int(f[4]), f[5]
            ops = [(int(n), o) for n, o in CIG.findall(cigar)]
            ref = pos
            for n, o in ops:
                if o in "M=X":
                    a, b = max(ref, START), min(ref + n, END)
                    w = a // WIN
                    while a < b:                      # add aligned bases to windows
                        e = min(b, (w + 1) * WIN)
                        cov_a[w] += e - a
                        if mapq >= MINQ: cov_q[w] += e - a
                        a, w = e, w + 1
                    ref += n
                elif o == "D":
                    if n >= MIN_SV: fi.write(f"{s}\t{eco}\t{name}\tDEL\t{CHROM}\t{ref}\t{n}\t{mapq}\n")
                    ref += n
                elif o == "I":
                    if n >= MIN_SV: fi.write(f"{s}\t{eco}\t{name}\tINS\t{CHROM}\t{ref}\t{n}\t{mapq}\n")
                elif o == "N":
                    ref += n
            m = re.search(r"\tSA:Z:(\S+)", f[11]) if len(f) > 11 else None
            if m:
                cl = ops[0][0] if ops[0][1] in "SH" else 0
                cr = ops[-1][0] if ops[-1][1] in "SH" else 0
                for sa in m.group(1).rstrip(";").split(";"):
                    c, sp, sst, scig, smq, _ = sa.split(",")
                    rl = sum(int(n) for n, o in CIG.findall(scig) if o in "MDN=X")
                    fs.write(f"{s}\t{eco}\t{name}\t{pos}\t{ref}\t{mapq}\t{'-' if flag & 16 else '+'}\t{c}\t{sp}\t{sst}\t{smq}\t{rl}\t{cl}\t{cr}\n")
        p.wait()
        for w in range(START // WIN, END // WIN):
            fd.write(f"{s}\t{eco}\t{CHROM}\t{w * WIN}\t{cov_q[w] / WIN:.2f}\t{cov_a[w] / WIN:.2f}\n")
        print(s, "done", file=sys.stderr)
