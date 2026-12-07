#!/usr/bin/env python3
"""Outgroup alleles at every near-fixed SNV: are the IGF-I and ptprc peaks unusual?

  04.8-outgroup-baseline.py <snv_scan_near_fixed.tsv> <snv_scan_peaks.tsv> <rad.peaks.tsv> <SaNama.fa> <out_prefix> <name=outgroup.fa> ...

04.7 found, at the IGF-I and ptprc peaks, that when the charr outgroups disagree
it is usually Arctic charr alone that carries the lean allele. This asks the
same of all near-fixed SNVs (02.6), in peaks and outside them.

SaNama_1.0 sequence within FLANK bp of each SNV is cut out (overlapping pieces
merged, pieces longer than MAXLEN split) and aligned to each outgroup genome
with minimap2 -x asm20. Each piece uses its primary alignments on the one
outgroup sequence that takes most of its aligned bases, which picks one of the
two copies salmonids carry of most regions. The outgroup base at each SNV is
read on the SaNama_1.0 strand and written as L (the lean allele), S (the
siscowet allele), o (another base or a gap) or . (not aligned).

Writes <out_prefix>.sites.tsv (one row per SNV) and <out_prefix>.patterns.tsv
(counts of each pattern over the outgroups, by class of SNV: each peak, all
peaks confirmed in wild fish, the other peaks, outside peaks).
"""
import collections
import csv
import re
import subprocess
import sys

MINIMAP2 = "/home/sr320/miniconda3/envs/syri_env/bin/minimap2"
FLANK, MAXLEN, THREADS = 5000, 50000, 12
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

nf_f, peaks_f, rad_f, fa, out = sys.argv[1:6]
outgroups = [a.split("=", 1) for a in sys.argv[6:]]
names = [n for n, _ in outgroups]

confirmed = {r["peak"] for r in csv.DictReader((l for l in open(rad_f) if not l.startswith("#")), delimiter="\t")
             if r["share_of_random_windows_as_high"] and float(r["share_of_random_windows_as_high"]) <= 0.05}
peaks = collections.defaultdict(list)
for p in csv.DictReader(open(peaks_f), delimiter="\t"):
    peaks[p["accession"]].append((int(p["start"]), int(p["end"]), p["peak"], p["chromosome"]))

snvs = collections.defaultdict(list)
for r in csv.DictReader(open(nf_f), delimiter="\t"):
    if r["chrom"].startswith("NC_0523"):
        snvs[r["chrom"]].append(r)

pieces = []                                              # (chrom, start, end) 1-based inclusive
for c, rows in snvs.items():
    pos = sorted(int(r["pos"]) for r in rows)
    a = b = None
    for p in pos:
        if a is not None and p - FLANK <= b and p + FLANK - a <= MAXLEN:
            b = p + FLANK
        else:
            if a is not None:
                pieces.append((c, a, b))
            a, b = max(1, p - FLANK), p + FLANK
    pieces.append((c, a, b))
q = out + ".pieces.fa"
with open(out + ".regions.txt", "w") as o:
    o.write("".join(f"{c}:{a}-{b}\n" for c, a, b in pieces))
with open(q, "w") as o:
    subprocess.run(["samtools", "faidx", "-r", out + ".regions.txt", fa], stdout=o, check=True)
sys.stderr.write(f"{sum(len(v) for v in snvs.values())} SNVs in {len(pieces)} pieces, {sum(b - a + 1 for _, a, b in pieces)} bp\n")

base = {n: {} for n in names}                             # outgroup -> (chrom, pos) -> base
for name, og in outgroups:
    paf = out + f".{name}.paf"
    with open(paf, "w") as o:
        subprocess.run([MINIMAP2, "-x", "asm20", "-c", "--cs", "-t", str(THREADS), og, q], stdout=o, stderr=subprocess.DEVNULL, check=True)
    byq = collections.defaultdict(list)
    for l in open(paf):
        if "tp:A:P" in l:
            f = l.rstrip("\n").split("\t")
            byq[f[0]].append(f)
    d = base[name]
    for qn, aln in byq.items():
        c, rng = qn.rsplit(":", 1)
        a = int(rng.split("-")[0])
        tot = collections.Counter()
        for f in aln:
            tot[f[5]] += int(f[9])
        best = tot.most_common(1)[0][0]
        for f in sorted((f for f in aln if f[5] == best), key=lambda f: int(f[9])):
            qs, qe, strand = int(f[2]), int(f[3]), f[4]
            cs = [x for x in f[12:] if x.startswith("cs:Z:")][0][5:]
            qp = qs if strand == "+" else qe - 1
            step = 1 if strand == "+" else -1
            for op, val in re.findall(r"([:*+\-])([0-9a-z]+)", cs):
                if op == ":":
                    n = int(val)
                    for k in range(n):
                        d[(c, a + qp + k * step)] = "="
                    qp += n * step
                elif op == "*":
                    d[(c, a + qp)] = val[0].upper() if strand == "+" else val[0].upper().translate(COMP)
                    qp += step
                elif op == "+":
                    for _ in val:
                        d[(c, a + qp)] = "-"
                        qp += step
    sys.stderr.write(f"{name}: {len(d)} SaNama positions aligned\n")

pat = collections.defaultdict(collections.Counter)
with open(out + ".sites.tsv", "w") as o:
    o.write("chrom\tpos\tref\talt\tsiscowet_allele\tpeak\tconfirmed_in_wild\t" + "\t".join(names) + "\tpattern\n")
    for c in sorted(snvs):
        for r in snvs[c]:
            p = int(r["pos"])
            la, sa = int(r["lean_alt"]) / int(r["lean_reads"]), int(r["sisc_alt"]) / int(r["sisc_reads"])
            sis, lean = (r["alt"], r["ref"]) if sa > la else (r["ref"], r["alt"])
            pk = next((k for s, e, k, _ in peaks.get(c, []) if s < p <= e), "")
            obs, code = [], ""
            for n in names:
                x = base[n].get((c, p))
                x = None if x is None else r["ref"] if x == "=" else x
                obs.append(x or ".")
                code += "." if x is None else "L" if x == lean else "S" if x == sis else "o"
            cls = ["all"] + ([f"peak {pk}", "peaks confirmed in wild" if pk in confirmed else "other peaks"] if pk else ["outside peaks"])
            for k in cls:
                pat[k][code] += 1
            o.write(f"{c}\t{p}\t{r['ref']}\t{r['alt']}\t{sis}\t{pk}\t{'yes' if pk in confirmed else 'no' if pk else ''}\t" + "\t".join(obs) + f"\t{code}\n")

with open(out + ".patterns.tsv", "w") as o:
    o.write("class\tsnvs\tpattern_" + "_".join(names) + "\tcount\n")
    key = lambda k: (0, 0) if k == "all" else (1, 0) if k == "outside peaks" else (2, 0) if k.startswith("peaks") else (3, 0) if k == "other peaks" else (4, int(k.split()[1]))
    for k in sorted(pat, key=key):
        for code, n in pat[k].most_common():
            o.write(f"{k}\t{sum(pat[k].values())}\t{code}\t{n}\n")
