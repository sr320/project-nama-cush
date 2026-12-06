#!/usr/bin/env python3
"""Methylation by haplotype in siscowet bc2071 over chr38 17.0-21.6 Mb, from WhatsHap phasing.

03.6-chr38-phase-bc2071.sh phased bc2071's heterozygous SNVs into blocks and tagged reads with HP
(1 or 2) and PS (block). This script:

  1. Labels each block's haplotypes lean or siscowet. For each phased SNV, the lean allele is the
     one all called leans carry homozygously (at least 3 of 4 called) when at least 2 of the
     other three siscowet (bc2072, bc2073, bc2096) are homozygous for the other allele. Each such
     SNV votes for HP1 = lean or HP1 = siscowet. A block is labelled when it has at least
     MIN_VOTES votes and at least 80 % agree; otherwise HP1/HP2 stay unlabelled. Outside bc2071's
     heterozygous near-fixed run (19.17-20.31 Mb) both copies should be siscowet and few
     diagnostic SNVs are expected.
  2. Reads 5mC per read in every 1 kb window (as 03.3: MM/ML, >= 0.7 methylated, <= 0.3 not,
     strands combined on the CpG C), summed by HP within each window.
  3. Reports, per window with at least MIN_READS tagged reads on each haplotype, the methylated
     fraction of each, their difference, and the lean-minus-siscowet difference between the
     ecotypes from meth_windows_1kb.tsv. A window where bc2071's haplotype difference matches
     the ecotype difference in sign and size points to cis.

Usage (raven, python with pysam):
  03.7-chr38-cis-phased.py <phase_dir> <chr38_dir> <meth_windows_1kb.tsv> <out_dir>
    phase_dir: bc2071.chr38.phased.vcf.gz, bc2071.chr38.haplotag.bam
    chr38_dir: <fish>.chr38.g.vcf.gz for the other seven fish, region.fa
Writes block_labels.tsv, windows_by_haplotype.tsv, summary.tsv
"""
import gzip
import os
import sys
from collections import defaultdict

import numpy as np
import pysam

CHROM = "NC_052344.1"
LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
OTHER_SISC = ["bc2072", "bc2073", "bc2096"]
MIN_GQ = 10
MIN_VOTES = 2
MIN_READS = 3
MIN_CALLS = 10      # CpG calls per haplotype per window
MIN_MAPQ = 20
WIN = 1000

phase_dir, chr_dir, win_path, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)

hdr, *seq = open(f"{chr_dir}/region.fa").read().split("\n")
r0 = int(hdr.split(":")[1].split("-")[0])
ref = "".join(seq).upper()
def is_cpg_c(p0):
    i = p0 + 1 - r0
    return 0 <= i < len(ref) - 1 and ref[i] == "C" and ref[i + 1] == "G"

# phased SNVs in bc2071: pos(1-based) -> (ref, alt, hp1 allele index, PS)
phased = {}
for rec in pysam.VariantFile(f"{phase_dir}/bc2071.chr38.phased.vcf.gz"):
    s = rec.samples[0]
    if not s.phased or "PS" not in s or s["PS"] is None:
        continue
    phased[rec.pos] = (rec.ref, rec.alts[0], s["GT"][0], s["PS"])

# other fish: genotype at those positions (variant records or hom-ref gVCF blocks)
def load(fish):
    var, blocks = {}, []
    with gzip.open(f"{chr_dir}/{fish}.chr38.g.vcf.gz", "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            p = int(f[1])
            v = dict(zip(f[8].split(":"), f[9].split(":")))
            g = v.get("GT", "./.").replace("|", "/")
            gq = int(v["GQ"]) if v.get("GQ", ".").isdigit() else 0
            if gq < MIN_GQ:
                continue
            alts = [a for a in f[4].split(",") if a != "<*>"]
            if not alts:
                if g == "0/0":
                    end = int(f[7].split("END=")[1].split(";")[0]) if "END=" in f[7] else p
                    blocks.append((p, end))
                continue
            var[p] = (f[3], alts, g)
    blocks.sort()
    return var, blocks, np.array([b[0] for b in blocks])
gts = {f: load(f) for f in LEAN + OTHER_SISC}

def allele(fish, p, rb, ab):
    """'ref'/'alt' if homozygous for one of the two, 'het', or None."""
    var, blocks, bs = gts[fish]
    c = var.get(p)
    if c:
        if c[0] != rb:
            return None
        a = c[2].split("/")
        if "." in a:
            return None
        if c[2] == "0/0":
            return "ref"
        if ab not in c[1]:
            return None
        ai = str(c[1].index(ab) + 1)
        if not all(x in ("0", ai) for x in a):
            return None
        n = a.count(ai)
        return "alt" if n == 2 else "het"
    i = np.searchsorted(bs, p, side="right") - 1
    if i >= 0 and blocks[i][0] <= p <= blocks[i][1]:
        return "ref"
    return None

votes = defaultdict(lambda: [0, 0])     # PS -> [HP1 lean, HP1 siscowet]
ps_span = defaultdict(lambda: [10**12, 0, 0])
for p, (rb, ab, hp1, ps) in phased.items():
    sp = ps_span[ps]; sp[0] = min(sp[0], p); sp[1] = max(sp[1], p); sp[2] += 1
    la = [allele(f, p, rb, ab) for f in LEAN]
    sa = [allele(f, p, rb, ab) for f in OTHER_SISC]
    lc = [x for x in la if x is not None]
    if len(lc) < 3 or "het" in lc or len(set(lc)) != 1:
        continue
    lean_al = lc[0]
    sisc_al = "alt" if lean_al == "ref" else "ref"
    if sum(x == sisc_al for x in sa) < 2 or lean_al in sa:
        continue
    hp1_al = "ref" if hp1 == 0 else "alt"
    votes[ps][0 if hp1_al == lean_al else 1] += 1

label = {}
with open(f"{out}/block_labels.tsv", "w") as o:
    o.write("phase_set\tfrom\tto\tsnvs\tvotes_hp1_lean\tvotes_hp1_siscowet\thp1\thp2\n")
    for ps in sorted(ps_span):
        a, b = votes[ps]
        h1 = h2 = ""
        if a + b >= MIN_VOTES and max(a, b) >= 0.8 * (a + b):
            h1, h2 = ("lean", "siscowet") if a > b else ("siscowet", "lean")
            label[ps] = {1: h1, 2: h2}
        o.write(f"{ps}\t{ps_span[ps][0]}\t{ps_span[ps][1]}\t{ps_span[ps][2]}\t{a}\t{b}\t{h1}\t{h2}\n")

# ecotype differences per window
eco = {}
for line in open(win_path):
    f = line.rstrip("\n").split("\t")
    if f[0] == "start":
        cols = f; continue
    r = dict(zip(cols, f))
    eco[int(r["start"])] = (r["diff_s_minus_l"], r["dmw"])

# per-read methylation, by window and haplotype
cnt = defaultdict(lambda: [0, 0])      # (win, ps, hp) -> [meth, calls]
nrd = defaultdict(set)
bam = pysam.AlignmentFile(f"{phase_dir}/bc2071.chr38.haplotag.bam", "rb")
for rd in bam.fetch(CHROM):
    if rd.is_secondary or rd.is_supplementary or rd.mapping_quality < MIN_MAPQ:
        continue
    if not rd.has_tag("HP"):
        continue
    hp, ps = rd.get_tag("HP"), rd.get_tag("PS")
    q2r = dict(rd.get_aligned_pairs(matches_only=True))
    for (base, strand, code), calls in (rd.modified_bases or {}).items():
        if code != "m":
            continue
        for q, prob in calls:
            r = q2r.get(q)
            if r is None:
                continue
            c = r if strand == 0 else r - 1
            if not is_cpg_c(c):
                continue
            pr = (prob + 0.5) / 256
            if 0.3 < pr < 0.7:
                continue
            k = (c // WIN * WIN, ps, hp)
            cnt[k][0] += pr >= 0.5
            cnt[k][1] += 1
            nrd[k].add(rd.query_name)

rows = []
for (w, ps, hp) in sorted(cnt):
    if hp != 1 or (w, ps, 2) not in cnt:
        continue
    a, b = cnt[(w, ps, 1)], cnt[(w, ps, 2)]
    n1, n2 = len(nrd[(w, ps, 1)]), len(nrd[(w, ps, 2)])
    if min(n1, n2) < MIN_READS or min(a[1], b[1]) < MIN_CALLS:
        continue
    f1, f2 = a[0] / a[1], b[0] / b[1]
    lab = label.get(ps)
    d_sl = ""
    if lab:
        fl = f1 if lab[1] == "lean" else f2
        fs = f2 if lab[1] == "lean" else f1
        d_sl = f"{fs - fl:.3f}"
    e = eco.get(w, ("", ""))
    rows.append([w, w + WIN, ps, lab[1] if lab else "", n1, a[1], f"{f1:.3f}", n2, b[1], f"{f2:.3f}",
                 f"{f2 - f1:.3f}", d_sl, e[0], e[1]])
with open(f"{out}/windows_by_haplotype.tsv", "w") as o:
    o.write("start\tend\tphase_set\thp1_label\thp1_reads\thp1_calls\thp1_fraction\thp2_reads\thp2_calls"
            "\thp2_fraction\thp2_minus_hp1\tbc2071_sisc_minus_lean\tecotype_sisc_minus_lean\tecotype_dmw\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")

# summary
lab_rows = [r for r in rows if r[11] != ""]
dmw_rows = [r for r in rows if r[13] == "yes"]
summ = [("phased_snvs", len(phased)), ("blocks", len(ps_span)), ("blocks_labelled", len(label)),
        ("blocks_labelled_bp", sum(ps_span[p][1] - ps_span[p][0] for p in label)),
        ("windows_both_haplotypes", len(rows)), ("windows_labelled", len(lab_rows)),
        ("windows_abs_hap_diff_ge_0.25", sum(abs(float(r[10])) >= 0.25 for r in rows)),
        ("dmw_windows_testable", len(dmw_rows))]
both = [(float(r[11]), float(r[12])) for r in lab_rows if r[12] != ""]
if both:
    x, y = np.array(both).T
    summ.append(("labelled_windows_with_ecotype_diff", len(both)))
    summ.append(("corr_bc2071_vs_ecotype_diff", f"{np.corrcoef(x, y)[0, 1]:.3f}"))
    big = [(a, b) for a, b in both if abs(b) >= 0.25]
    summ.append(("labelled_ecotype_diff_ge_0.25", len(big)))
    summ.append(("of_those_same_sign_and_ge_half", sum(a * b > 0 and abs(a) >= abs(b) / 2 for a, b in big)))
with open(f"{out}/summary.tsv", "w") as o:
    o.write("metric\tvalue\n")
    for k, v in summ:
        o.write(f"{k}\t{v}\n")
print(open(f"{out}/summary.tsv").read())
print(open(f"{out}/block_labels.tsv").read())
