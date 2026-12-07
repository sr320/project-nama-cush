#!/usr/bin/env python3
"""Which allele is ancestral at the IGF-I and ptprc differences?

  04.7-outgroup-polarise.py <peak_effects.variants.tsv> <sites.tsv> <SaNama.fa> <out_prefix> <name=outgroup.fa> ...

For each scan peak named in PEAKS the SaNama_1.0 sequence of the peak, with
PAD bp either side, is aligned to each outgroup genome (minimap2 -x asm20, the
peak as query). Salmonids carry two copies of most regions from their genome
duplication, so only primary alignments on the outgroup sequence that takes
the most aligned bases are used; that is the orthologous copy as long as the
assembly contains it. The outgroup base at every near-fixed SNV (04.1) is read
from the alignment, on the SaNama_1.0 strand.

An SNV's ancestral allele is called when at least MIN_OUT outgroups are aligned
there and all aligned outgroups carry the same one of its two alleles. The
other allele is then derived, and the row says whether lean or siscowet
carries it.

The deletions in sites.tsv (name, chrom, start, length; 04.6) are scored by
the share of the deleted stretch that aligns in each outgroup: near 1 means
the outgroup has the sequence, so siscowet lost it; near 0 with alignments on
both sides means the outgroup lacks it, so lean and the reference gained it.

Writes <out_prefix>.snvs.tsv, .deletions.tsv and .summary.tsv.
"""
import collections
import csv
import re
import subprocess
import sys

MINIMAP2 = "/home/sr320/miniconda3/envs/syri_env/bin/minimap2"
PEAKS = {"4": "ptprc peak, chr10", "5": "IGF-I peak, chr38"}
PAD, MIN_OUT, THREADS = 20000, 2, 8
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

var_f, sites_f, fa, out = sys.argv[1:5]
outgroups = [a.split("=", 1) for a in sys.argv[5:]]
acc = lambda c: "NC_0523%02d.1" % (6 + int(c.replace("chr", "")))

snv = collections.defaultdict(list)
for r in csv.DictReader(open(var_f), delimiter="\t"):
    if r["peak"] in PEAKS:
        snv[r["peak"]].append(r)
dels = [(r[0], r[1], int(r[2]), int(r[3])) for r in csv.reader(open(sites_f), delimiter="\t") if r and not r[0].startswith("#")]

base = collections.defaultdict(dict)        # (peak, outgroup) -> SaNama position -> outgroup base ("-" = gap)
info = {}
region = {}
for pk, rows in snv.items():
    c = acc(rows[0]["chromosome"])
    a, b = min(int(r["pos"]) for r in rows) - PAD, max(int(r["pos"]) for r in rows) + PAD
    region[pk] = (c, a, b)
    q = f"{out}.peak{pk}.fa"
    with open(q, "w") as o:
        subprocess.run(["samtools", "faidx", fa, f"{c}:{a}-{b}"], stdout=o, check=True)
    for name, og in outgroups:
        paf = subprocess.run([MINIMAP2, "-x", "asm20", "-c", "--cs", "-t", str(THREADS), og, q],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True).stdout
        aln = [l.split("\t") for l in paf.splitlines() if "tp:A:P" in l]
        tot = collections.Counter()
        for f in aln:
            tot[f[5]] += int(f[9])
        if not tot:
            info[(pk, name)] = ("", 0, 0.0)
            continue
        best = tot.most_common(1)[0][0]
        m = bl = 0
        d = base[(pk, name)]
        for f in sorted((f for f in aln if f[5] == best), key=lambda f: int(f[9])):   # longest written last
            m += int(f[9]); bl += int(f[10])
            qs, qe, strand = int(f[2]), int(f[3]), f[4]
            cs = [x for x in f[12:] if x.startswith("cs:Z:")][0][5:]
            # walk the alignment in target order; on the minus strand the query runs backwards
            qp = qs if strand == "+" else qe - 1
            step = 1 if strand == "+" else -1
            fix = (lambda x: x.upper()) if strand == "+" else (lambda x: x.upper().translate(COMP))
            for op, val in re.findall(r"([:*+\-~])([0-9a-z]+)", cs):
                if op == ":":
                    for _ in range(int(val)):
                        d[a + qp] = "="
                        qp += step
                elif op == "*":                       # *<target><query>
                    d[a + qp] = fix(val[0])
                    qp += step
                elif op == "+":                       # in the query (SaNama) only
                    for _ in val:
                        d[a + qp] = "-"
                        qp += step
                # "-": in the outgroup only, no SaNama position
        info[(pk, name)] = (best, m, m / bl if bl else 0.0)

names = [n for n, _ in outgroups]
counts = collections.defaultdict(collections.Counter)
with open(out + ".snvs.tsv", "w") as o:
    o.write("region\tchromosome\tpos\tref\talt\tsiscowet_allele\teffect\tgene\tchange_ref_to_alt\t" + "\t".join(names) +
            "\toutgroups_aligned\tancestral\tderived_in\n")
    for pk in sorted(snv):
        for r in snv[pk]:
            p = int(r["pos"])
            obs = []
            for n in names:
                x = base[(pk, n)].get(p)
                obs.append("" if x is None else r["ref"] if x == "=" else x)
            got = [x for x in obs if x]
            anc = der = ""
            if len(got) >= MIN_OUT and len(set(got)) == 1 and got[0] in (r["ref"], r["alt"]):
                anc = got[0]
                der = "siscowet" if anc != r["siscowet_allele"] else "lean"
            elif len(got) >= MIN_OUT:
                der = "unresolved"
            else:
                der = "not aligned"
            counts[(pk, "coding" if r["effect"] in ("missense", "nonsense") else "other")][der] += 1
            o.write(f"{PEAKS[pk]}\t{r['chromosome']}\t{p}\t{r['ref']}\t{r['alt']}\t{r['siscowet_allele']}\t{r['effect']}\t{r['gene']}"
                    f"\t{r['change_ref_to_alt']}\t" + "\t".join(x or "." for x in obs) + f"\t{len(got)}\t{anc}\t{der}\n")

with open(out + ".deletions.tsv", "w") as o:
    o.write("deletion\tchromosome\tstart\tlength\t" + "\t".join(f"{n}_share_aligned\t{n}_flanks_aligned" for n in names) + "\treading\n")
    for name, c, s, L in dels:
        pk = [k for k, (rc, a, b) in region.items() if rc == c and a <= s <= b]
        if not pk:
            continue
        row, shares = [], []
        for n in names:
            d = base[(pk[0], n)]
            inside = sum(d.get(p, "-") != "-" for p in range(s, s + L)) / L
            fl = sum(d.get(p, "-") != "-" for p in list(range(s - 500, s)) + list(range(s + L, s + L + 500))) / 1000
            row += [f"{inside:.2f}", f"{fl:.2f}"]
            if fl >= 0.5:
                shares.append(inside)
        if len(shares) < MIN_OUT:
            reading = "not resolved"
        elif all(x >= 0.7 for x in shares):
            reading = "outgroups have the sequence: lost in siscowet"
        elif all(x <= 0.3 for x in shares):
            reading = "outgroups lack the sequence: gained in lean and the reference"
        else:
            reading = "outgroups disagree"
        o.write(f"{name}\tchr{int(c[7:9]) - 6}\t{s}\t{L}\t" + "\t".join(row) + f"\t{reading}\n")

with open(out + ".summary.tsv", "w") as o:
    o.write("region\tclass\tsnvs\tderived_in_siscowet\tderived_in_lean\tunresolved\tnot_aligned\n")
    for (pk, cl), c in sorted(counts.items()):
        o.write(f"{PEAKS[pk]}\t{cl}\t{sum(c.values())}\t{c['siscowet']}\t{c['lean']}\t{c['unresolved']}\t{c['not aligned']}\n")
    o.write("#\n# outgroup alignments (region, outgroup, sequence used, aligned bases, identity)\n")
    for (pk, n), (t, m, i) in sorted(info.items()):
        o.write(f"# {PEAKS[pk]}\t{n}\t{t}\t{m}\t{i:.3f}\n")
