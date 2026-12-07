#!/usr/bin/env python3
"""Variants in the scan peaks that could change a transcript rather than a protein.

  04.4-peak-splice-utr.py <snv_scan_near_fixed.tsv> <peaks.merged.vcf.gz> <snv_scan_peaks.tsv> <rad.peaks.tsv> <genomic.gff> <out_prefix>

04.1 sorted near-fixed SNVs into coding and non-coding. This looks closer at the
non-coding ones and adds small indels:

  SNVs    the near-fixed SNVs of the scan (02.6, reads required in every fish).
  indels  from the eight per-fish DeepVariant gVCFs merged over the peak regions
          (bcftools merge -g, so a fish without the variant has a reference call
          with its depth). An indel is kept when >= 3 fish of each ecotype are
          called (a reference call needs depth >= 2) and the allele frequency
          from genotypes differs by >= MIN_DIFF between lean and siscowet.

Each variant gets its most severe effect over the RefSeq transcripts:

  splice_donor, splice_acceptor   first or last 2 bases of an intron
  frameshift, inframe_indel       indel inside a CDS
  splice_region                   last or first 3 bases of an exon at a splice
                                  junction, or intron bases 3 to 8
  utr5, utr3                      exon of a coding transcript outside its CDS
  promoter_1kb                    within 1 kb upstream of a transcript start
  noncoding_exon                  exon of a transcript with no CDS

Variants with none of these (deep intronic, intergenic, or SNVs inside a CDS,
which 04.1 covers) are counted but not listed. alt_exon marks a variant in or
beside an exon that not every transcript of the gene uses.

Writes <out_prefix>.variants.tsv, .genes.tsv and .peaks.tsv.
"""
import collections
import csv
import subprocess
import sys
import urllib.parse

MIN_DIFF, MIN_FISH, MIN_REF_DP = 0.85, 3, 2
LEAN = ["bc2041", "bc2068", "bc2069", "bc2070"]
SISC = ["bc2071", "bc2072", "bc2073", "bc2096"]
RANK = ["splice_donor", "splice_acceptor", "frameshift", "inframe_indel", "splice_region", "utr5", "utr3",
        "promoter_1kb", "noncoding_exon"]
BCFTOOLS = "/home/shared/bcftools-1.14/bcftools"

nf_f, vcf, peaks_f, rad_f, gff, out = sys.argv[1:7]

conf = {r["peak"]: r["share_of_random_windows_as_high"] for r in
        csv.DictReader((l for l in open(rad_f) if not l.startswith("#")), delimiter="\t")}
peaks = list(csv.DictReader(open(peaks_f), delimiter="\t"))
for p in peaks:
    p["confirmed"] = "yes" if conf.get(p["peak"]) and float(conf[p["peak"]]) <= 0.05 else "no"
by_chrom = collections.defaultdict(list)
for p in peaks:
    by_chrom[p["accession"]].append((int(p["start"]), int(p["end"]), p))


def peak_of(c, pos):
    for a, b, p in by_chrom.get(c, []):
        if a < pos <= b:
            return p


# ---- variants: (chrom, pos, ref, alt, kind, lean, siscowet, peak)
variants = []
for r in csv.DictReader(open(nf_f), delimiter="\t"):
    p = peak_of(r["chrom"], int(r["pos"]))
    if p:
        variants.append((r["chrom"], int(r["pos"]), r["ref"], r["alt"], "SNV",
                         f"{r['lean_alt']}/{r['lean_reads']} reads", f"{r['sisc_alt']}/{r['sisc_reads']} reads", p))
names = subprocess.run([BCFTOOLS, "query", "-l", vcf], stdout=subprocess.PIPE, universal_newlines=True).stdout.split()
q = subprocess.Popen([BCFTOOLS, "query", "-i", 'TYPE="indel"', "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT:%DP:%MIN_DP]\n", vcf],
                     stdout=subprocess.PIPE, universal_newlines=True)
n_indel = 0
for line in q.stdout:
    f = line.rstrip("\n").split("\t")
    if len(f[2]) > 60 or len(f[3]) > 60:
        continue
    g = {}
    for s, x in zip(names, f[4:]):
        gt, dp, mdp = x.split(":")
        if "." in gt:
            continue
        a = gt.replace("|", "/").split("/")
        if set(a) == {"0"}:
            d = max(int(v) for v in (dp, mdp, "0") if v not in (".", ""))
            if d < MIN_REF_DP:
                continue
        g[s] = sum(v == "1" for v in a)
    l, s_ = [g[x] for x in LEAN if x in g], [g[x] for x in SISC if x in g]
    if len(l) < MIN_FISH or len(s_) < MIN_FISH:
        continue
    if abs(sum(l) / (2 * len(l)) - sum(s_) / (2 * len(s_))) < MIN_DIFF:
        continue
    p = peak_of(f[0], int(f[1]))
    if p:
        n_indel += 1
        gs = lambda fish: "".join(str(g[x]) if x in g else "." for x in fish)
        variants.append((f[0], int(f[1]), f[2], f[3], "DEL" if len(f[2]) > len(f[3]) else "INS",
                         gs(LEAN) + " genotypes", gs(SISC) + " genotypes", p))


# ---- transcripts near the peaks
def attrs(s):
    return {k: urllib.parse.unquote(v) for k, v in (x.split("=", 1) for x in s.split(";") if "=" in x)}


genes, tx, exons, cds = {}, {}, collections.defaultdict(list), collections.defaultdict(list)
for line in open(gff):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if f[0] not in by_chrom:
        continue
    s, e = int(f[3]), int(f[4])
    a = attrs(f[8])
    if f[2] in ("gene", "pseudogene"):
        if any(s <= b + 2000 and e >= a_ - 2000 for a_, b, _ in by_chrom[f[0]]):
            genes[a["ID"]] = dict(chrom=f[0], strand=f[6], name=a.get("Name", ""), product="",
                                  biotype=a.get("gene_biotype", f[2]))
    elif f[2] == "exon" and a.get("Parent") in tx:
        exons[a["Parent"]].append((s, e))
    elif f[2] == "CDS" and a.get("Parent") in tx:
        cds[a["Parent"]].append((s, e))
        g = genes[tx[a["Parent"]]]
        if a.get("product") and not g["product"]:
            g["product"] = a["product"]
    elif "Parent" in a and a["Parent"] in genes:
        tx[a["ID"]] = a["Parent"]
        if a.get("product") and not genes[a["Parent"]]["product"]:
            genes[a["Parent"]]["product"] = a["product"]
for t in exons:
    exons[t].sort()
gene_tx = collections.defaultdict(list)
for t, g in tx.items():
    if exons.get(t):
        gene_tx[g].append(t)


def ov(a, b, s, e):
    return a <= e and b >= s


def effect(c, a, b, kind, dlen):
    """Most severe effect of a change touching reference bases a..b."""
    best = None
    for gid, g in genes.items():
        if g["chrom"] != c:
            continue
        plus = g["strand"] == "+"
        for t in gene_tx[gid]:
            ex = exons[t]
            if b < ex[0][0] - 1000 or a > ex[-1][1] + 1000:
                continue
            found = []
            for i in range(len(ex) - 1):                       # introns
                s, e = ex[i][1] + 1, ex[i + 1][0] - 1
                if e - s < 4:
                    continue
                n = i + 1 if plus else len(ex) - 1 - i          # intron number in transcript order
                if ov(a, b, s, s + 1):
                    found.append(("splice_donor" if plus else "splice_acceptor", f"intron {n}", ex[i]))
                if ov(a, b, e - 1, e):
                    found.append(("splice_acceptor" if plus else "splice_donor", f"intron {n}", ex[i + 1]))
                if ov(a, b, s + 2, s + 7) or ov(a, b, e - 7, e - 2):
                    near = ex[i] if ov(a, b, s + 2, s + 7) else ex[i + 1]
                    found.append(("splice_region", f"intron {n}, 3 to 8 bases from the exon", near))
                if ov(a, b, ex[i][1] - 2, ex[i][1]):
                    found.append(("splice_region", f"last 3 bases of the exon before intron {n}" if plus else
                                  f"first 3 bases of the exon after intron {n}", ex[i]))
                if ov(a, b, ex[i + 1][0], ex[i + 1][0] + 2):
                    found.append(("splice_region", f"first 3 bases of the exon after intron {n}" if plus else
                                  f"last 3 bases of the exon before intron {n}", ex[i + 1]))
            for j, (s, e) in enumerate(ex):
                if not ov(a, b, s, e):
                    continue
                n = j + 1 if plus else len(ex) - j
                if cds.get(t):
                    lo, hi = min(x[0] for x in cds[t]), max(x[1] for x in cds[t])
                    if any(ov(a, b, x[0], x[1]) for x in cds[t]):
                        if kind != "SNV":
                            found.append(("frameshift" if dlen % 3 else "inframe_indel", f"exon {n}, {dlen} bp", (s, e)))
                    elif b < lo or a > hi:
                        five = (b < lo) == plus
                        found.append(("utr5" if five else "utr3", f"exon {n}", (s, e)))
                else:
                    found.append(("noncoding_exon", f"exon {n}", (s, e)))
            tss = ex[0][0] if plus else ex[-1][1]
            if (plus and ov(a, b, tss - 1000, tss - 1)) or (not plus and ov(a, b, tss + 1, tss + 1000)):
                found.append(("promoter_1kb", f"{abs((a if plus else b) - tss)} bp upstream", None))
            for eff, det, exon in found:
                if best is None or RANK.index(eff) < RANK.index(best[0]):
                    alt = ""
                    if exon and len(gene_tx[gid]) > 1:
                        alt = "yes" if any(exon not in exons[u] for u in gene_tx[gid]) else "no"
                    best = (eff, gid, t.replace("rna-", ""), det, alt)
    return best


rows = []
pcount = collections.defaultdict(collections.Counter)
for c, pos, ref, alt, kind, lg, sg, p in variants:
    if kind == "SNV":
        a = b = pos
    elif kind == "DEL":
        a, b = pos + 1, pos + len(ref) - 1
    else:
        a, b = pos, pos + 1
    e = effect(c, a, b, kind, abs(len(ref) - len(alt)))
    pcount[p["peak"]][kind] += 1
    if e:
        pcount[p["peak"]][e[0]] += 1
        rows.append((int(p["peak"]), p["chromosome"], p["confirmed"], pos, ref, alt, kind, lg, sg) + e)

rows.sort(key=lambda r: (r[0], r[3]))
with open(out + ".variants.tsv", "w") as o:
    o.write("peak\tchromosome\tconfirmed_in_wild\tpos\tref\talt\tkind\tlean\tsiscowet\teffect\tgene\tbiotype\tproduct\ttranscript\tdetail\talt_exon\n")
    for r in rows:
        g = genes[r[10]]
        o.write("\t".join(map(str, r[:10])) + f"\t{g['name']}\t{g['biotype']}\t{g['product']}\t{r[11]}\t{r[12]}\t{r[13]}\n")
gc = collections.defaultdict(collections.Counter)
for r in rows:
    gc[(r[0], r[1], r[2], r[10])][r[9]] += 1
with open(out + ".genes.tsv", "w") as o:
    o.write("peak\tchromosome\tconfirmed_in_wild\tgene\tbiotype\tproduct\t" + "\t".join(RANK) + "\n")
    for (pk, ch, cf, gid), c in sorted(gc.items()):
        g = genes[gid]
        o.write(f"{pk}\t{ch}\t{cf}\t{g['name']}\t{g['biotype']}\t{g['product']}\t" + "\t".join(str(c[k]) for k in RANK) + "\n")
with open(out + ".peaks.tsv", "w") as o:
    o.write("peak\tchromosome\tstart\tend\tconfirmed_in_wild\tsnvs\tindels\t" + "\t".join(RANK) + "\n")
    for p in peaks:
        c = pcount[p["peak"]]
        o.write(f"{p['peak']}\t{p['chromosome']}\t{p['start']}\t{p['end']}\t{p['confirmed']}\t{c['SNV']}\t{c['DEL'] + c['INS']}\t" +
                "\t".join(str(c[k]) for k in RANK) + "\n")
print("SNVs", sum(v[4] == "SNV" for v in variants), "indels", n_indel, "listed", len(rows))
