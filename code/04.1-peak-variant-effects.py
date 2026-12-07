#!/usr/bin/env python3
"""What the near-fixed SNVs in the scan peaks do to genes.

  04.1-peak-variant-effects.py <snv_scan_near_fixed.tsv> <snv_scan_peaks.tsv> <rad.peaks.tsv> <genomic.gff> <genome.fa> <out_prefix>

Every near-fixed SNV (02.6, reads required in every fish) inside a scan peak
(02.7) is given its most severe effect over the transcripts of the RefSeq
annotation:

  nonsense > missense > synonymous > UTR or non-coding exon > intron >
  within 5 kb upstream > within 5 kb downstream > intergenic

Coding effects are worked out from the reference sequence (samtools faidx) and
the CDS records, with the standard code. The siscowet allele is the one more
common in the four siscowet; SaNama_1.0 is a lean fish, so it is usually the
alternate allele. A peak counts as confirmed in wild fish when its Fst in the
RAD-seq population set (03.14) is above 95 % of random windows.

Writes <out_prefix>.variants.tsv (one row per SNV), .genes.tsv (one row per
gene) and .peaks.tsv (one row per peak). Indels and structural variants are
not included.
"""
import collections
import csv
import re
import subprocess
import sys
import urllib.parse

FLANK = 5000
RANK = ["nonsense", "missense", "synonymous", "exon_noncoding", "intron", "upstream_5kb", "downstream_5kb", "intergenic"]
CODE = dict(zip((a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
COMP = str.maketrans("ACGTacgt", "TGCAtgca")

nf_f, peaks_f, rad_f, gff, fa, out = sys.argv[1:7]

confirmed = {}
for r in csv.DictReader((l for l in open(rad_f) if not l.startswith("#")), delimiter="\t"):
    confirmed[r["peak"]] = (r["fst"], r["share_of_random_windows_as_high"])
peaks = list(csv.DictReader(open(peaks_f), delimiter="\t"))
by_chrom = collections.defaultdict(list)
for p in peaks:
    by_chrom[p["accession"]].append((int(p["start"]), int(p["end"]), p))

snv = collections.defaultdict(list)
for r in csv.DictReader(open(nf_f), delimiter="\t"):
    for a, b, p in by_chrom.get(r["chrom"], []):
        if a < int(r["pos"]) <= b:
            snv[p["peak"]].append(r)


def attrs(s):
    return {k: urllib.parse.unquote(v) for k, v in (x.split("=", 1) for x in s.split(";") if "=" in x)}


# genes, transcripts, exons and CDS near the peaks
genes, tx, exons, cds = {}, {}, collections.defaultdict(list), collections.defaultdict(list)
for line in open(gff):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if f[0] not in by_chrom:
        continue
    s, e = int(f[3]), int(f[4])
    if not any(s <= b + FLANK and e >= a - FLANK for a, b, _ in by_chrom[f[0]]) and f[2] in ("gene", "pseudogene"):
        continue
    a = attrs(f[8])
    if f[2] in ("gene", "pseudogene"):
        genes[a["ID"]] = dict(chrom=f[0], start=s, end=e, strand=f[6], name=a.get("Name", ""),
                              biotype=a.get("gene_biotype", f[2]), product="")
    elif "Parent" in a and a["Parent"] in genes:
        tx[a["ID"]] = a["Parent"]
        if a.get("product") and not genes[a["Parent"]]["product"]:
            genes[a["Parent"]]["product"] = a["product"]
    elif f[2] == "exon" and a.get("Parent") in tx:
        exons[a["Parent"]].append((s, e))
    elif f[2] == "CDS" and a.get("Parent") in tx:
        cds[a["Parent"]].append((s, e, int(f[7]) if f[7].isdigit() else 0))
        g = genes[tx[a["Parent"]]]
        if a.get("product") and not g["product"]:
            g["product"] = a["product"]

seqs = {}


def base(c, p):                                      # reference base at 1-based p, fetched 200 kb at a time
    k = (c, (p - 1) // 200000)
    if k not in seqs:
        s = k[1] * 200000
        r = subprocess.run(["samtools", "faidx", fa, f"{c}:{s + 1}-{s + 200000}"], stdout=subprocess.PIPE, universal_newlines=True)
        seqs[k] = "".join(r.stdout.split("\n")[1:]).upper()
    return seqs[k][(p - 1) % 200000]


def coding(c, pos, alt, t, strand):
    """(effect, change) of an SNV inside the CDS of transcript t, else None."""
    parts = sorted(cds[t], reverse=strand == "-")
    if not any(s <= pos <= e for s, e, _ in parts):
        return None
    coords = []                                      # genome positions in translation order
    for s, e, _ in parts:
        coords += range(s, e + 1) if strand == "+" else range(e, s - 1, -1)
    coords = coords[parts[0][2]:]                    # phase of the first CDS piece
    i = coords.index(pos)
    j = i - i % 3
    if j + 3 > len(coords):
        return None
    cod = [base(c, p) for p in coords[j:j + 3]]
    new = list(cod)
    new[i - j] = alt
    if strand == "-":
        cod = [x.translate(COMP) for x in cod]
        new = [x.translate(COMP) for x in new]
    a1, a2 = CODE.get("".join(cod), "X"), CODE.get("".join(new), "X")
    eff = "synonymous" if a1 == a2 else "nonsense" if "*" in (a1, a2) else "missense"
    return eff, f"{a1}{j // 3 + 1}{a2}"


gene_list = sorted(genes.items(), key=lambda kv: (kv[1]["chrom"], kv[1]["start"]))
gcount = collections.defaultdict(collections.Counter)
gchange = collections.defaultdict(list)
pcount = collections.defaultdict(collections.Counter)
with open(out + ".variants.tsv", "w") as o:
    o.write("peak\tchromosome\tpos\tref\talt\tsiscowet_allele\tlean_alt_fraction\tsiscowet_alt_fraction\teffect\tgene\tproduct\tchange_ref_to_alt\n")
    for p in peaks:
        for r in snv[p["peak"]]:
            pos = int(r["pos"])
            best = ("intergenic", "", "", "")
            for gid, g in gene_list:
                if g["chrom"] != r["chrom"] or g["end"] + FLANK < pos or g["start"] - FLANK > pos:
                    continue
                eff, chg = None, ""
                if g["start"] <= pos <= g["end"]:
                    eff = "intron"
                    for t in (t for t, x in tx.items() if x == gid):
                        c = coding(r["chrom"], pos, r["alt"], t, g["strand"]) if cds.get(t) else None
                        if c and (eff is None or RANK.index(c[0]) < RANK.index(eff)):
                            eff, chg = c
                        elif not c and any(s <= pos <= e for s, e in exons[t]) and RANK.index("exon_noncoding") < RANK.index(eff):
                            eff = "exon_noncoding"
                else:
                    up = (pos < g["start"]) == (g["strand"] == "+")
                    eff = "upstream_5kb" if up else "downstream_5kb"
                if RANK.index(eff) < RANK.index(best[0]):
                    best = (eff, gid, g, chg)
            la, sa = int(r["lean_alt"]) / int(r["lean_reads"]), int(r["sisc_alt"]) / int(r["sisc_reads"])
            g = best[2] or {}
            name = g.get("name", "")
            o.write(f"{p['peak']}\t{p['chromosome']}\t{pos}\t{r['ref']}\t{r['alt']}\t{r['alt'] if sa > la else r['ref']}"
                    f"\t{la:.2f}\t{sa:.2f}\t{best[0]}\t{name}\t{g.get('product', '')}\t{best[3]}\n")
            pcount[p["peak"]][best[0]] += 1
            if best[1]:
                gcount[(p["peak"], best[1])][best[0]] += 1
                if best[3] and best[0] in ("missense", "nonsense"):
                    gchange[(p["peak"], best[1])].append(best[3] if sa > la else best[3][-1] + best[3][1:-1] + best[3][0])

chromname = {p["peak"]: p["chromosome"] for p in peaks}
with open(out + ".genes.tsv", "w") as o:
    o.write("peak\tchromosome\tconfirmed_in_wild\tgene\tbiotype\tproduct\t" + "\t".join(RANK[:-1]) + "\tprotein_changes_lean_to_siscowet\n")
    for (pk, gid), c in sorted(gcount.items(), key=lambda kv: (int(kv[0][0]), genes[kv[0][1]]["start"])):
        g = genes[gid]
        conf = "yes" if pk in confirmed and confirmed[pk][1] and float(confirmed[pk][1]) <= 0.05 else "no"
        o.write(f"{pk}\t{chromname[pk]}\t{conf}\t{g['name']}\t{g['biotype']}\t{g['product']}\t" +
                "\t".join(str(c[k]) for k in RANK[:-1]) + "\t" + ", ".join(gchange[(pk, gid)]) + "\n")
with open(out + ".peaks.tsv", "w") as o:
    o.write("peak\tchromosome\tstart\tend\tfst_wild\tconfirmed_in_wild\tnear_fixed\t" + "\t".join(RANK) + "\tgenes_with_protein_change\n")
    for p in peaks:
        pk = p["peak"]
        fst, sh = confirmed.get(pk, ("", ""))
        conf = "yes" if sh and float(sh) <= 0.05 else "no"
        gp = sorted({genes[g]["name"] for (k, g), c in gcount.items() if k == pk and (c["missense"] or c["nonsense"])})
        o.write(f"{pk}\t{p['chromosome']}\t{p['start']}\t{p['end']}\t{fst}\t{conf}\t{len(snv[pk])}\t" +
                "\t".join(str(pcount[pk][k]) for k in RANK) + "\t" + ", ".join(gp) + "\n")
