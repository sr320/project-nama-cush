#!/usr/bin/env python3
"""One row per scan peak, one column per line of evidence.

  04.10-candidate-ranking.py <out.tsv>        (run from the repository root)

Reads the per-peak result tables already in analyses/ and counts, for each of
the 34 peaks of the SNV scan, how many of six independent lines of evidence
it has:

  wild      Fst in 165 wild fish (RAD-seq) above 95 % of random windows (03.14);
            "not testable" where the RAD data has no SNP in the peak
  public    at least 10 % of its near-fixed SNVs are also near-fixed in the six
            public genomes taken alone, 3 lean v 3 siscowet (03-wgs-replication)
  protein   a near-fixed SNV changes an amino acid (04.1)
  coding or splice  a frameshift, in-frame indel or splice-region variant (04.4)
  expression  a gene in the peak differs in liver at p < 0.05, 12 v 12 (04.2)
  trait     fat, weight or length in the crosses is in the top 1 % of the
            genome in the within-family SNP test or the parent test's ecotype
            score (03.16, 03.17). Six values are looked at per peak, so the
            bar is 1 % and not 5 %.

For the protein and the coding or splice lines a variant counts only if it
also holds in the six public genomes (04.13); the number found in our eight
fish is listed beside the number that holds.

UTR and promoter differences are listed but not scored, because nearly every
peak has them. The expression line takes the lowest p over the genes in a peak and is
not corrected for their number. The count is a guide to where the evidence is, not a statistic:
the lines differ in power and several peaks could not be tested for some.
"""
import collections
import csv
import sys

A = "analyses/"
def tab(f):
    return list(csv.DictReader((l for l in open(A + f) if not l.startswith("#")), delimiter="\t"))

eff = {r["peak"]: r for r in tab("04-variant-effects/peak_effects.peaks.tsv")}
rad = {r["peak"]: r for r in tab("03-popgen/rad.peaks.tsv")}
pub = {r["peak"]: r for r in tab("03-wgs-replication/hifi_peaks_in_public_fish.tsv")}
spl = {r["peak"]: r for r in tab("04-splice-utr/splice.peaks.tsv")}
snp = {r["peak"]: r for r in tab("03-cross-traits/cross.peaks.tsv")}
par = {r["peak"]: r for r in tab("03-cross-traits/cross.parent_peaks.tsv")}
expr = collections.defaultdict(list)
for r in tab("04-expression/peak_gene_expression.tsv"):
    try:
        expr[r["peak"]].append((float(r["pvalue_all24"]), r["gene"]))
    except ValueError:
        pass
hold = collections.Counter()
for r in tab("04-public-check/public_check.tsv"):
    if r["holds_in_public"] == "yes":
        hold[(r["peak"], "protein" if r["effect"] in ("missense", "nonsense") else "coding")] += 1
out_by = {}
for r in tab("04-outgroup/baseline_by_peak.tsv"):
    out_by[r["region"]] = r

num = lambda x: float(x) if x not in ("", "nan", None) else None
rows = []
for k, e in eff.items():
    name = f"{e['chromosome']} {int(e['start']) / 1e6:.1f}-{int(e['end']) / 1e6:.1f} Mb"
    nf = int(e["near_fixed"])
    wild = e["confirmed_in_wild"] == "yes"
    no_rad = k in rad and rad[k]["snps"] in ("", "0")       # no RAD SNP in the peak: the wild fish cannot say
    npub = int(pub[k]["near_fixed_public_3v3"]) if k in pub else 0
    public = npub >= 0.1 * nf
    protein = int(e["missense"]) + int(e["nonsense"])
    s = spl.get(k, {})
    cod = sum(int(s.get(c, 0)) for c in ("frameshift", "inframe_indel", "splice_region"))
    reg = sum(int(s.get(c, 0)) for c in ("utr5", "utr3", "promoter_1kb"))
    ex = min(expr[k]) if expr[k] else None
    tr = []
    for t in ("fat", "weight", "length"):
        v = num(snp.get(k, {}).get(f"share_random_{t}_family"))
        if v is not None:
            tr.append((v, f"{t}, SNP test"))
        v = num(par.get(k, {}).get(f"share_genome_ecotype_{t}"))
        if v is not None:
            tr.append((v, f"{t}, parent test"))
    best = min(tr) if tr else None
    o = out_by.get(name, {})
    al, asx = int(o.get("arctic_charr_with_lean", 0)), int(o.get("arctic_charr_with_siscowet", 0))
    charr = "lean" if al >= 15 and al >= 3 * asx else "siscowet" if asx >= 15 and asx >= 3 * al else "neither"
    lines = [wild, public, hold[(k, 'protein')] > 0, hold[(k, 'coding')] > 0, bool(ex and ex[0] < 0.05), bool(best and best[0] <= 0.01)]
    rows.append(dict(region=name, lines=sum(lines), near_fixed=nf, fst_wild=e["fst_wild"], wild="yes" if wild else "not testable" if no_rad else "no",
                     public_genomes=f"{npub} of {nf}", protein_changes=f"{hold[(k, 'protein')]} of {protein}" if protein else "0", genes_with_protein_change=e["genes_with_protein_change"],
                     coding_indel_or_splice=f"{hold[(k, 'coding')]} of {cod}" if cod else "0", utr_or_promoter=reg,
                     expression=f"{ex[1]} p={ex[0]:.3f}" if ex else "no expressed gene",
                     trait=f"{best[1]} top {100 * best[0]:.1f}%" if best else "not testable",
                     arctic_charr_like=charr))
rows.sort(key=lambda r: (-r["lines"], -float(r["fst_wild"] or 0)))
with open(sys.argv[1], "w") as o:
    o.write("\t".join(rows[0]) + "\n")
    for r in rows:
        o.write("\t".join(str(v) for v in r.values()) + "\n")
