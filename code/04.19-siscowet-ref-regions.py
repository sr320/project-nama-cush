#!/usr/bin/env python3
"""Place the key SaNama_1.0 regions on the pre-purge siscowet assembly.

  04.19-siscowet-ref-regions.py <regions_vs_siscowet.paf> <snv_scan_near_fixed.siscowet_prepurge.tsv> <out_prefix>

The PAF comes from aligning each SaNama_1.0 region (query, named chrom:start-end
by samtools faidx) to the siscowet assembly:
  minimap2 -x asm5 -c --cs <siscowet.fa> regions.fa

The pre-purge assembly keeps both haplotypes of a region where they assembled
apart, and salmonids carry a second, older copy of most regions, so a region
can land on several contigs. Every contig taking at least MIN_BP aligned bases
of a region is reported, with its identity; contigs under MAX_DIV divergence
are the region itself (one or two haplotypes), the rest the older copy.

Writes
  <out_prefix>.contigs.tsv  region, contig, SaNama span, contig span, aligned bp, identity,
                            near-fixed SNVs of the siscowet-reference scan in the contig span
  <out_prefix>.indels.tsv   insertions and deletions of >= MIN_INDEL bp inside alignments, and
                            gaps between neighbouring alignments on the same contig
  <out_prefix>.blocks.tsv   every alignment block (for lifting positions between the two)
"""
import collections
import csv
import re
import sys

MIN_BP, MIN_MAPQ, MIN_INDEL, MAX_DIV = 20000, 0, 50, 0.02

paf_f, nf_f, out = sys.argv[1:4]

nf = collections.defaultdict(list)
for r in csv.DictReader(open(nf_f), delimiter="\t"):
    nf[r["chrom"]].append(int(r["pos"]))

aln = collections.defaultdict(list)                      # (region, contig) -> alignments
for l in open(paf_f):
    f = l.rstrip("\n").split("\t")
    if "tp:A:P" not in l and "tp:A:I" not in l:
        continue
    chrom, rng = f[0].rsplit(":", 1)
    off = int(rng.split("-")[0])                         # 1-based start of the region
    cs = [x for x in f[12:] if x.startswith("cs:Z:")][0][5:]
    aln[(f[0], f[5])].append(dict(chrom=chrom, off=off, qs=int(f[2]), qe=int(f[3]), strand=f[4], ts=int(f[7]),
                                  te=int(f[8]), m=int(f[9]), bl=int(f[10]), mapq=int(f[11]), cs=cs))

with open(out + ".contigs.tsv", "w") as oc, open(out + ".indels.tsv", "w") as oi, open(out + ".blocks.tsv", "w") as ob:
    oc.write("region\tcontig\tcopy\tsanama_start\tsanama_end\tcontig_start\tcontig_end\tstrand\talignments\taligned_bp\tidentity\tsubstitutions_per_kb\tnear_fixed_snvs_in_span\n")
    oi.write("region\tcontig\tcopy\tkind\tsanama_pos\tcontig_pos\tlength\tsequence_in\n")
    ob.write("region\tcontig\tstrand\tsanama_start\tsanama_end\tcontig_start\tcontig_end\tmatches\tblock_length\n")
    for (region, contig), al in sorted(aln.items(), key=lambda kv: (kv[0][0], -sum(a["m"] for a in kv[1]))):
        m = sum(a["m"] for a in al)
        if m < MIN_BP:
            continue
        subs = sum(len(re.findall(r"\*", a["cs"])) for a in al)
        matched = sum(sum(int(x) for x in re.findall(r":(\d+)", a["cs"])) for a in al)
        div = subs / (subs + matched)
        copy = "same region" if div <= MAX_DIV else "older copy"
        ts, te = min(a["ts"] for a in al), max(a["te"] for a in al)
        off = al[0]["off"]
        strand = collections.Counter({s: sum(a["m"] for a in al if a["strand"] == s) for s in "+-"}).most_common(1)[0][0]
        n_nf = sum(ts < p <= te for p in nf.get(contig, []))
        oc.write(f"{region}\t{contig}\t{copy}\t{off + min(a['qs'] for a in al)}\t{off + max(a['qe'] for a in al) - 1}\t{ts + 1}\t{te}\t{strand}"
                 f"\t{len(al)}\t{m}\t{m / sum(a['bl'] for a in al):.4f}\t{1000 * div:.2f}\t{n_nf}\n")
        for a in al:
            ob.write(f"{region}\t{contig}\t{a['strand']}\t{off + a['qs']}\t{off + a['qe'] - 1}\t{a['ts'] + 1}\t{a['te']}\t{a['m']}\t{a['bl']}\n")
            # walk in target order; the query runs backwards on the minus strand
            qp = a["qs"] if a["strand"] == "+" else a["qe"]
            tp = a["ts"]
            step = 1 if a["strand"] == "+" else -1
            for op, val in re.findall(r"([:*+\-])([0-9a-z]+)", a["cs"]):
                if op == ":":
                    qp += step * int(val); tp += int(val)
                elif op == "*":
                    qp += step; tp += 1
                elif op == "+":                           # in SaNama only
                    if len(val) >= MIN_INDEL:
                        s = qp if step == 1 else qp - len(val)
                        oi.write(f"{region}\t{contig}\t{copy}\twithin alignment\t{off + s}\t{tp + 1}\t{len(val)}\tSaNama_1.0 only\n")
                    qp += step * len(val)
                else:                                     # in the siscowet contig only
                    if len(val) >= MIN_INDEL:
                        oi.write(f"{region}\t{contig}\t{copy}\twithin alignment\t{off + qp}\t{tp + 1}\t{len(val)}\tsiscowet contig only\n")
                    tp += len(val)
        # gaps between neighbouring alignments of the main strand, in contig order
        chain = sorted((a for a in al if a["strand"] == strand), key=lambda a: a["ts"])
        for a, b in zip(chain, chain[1:]):
            tgap = b["ts"] - a["te"]
            qgap = (b["qs"] - a["qe"]) if strand == "+" else (a["qs"] - b["qe"])
            if abs(tgap - qgap) >= MIN_INDEL and -1000 < qgap < 500000 and -1000 < tgap < 500000:
                qpos = off + (a["qe"] if strand == "+" else b["qe"])
                oi.write(f"{region}\t{contig}\t{copy}\tbetween alignments\t{qpos}\t{a['te'] + 1}\t{abs(tgap - qgap)}"
                         f"\t{'siscowet contig only' if tgap > qgap else 'SaNama_1.0 only'}\n")
