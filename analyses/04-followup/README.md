# 04-followup: IGF1 isoforms, ptprc mapping QC, chr38 structural variants

Inputs (A_, B_, C_ files) come from `code/04.3-followup-raven.sh` (run on raven 2026-12-07).
The CSVs were computed in Claude Science (cloud kernel) from those inputs.

## A. IGF1 isoforms (PRJNA316738 liver; igf1_isoform_counts_per_fish.csv, igf1_isoform_tests.csv)

RefSeq has three IGF1 transcripts. They differ in two ways: one has an extra 36 bp exon
(18,957,928-18,957,963), and one has an exon 3 that is 81 bp shorter at its 3' end. The isoform
fractions do not differ between ecotypes. Non-parasitized, lean v siscowet: full form 0.66 v 0.52
(Mann-Whitney p = 0.39), 81 bp-shorter form 0.30 v 0.46 (p = 0.34), 36 bp exon form 0.04 v 0.02
(p = 1.0). Assignment is unstable: several fish put all reads on one isoform. With 36 bp reads,
salmon cannot reliably split transcripts that differ by 36 or 81 bp, so this is a weak test,
not a negative result. None of the 1,255 near-fixed SNVs falls at an IGF1 splice site or in the
alternative exons. Seven lie in the last exon (3' UTR), and one is 11 bp past exon 1.

## B. ptprc mapping QC (B_ files)

- No reads at MAPQ < 20 in ptprc in six of the eight fish, and 2 reads in each of the other two.
  The flanking 1 Mb has 13-144 per fish.
- Depth in ptprc is similar to its flanks in every fish (for example bc2096: 11.2 in the gene
  v 11.0 and 11.5 in the flanks). No excess depth.
- SaNama_1.0 has no other copy of the ptprc region: the only asm20 hit is itself (second-best
  chain score 194 v 24,656).
- Allele counts at the 17 missense sites are the same at MAPQ 0 and MAPQ 20. Every lean is
  homozygous for one allele and every siscowet for the other, except lean bc2069, which is
  heterozygous (1-3 reads of each allele at every site). That is the 7-9% siscowet allele seen
  in the pooled leans.

The ptprc variants are real, not a mapping artifact.

## C. chr38 structural variants (sv_ecotype_split_chr38_chr10.csv, chr38_assembly_divergence_10kb.csv)

- No inversion. Over 18.45-20.39 Mb, one lean contig (ptg001215l) and one siscowet contig
  (ptg001861l) span the region, and each aligns collinearly to SaNama_1.0, in a single
  orientation. They also align to each other in 11 blocks, all on the + strand.
- Sniffles (1,034 testable SVs in 17-22 Mb): 6 small SVs split the ecotypes (pooled alt fraction
  differs by 0.8 or more), all between 19.0 and 20.3 Mb and 68-487 bp long. No large SV splits
  the ecotypes.
- The siscowet contig has 14 indels of 50 bp or more (26.0 kb in total) between 18.88 and
  19.05 Mb; the lean contig has 1 (529 bp). They include 8,940 bp and 5,869 bp insertions and,
  inside IGF1 introns, deletions of 2,666 bp (18,961,928, intron 2, about 1.2 kb from exon 3) and
  314 bp (18,956,919, about 1 kb from the 36 bp alternative exon). Five of them are also Sniffles
  calls (18,936,444, 18,961,927, 19,005,149, 19,013,796 and 19,017,127), mostly at intermediate
  siscowet frequency. The assemblies pool fish, so each contig is one haplotype.
- Divergence from SaNama_1.0 per 10 kb (chr38_assembly_divergence_10kb.csv; mean over windows
  where both contigs cover more than half the window) is highest on the siscowet contig at
  IGF1 and at the DMWs:

  | region (Mb) | windows | SNV/kb lean | SNV/kb siscowet | indel bp/kb lean | indel bp/kb siscowet |
  |---|---|---|---|---|---|
  | 16.50-18.45 | 84 | 0.39 | 0.84 | 129 | 100 |
  | 18.45-18.85 | 37 | 0.18 | 0.51 | 7 | 7 |
  | 18.85-19.10 (IGF1, peak 2) | 24 | 0.46 | 2.55 | 3 | 152 |
  | 19.10-19.60 | 49 | 0.41 | 0.66 | 65 | 117 |
  | 19.60-19.70 (DMWs) | 10 | 0.20 | 2.12 | 5 | 11 |
  | 19.70-20.40 | 65 | 0.20 | 1.24 | 9 | 20 |

  Neither contig covers 20.4-22.2 Mb. The high indel values outside 18.45-19.1 Mb are in both
  contigs and probably come from repeats. At IGF1 the siscowet haplotype differs from the lean
  reference by indels as well as SNVs. The SNV scan could not see these, and they are cis
  candidates. The same fish went into the assemblies and the scan, so this is not independent
  replication.
- Near the 19.6-19.7 Mb DMWs, a 150 bp insertion at 19,669,255 is siscowet-specific. Every
  siscowet carries it on both copies, bc2071 included, and the only lean with it is bc2069 (3 of
  7 reads). The siscowet contig also has a 432 bp deletion at 19,674,100, just past the
  19,673,000 DMW.
  - **bc2071 is probably not heterozygous here.** 03-chr38-igf1 places this site inside
    bc2071's lean/siscowet heterozygous stretch (19,165,960-20,306,650), but Sniffles calls
    bc2071 homozygous for the insertion (10 reads with it, 1 without). bc2071 also has no
    heterozygous SNVs in 19.594-19.655 or 19.664-19.687 Mb, the gaps that left 19.609 and
    19.673 Mb unphased. The likeliest explanation is that bc2071's "lean" copy is a
    recombinant: both of its copies are siscowet in those gaps. If so, 03 is wrong to read
    bc2071's intermediate 5mC at 19.609/19.610 Mb as what a heterozygote would give, at least
    near 19.673 Mb. Other SVs in the stretch fit a mosaic: bc2071 is 0/1 at 19,692,820 and
    20,177,379 and 1/1 at 20,302,939.
  - The bc2069 call is weak evidence of siscowet ancestry. bc2069 is the shallowest fish and
    has 0 siscowet copies at all 490 called near-fixed chr38 SNVs (03-chr38-igf1). Its ptprc
    heterozygosity (section B) is on another chromosome.
- chr10: no SV splits the ecotypes inside ptprc. Sniffles has a 1,162 bp deletion at 43,861,969,
  inside ptprc, with lean support (8 of 19 reads). All four siscowet have zero reads at it, with
  neither the reference nor the deletion. That is why it drops out of the ecotype-split table.
  Zero coverage in every siscowet may mean the region is missing or rearranged in siscowet, so
  check depth across 43.86-43.87 Mb in the siscowet BAMs and the siscowet contig. The
  lean-specific 70 bp insertion at 43,789,614 in sv_ecotype_split_chr38_chr10.csv is about
  56 kb upstream of the ptprc missense sites (43,845,597-43,860,081), outside the gene.

## Next step

Genotype the 2,666 bp and 314 bp IGF1 intronic deletions in all eight HiFi fish. Then test
whether they can be called in the public WGS and RAD sets and whether they track ecotype as
tightly as the near-fixed SNVs do.

## Reproducibility

- The four CSVs were computed in a Claude Science cloud kernel. No script in `code/` regenerates
  them yet. Port the cloud code into `code/` (for example 04.6) before relying on these numbers.
- The outputs of `code/04.4-peak-splice-utr.py` are in `analyses/04-splice-utr/`, and those of
  `code/04.5-peak-isoform-test.py` are in `analyses/04-isoforms/`. Neither folder has a README
  yet.
- Section A reports Mann-Whitney and Welch tests within each treatment. 04.5 uses a different
  design: it regresses each isoform's share on parasitism and ecotype and gets p from 5,000
  shuffles of ecotype within treatment (`analyses/04-isoforms/peak_isoform_tests.tsv`). For IGF1
  (LOC120031740, peak 5 there; all 24 fish) the most-changed transcript is XM_038977529.1, with a
  share of 0.104 in lean and 0.027 in siscowet (t = -1.28, permutation p = 0.45). That agrees
  with section A.
