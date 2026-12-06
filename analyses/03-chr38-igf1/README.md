# chr38 IGF1 region: methylation, genotypes and liver expression

SaNama_1.0 NC_052344.1 (Sna38), 17.0 to 21.6 Mb. Chosen because four independent signals meet here
(metadata/literature_notes.md section 1): SNV scan peak 2 (18.8 to 19.1 Mb, 73 near-fixed SNVs
inside IGF1, LOC120031740), the Smith et al. 2026 siscowet SNP at 18,907,951, the Euclide et al.
2022 lipid QTL naming igf1, and the Bernos et al. 2024 Great Slave Lake outliers at 18.08 to
18.65 Mb.

## Files

| file | made by | what |
|---|---|---|
| summary.tsv | code/03.2-chr38-igf1.py | window counts, per-fish genotype counts, IGF1 site locations |
| meth_windows_1kb.tsv | 03.2 | 1 kb windows, per-fish 5mC fraction, DMW flag |
| meth_genes.tsv | 03.2 | promoter (TSS -2 kb to +0.5 kb) and body 5mC per protein-coding gene |
| near_fixed_genotypes.tsv | 03.2 | DeepVariant gVCF calls at the 1,255 near-fixed SNVs, as siscowet allele copies |
| cis_bc2071.tsv, cis_bc2071.reads.tsv | code/03.3-chr38-cis-bc2071.py | within-fish 5mC by haplotype in bc2071, from near-fixed sites |
| phased_bc2071/ | code/03.6-chr38-phase-bc2071.sh, code/03.7-chr38-cis-phased.py | WhatsHap blocks, lean/siscowet block labels, 5mC by haplotype per 1 kb window |
| expression/ | code/03.4-expression-salmon.sh, code/03.5-expression-de.R | PRJNA316738 liver RNA-seq: summary, mapping, chr38 DE table. Genome-wide DE tables and per-fish counts are on gannet at expression/PRJNA316738/deseq2/ |

## Genotypes

Every fish carries its ecotype's haplotype across the region, with one exception. The leans have 0
siscowet copies at 490 to 1,145 called sites each (five 1-copy calls in total). Siscowet bc2072,
bc2073 and bc2096 have 2 copies at 903 to 1,143 sites each, with 0 copies at five or fewer. bc2073,
which looks partly lean-like genome-wide, is fully siscowet here (1,143 of 1,145 sites).
**bc2071 is heterozygous at 73 sites from 19,165,960 to 20,306,650**, so one of its chromosome
copies carries the lean haplotype over about 1.1 Mb, covering scan peak 6 (19.8 to 20.1 Mb) but not IGF1.

Of the near-fixed sites, 85 are in or near IGF1: 7 in exons (none in CDS, so all in UTRs), 66 in introns and 12 in the
promoter. 123 near-fixed sites remove a CpG in the alt allele and 131 create one.

## Methylation

3,510 windows are testable in all eight fish. Fifteen are DMWs (difference of 0.25 or more, groups
not overlapping), 0.43 % against 0.19 % genome-wide. Ten are less methylated in siscowet. The
largest are at 19,610,000 (lean 0.92, siscowet 0.16), 18,938,000 (0.89 v 0.29, 2 kb from PARP1
binding protein), 20,204,000 to 20,206,000 (two windows in neuroepithelial cell-transforming
gene 1, 0.87/0.65 v 0.30/0.06) and 18,697,000 (0.64 v 0.05). One DMW is 8 kb from IGF1
(18,944,000, 0.89 v 0.55).

The IGF1 promoter itself does not differ: lean 0.336, siscowet 0.256, overlapping. Neither does the
gene body: 0.768 v 0.695.

## Within-fish test (bc2071)

bc2071 has both haplotypes, so tissue, age and environment are the same for both. Reads were
assigned to a haplotype by their alleles at its heterozygous near-fixed sites (2 or more agreeing,
at most one conflicting).

- **20,204,000 to 20,206,000**: the three lean-haplotype reads are 0.90, 1.00 and 0.89
  methylated (52 of 58 CpG calls). The two siscowet-haplotype reads are 0.09 and 0.06 (5 of 68).
  Reads with one informative site follow the same split (lean 0.48; siscowet 0.06, 0.15, 0, 0).
  The methylation difference follows the haplotype on the same chromosome, so it is cis. This
  rests on five assigned reads in one fish.
- **19,609,000 and 19,673,000**: reads are bimodal (at 19.609, seven near 0 and four at 0.62 to
  0.94), which is what two haplotypes would give, but no read reaches two informative sites, so
  none could be assigned.

### Read-based phasing (code/03.6, code/03.7; phased_bc2071/)

WhatsHap 2.8 phased 2,239 of bc2071's 2,274 heterozygous SNVs in 17.0 to 21.6 Mb (PASS, GQ 20 or
more) into 96 blocks covering 1.38 Mb (median block 8 kb, longest 85 kb). Reads were then tagged
with their haplotype. A block's haplotypes were labelled lean or siscowet from SNVs where all called
leans (at least 3) are homozygous for one allele and at least 2 of the other three siscowet are homozygous for the
other. This gave 11 labelled blocks (222 kb), all between 19.09 and 20.31 Mb, inside bc2071's
heterozygous stretch. Outside that stretch both copies are siscowet and nothing can be labelled, as expected.

- **20,204,000 to 20,206,000 holds with more reads.** On the siscowet haplotype, 6 reads per window
  give 0.22 and 0.00 methylated. On the lean haplotype, 4 and 3 reads give 0.84 and 0.71. The
  difference (-0.63, -0.71) matches the ecotype difference (-0.58, -0.59). This is cis, now on
  10 and 9 reads, still in one fish.
- **19.609 and 19.673 Mb are still untestable.** Both fall in gaps between phase blocks (19.594 to
  19.655 and 19.664 to 19.687 Mb) where bc2071 has no heterozygous SNVs to phase on. bc2071's pooled
  methylation there (0.29 and 0.56 at 19.609 and 19.610) lies between the leans (0.52 to 0.97) and
  the other siscowet (0 to 0.19), as a heterozygote would. Assigning these reads would need
  heterozygous structural variants or longer reads.
- **No general cis pattern elsewhere.** 970 windows have at least 3 tagged reads on each haplotype.
  In the 140 that are labelled and testable in all eight fish, bc2071's siscowet-minus-lean
  difference correlates with the ecotype difference at r = 0.43. Without the 20.2 Mb block,
  r = 0.10. Only 2 of the 15 DMWs fall in labelled blocks with enough reads. With 3 to 6 reads per
  haplotype, single windows are noisy: 96 of 970 differ by 0.25 or more between bc2071's own
  haplotypes.

The phased VCF and haplotagged BAM are on gannet at variants/phasing/bc2071_chr38/.

## Liver expression (PRJNA316738, Goetz et al. 2016)

There are 24 fish, 6 per group (lean or siscowet × non-parasitized or parasitized), each sequenced on 3 lanes of
36 bp single-end GAIIx reads. salmon 1.4.0 (k = 19) was run against the 70,660 SaNama_1.0 RefSeq transcripts; lanes are summed per fish
and genes aggregated with tximport. Mapping is 63 to 87 % per fish, median 73 %.

- Non-parasitized lean v siscowet (6 v 6, the ecotype contrast in the plan): of 21,154 genes
  tested, **none** reach padj < 0.05. Only 1.7 % have p < 0.05, below the 5 % expected under no
  effect, which points to high within-group variance and low power, not a hidden signal. The
  first two principal components follow fish and treatment, not ecotype.
- Parasitized lean v siscowet: one gene at padj < 0.05 (cerebellin-2-like, LOC120047761).
- **IGF1**: log2 fold change siscowet v lean -0.21, p = 0.60 (non-parasitized); -0.17, p = 0.73
  (parasitized). Rank 10,184 of 21,154. Liver is where most circulating IGF1 is made, so a large
  cis effect on liver IGF1 is unlikely in these fish, but a small one cannot be excluded.
- None of the 71 genes in 17.0 to 21.6 Mb has p < 0.05 in the non-parasitized contrast. That includes
  the 16 genes in peaks 2 and 6 and the genes beside the DMWs (PARP1 binding protein, p = 0.90;
  phenylalanine-4-hydroxylase-like, p = 0.96).
- Haptoglobin-like (the *hp* in PLAN A8): LOC120025233 (chr30) p = 0.64, LOC120046358 (chr1)
  p = 0.91.

So the DMWs here, including the cis one at 20.2 Mb, do not come with liver expression
differences at this power. The expression and HiFi fish are different animals. Matching their
origins is in literature_notes.md section 3.

## Caveats

- Four fish per ecotype for methylation and genotypes. The 1 kb DMW rule is a screen, not DSS.
- The cis result rests on one fish at one locus (19 phased reads across the two windows).
- 36 bp reads on a salmonid genome: ohnologs can share k-mers. salmon's EM spreads ambiguous reads
  between them but cannot resolve them fully.
- Run accessions, library names and treatments are in metadata/PRJNA316738_runs.tsv. Quantifications
  are on gannet at expression/PRJNA316738/salmon/.
