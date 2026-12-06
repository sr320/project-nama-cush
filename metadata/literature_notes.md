# Literature pass: what it changes in the plan

Written 2026-12-05. The table is `metadata/literature.tsv` (one row per paper: accession, labels,
loci and their coordinates, which plan item it informs, and how much of it was read). Every DOI in
it was checked with scite (none retracted). Facts were taken from the papers' text and from SRA
BioSample attributes; where only the abstract was available the table says so.

## 1. Published loci against our SNV scan peaks (SaNama_1.0)

| Published locus | Position | Our nearest peak | Distance |
|---|---|---|---|
| Euclide 2022 condition SNP CLocus_48397 (trim59) | chr23:28.54 Mb | peak 21, chr23 28.5-28.7 Mb, 157 near-fixed SNVs | inside |
| Euclide 2022 lipid QTL, chr38 5.3 cM; igf1, myf5, myf6 named in its interval | chr38, nearest SNP 15.56 Mb; no bp bounds given | peak 2, chr38 18.8-19.1 Mb, 688 sites; IGF1 (LOC120031740, 18.95 Mb) carries 73 | same gene named; interval bounds unknown |
| Smith 2026 lean region with infinite -log10 p inside sox6-like | chr1 75.7-78.3 Mb | peak 8, chr1 76.7-76.8 Mb, 290 sites, 252 inside SOX-6-like (LOC120049221) | inside, same gene |
| Smith 2026 lean region, 70 significant SNPs | chr1 67-73.4 Mb | peak 1, chr1 69.5-70.1 Mb, 964 sites (our strongest) | inside |
| Smith 2026 putative inversion (inveRsion, BIC 140, freq 0.45) | chr1 68.12-83.05 Mb (max extent) | peaks 1, 8, 48, 52 | inside |
| Smith 2026 putative inversions | chr7 48.8-60.4, chr40 16.2-23.4, chr42 11.1-22.1 Mb | peaks 17, 45 (chr7); 13, 77 (chr40); 27 (chr42) | inside |
| Smith 2026 siscowet and lean regions | chr38 17.4-21.6 Mb; max siscowet Z-PBS 15.4 | peaks 2 and 6 (IGF1) | inside |
| Smith 2026 lean region with POSA in Wnt5a | chr16 36.1-42.3 Mb | peaks 25 and 49 | inside |
| Smith 2020 growth / condition QTL FL2, CF1 on Sna1 | about chr1 52.9-77.9 Mb (from cM, approximate) | peaks 1, 8, 16, 38, 48 and the 60-80 Mb block | inside |
| Bernos 2024 outliers (Great Slave Lake) | "mostly chr10, chr13, chr38", no bp in main text | peaks 2, 4, 6 on chr38 and chr10 | same chromosomes only |
| Euclide 2022 lipid SNP CLocus_14988 | chr13:22.64 Mb | peak 47, chr13 23.9-24.0 Mb | 1.3 Mb |
| Other 10 Euclide SNPs | chr5, 21, 22, 24, 26, 34, 35 | none, or more than 3 Mb away | - |

Smith 2026 is an independent sample (222 wild Lake Superior fish, 1969-1996, RAD capture) and
its two chr1 lean regions contain our two strongest chr1 peaks, one in the same gene (sox6-like).
That is the strongest outside support any of our peaks has. The chr38 and chr23 coincidences with
Euclide 2022 are the next leads. Euclide's fish are lean x siscowet
families raised in a common garden, so a lipid and condition signal there is heritable and not
environmental. Euclide's Mb positions come from aligning de novo RAD loci to the lake trout genome
(cited with a mistyped accession), so treat them as approximate until the loci are realigned.

### Genome-wide comparison with Smith 2026

Using Smith's supplements (133 region-by-ecotype calls and 100 kb PBS windows; script
`code/03.1-compare-smith2026.py`, output `analyses/03-literature/peaks_vs_smith2026.SaNama_1.0.tsv`):

- **28 of our 79 peaks fall inside a Smith region.** Moving each peak to a random place on its own
  chromosome gives a mean of 10, and no shuffle in 1,000 reached more than 21. So the overlap is far
  above what the size and chromosome of the regions would give by chance.
- **8 of our 10 strongest peaks overlap** (1, 2, 3, 4, 6, 8, 9, 10). The exceptions are peak 5
  (chr21 15.1-15.5 Mb) and peak 7 (chr8 56.5-56.6 Mb). 28 peaks also reach a Z-PBS above 3 for
  lean or siscowet inside the peak (genome 99th percentile is 4.3 for lean, 4.1 for siscowet).
- What this means: wild Lake Superior fish sampled in 1969-1996 and our eight HiFi fish separate at
  the same places. The samples are different fish and decades (Smith: wild fish 1969-1996;
  ours: probably the Goetz lines from 2006 gametes, whose leans come from Gull Island Shoal, one of
  Smith's Apostle Islands sites), so a third of our peaks are replicated at the population level. The other two thirds need the population data in A7 before they count.

## 2. Corrections to PLAN.md section 3.2

- **PRJNA795963 is RAD-seq** (SbfI, bestRAD, PE150), not WGS. The SNPs were called de novo.
  Each fish's cross (LxL, LxS, SxL, SxS) is on Dryad (doi:10.5061/dryad.fxpnvx0sv).
- **PRJNA313908 is labelled by ecotype** (piscivorous 180, planktivorous 117, stocked 24, with
  lake). It is the only public dataset testing parallelism outside Lake Superior.
- **PRJNA1188166 has no ecotype labels**, only genetic clusters at about 1.1x depth. Drop it from
  the mirror unless Bernos Table S3 is wanted for the chr38 and chr10 comparison.
- **PRJNA359354** labels confirmed for all 501 fish, by site (BR, SR, IR, SS) and ecotype
  (FT siscowet, LT lean, HT humper, RF redfin). Ecotype was assigned from morphometrics plus a visual
  call. This is the redfin and humper source for A7.
- **PRJNA1565482** spans 1969-1996 by site and year (lean 80, siscowet 85, humper 57), so allele
  frequency can be tracked over time at candidates.
- **PRJNA187505** is the Roberts Lab's own 2013 lake trout muscle transcriptome (454 and SOLiD), with
  no ecotype attribute. **PRJNA233960** has no runs.

## 3. Where our eight HiFi fish may come from (needs the records)

Goetz 2010, Goetz 2016, Goetz 2023 and Euclide 2022 all use one common-garden program: lean and
siscowet lines from wild Lake Superior gametes taken in October 2006 (lean: fry from 24 x 24 wild spawners on
Gull Island Shoal, western Lake Superior; siscowet: 12 females x 2-3 males netted at 109 m northeast
of Marquette; Goetz 2010 Methods), raised at the Great Lakes WATER Institute (UW-Milwaukee)
and then at NADF (UW-Stevens Point, Bayfield). In 2011 these lines were crossed into F1 families
including **hybrids (LxS and SxL)**. Our BAMs carry the read group `AS-266_Goetz-Pool1`.

If our fish came from this program, they were reared in a common garden, which strengthens every
ecotype comparison. If any came from the F1 generation, one could be a hybrid. That would fit
bc2073, the siscowet that looks partly lean-like. This is a question to put to Rick Goetz, not a
finding.

## 4. What the plan's other open items now look like

- **A1, chr1 architecture.** Smith 2026 calls a putative inversion at chr1 68.12-83.05 Mb (inner
  bounds 72.16-78.99 Mb, so at least 6.8 Mb) from LD in RAD data, at a frequency of 0.45, and says
  it is preliminary and needs long-read validation, which A1 provides. Its interval overlaps the
  Osborne 2026 translocation block, so A1 now has three hypotheses to separate with HiFi reads:
  inversion (breakpoints near 68-72 and 79-83 Mb), translocation to chr3, or both. The other nine
  putative inversions can be checked the same way (chr5 x2, chr7, chr30, chr34, chr37, chr39,
  chr40, chr42), and three of them hold our peaks.
- **A6, ohnolog split.** No published salmonid study uses a Ks cutoff. Lien 2016 uses identity bands
  (about 87% ancestral, 90-95% and above 95% delayed), Robertson 2017 and Gundappa 2022 use gene-tree
  topology, and Smith 2022 fits a two-part mixture to homeolog identity on SaNama_1.0 (means 82.7%
  and 90.6%). Use Osborne 2026's thresholds for comparability, with the Smith 2022 mixture as a check.
- **A4 and A5, novelty.** No sequencing-based methylation study of lake trout ecotypes was found
  other than Osborne 2026 (n = 1 per morph, muscle). The nearest precedents are Arctic charr morphs
  (RRBS, embryos; Matlosz 2022) and Coregonus species pairs (WGBS, liver; Venney 2024), where outlier
  SNPs overlapped methylation differences 8-66 times more than expected but cis effects were not
  tested. The within-fish cis test in A5 has no precedent in this group.
- **hp (Osborne 2026 candidate).** Goetz 2010 found haptoglobin higher in siscowet liver than lean
  by read frequency, confirmed by qPCR (Table 3, P = 0.044), in common-garden fish. That is liver,
  our tissue, so A4 and A8 should look at methylation and expression at *hp* directly. No SNV scan
  peak contains *hp*.
- **A8.** For the ecotype contrast in PRJNA316738, use the non-parasitized groups (NPLL v NPSL, 6 v 6).
  Fish there are identified only by library name.

## 5. Not obtained

Bernatchez 2016 full text;
Bernos 2024 Table S3; Euclide's bp bounds for the chr38 QTL; delayed-rediploidization coordinates
for SaNama_1.0 (Smith 2022 shows them only in a figure); Lien 2016 and Gundappa 2022 supplementary
coordinates.
