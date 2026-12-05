# project-nama-cush: plan

Genomic and epigenomic basis of lake trout (*Salvelinus namaycush*) ecotypes, from public data
plus the Roberts Lab PacBio HiFi reads. Written 2026-12-05. Nothing here has been run yet.

## 1. What we are asking

1. **Which sequence and structural variants separate ecotypes** (lean, siscowet, humper, redfin)?
2. **Which CpG methylation differences separate ecotypes**, and are they caused by nearby
   sequence variants (cis) or independent of them?
3. **Do the candidate loci in Osborne et al. 2026 hold up in independent data?**
4. **Do ecotype differences concentrate in late-diverging ohnolog regions**, as that paper proposes?
5. **Do the candidates differ in allele frequency in population samples**, not just in a few genomes?

## 2. What the pangenome paper gives us, and what it leaves open

Osborne et al. 2026 (bioRxiv 10.64898/2026.07.03.729964), read in full.

| Item | Detail |
|---|---|
| Genomes | 31 ONT assemblies, 10 populations. 4 high coverage (>30x) with Hi-C; 27 at 15–20x, scaffolded with RagTag against the closest high-coverage assembly |
| Lake Superior morphs | 3 lean (SL01, SL01-21, SL02), 3 siscowet (SS02, SS03, SS04), 2 humper (SH29, SH45) |
| Graph | PGGB v0.5.4 per chromosome; coordinates from Seneca assembly SE08; SVs kept if found by 2 of 3 callers (PGGB/vg, SVIM-asm, Sniffles2): 189,555 SVs |
| Ohnologs | 9,333 early- and 2,316 late-diverging pairs; late-diverging in 16 regions (8 homeologous pairs) near chromosome ends |
| Headline locus | Putative 938 kb insertional translocation, chr1 → chr3, in 2 of 3 siscowet and both humper assemblies; 25 genes |
| Candidate genes | *ankrd11* (two siscowet deletions, one in a hypomethylated valley in intron 1), *hp* (319 bp intron 3 deletion, three non-synonymous changes), *taar13c* (no difference found) |
| Methylation | ONT 5mC from **one lean and one siscowet**, muscle, each mapped to its own assembly |

Weaknesses the authors state themselves, which our data can address:

- **The translocation breakpoint rests on two ultra-long ONT reads** that look like one duplex
  molecule. The authors say it may be an assembly error. HiFi reads do not have this failure mode.
- **Methylation is n = 1 per morph.** We have n = 4 per ecotype.
- **The same region (chr1, 60–80 Mb) was called an inversion** by Smith et al. 2026 from RAD-seq.
  The architecture is unresolved.
- No expression data and no population-frequency data for any SV.

### The paper's data are not yet public (checked 2026-12-05)

| Resource | Status |
|---|---|
| BioProject PRJNA1453007, BioSamples SAMN57248128–158 | not found at NCBI |
| GenBank assemblies JBXUJO–JBXUKS | not found at NCBI |
| github.com/KrabbenhoftLab/Lake_Charr_Pangenome | 404 |
| Dryad annotations | placeholder URL in the preprint |

So the plan has two tracks. Track A uses what exists today. Track B starts when the release
happens, or sooner if the authors share early. **Action: email C. Osborne / T. Krabbenhoft to ask
for early access to the 8 Lake Superior assemblies, SE08, and the annotations.** This is the
single step that most shortens the project.

## 3. Data inventory

### 3.1 Roberts Lab PacBio HiFi (the core dataset)

Location: `https://gannet.fish.washington.edu/v1_web/owlshell/bu-github/project-lake-trout/data/pacbio-reads/`
(listed 2026-12-05). FASTQ copies are in `fastq2/` there; they lack the methylation tags.

| Ecotype | Sample | Run | BAM size |
|---|---|---|---|
| Lean | bc2041 | m84082_250614_081210_s3 | 9.0 GB |
| Lean | bc2069 | m84082_250614_101514_s4 | 3.5 GB |
| Lean | bc2070 | m84082_250614_101514_s4 | 6.9 GB |
| Lean | bc2068 | m84082_251001_025627_s2 | 5.1 GB |
| Siscowet | bc2071 | m84082_250614_081210_s3 | 7.6 GB |
| Siscowet | bc2072 | m84082_250614_081210_s3 | 5.5 GB |
| Siscowet | bc2073 | m84082_250614_101514_s4 | 8.8 GB |
| Siscowet | bc2096 | m84082_251001_025627_s2 | 14 GB |

- Revio HiFi BAMs with MM/ML tags (5mC and 6mA). 60 GB in total: 24.5 GB lean, 36 GB siscowet.
- **Depth is uneven, about fourfold between bc2069 and bc2096.** From file size I estimate
  roughly 3–12x per fish and 20–30x per ecotype when pooled; this is a guess until Phase 0
  counts bases. The earlier project reported 8–20x.
- Also on gannet under `data/genome/`: `pb-hifiasm-{lean,siscowet}-assembly.fa` (pre-purge), and
  SaNama_1.0 with a pbmm2 index under `data/`.
- Ecotype is balanced across the three runs, so run is not confounded with ecotype.
- Existing derived products in project-lake-trout (ecotype-pooled hifiasm assemblies
  `lean.purged.fa`, `siscowet.purged.fa`; Liftoff and BRAKER3 annotations; modkit calls; DMR
  tiers). We reuse the assemblies as inputs and **recompute everything else from the BAMs.**

Gaps to close before analysis:

- **The BAMs have no checksums on gannet.** Only the FASTQs have `.md5` files. The directory is a
  backup mirror written by `bu.sh`, so a later rsync could change it. Copy the BAMs once into
  `project-nama-cush/raw/hifi/` with SHA-256 and treat that copy as fixed.
- **Sample metadata are incomplete.** Tissue is liver (from Steven, 2026-12-05). Lake, site, depth,
  sex, length, age, lipid, collector and how ecotype was assigned are not recorded. The read-group
  sample name in the BAMs is `AS-266_Goetz-Pool1`, and Steven confirmed the fish came through
  the Goetz lab. Whether they were wild-caught or reared in a common garden is not yet known. The paper's methylation is from muscle, so its methylation results and ours are not
  directly comparable; liver is the more relevant tissue for lipid metabolism and for *hp*.

### 3.2 Public data (NCBI, queried 2026-12-05)

| Accession | What | Size | Use |
|---|---|---|---|
| GCF_016432855.1 SaNama_1.0 | Reference; Seneca lean doubled haploid; linkage-map anchored | 2.3 Gb | Coordinates until SE08 is released |
| PRJNA682269 | Reference raw reads: PacBio Sequel CLR 267 Gb, Hi-C 151 Gb | 418 Gb | Hi-C not usable for our fish; low priority |
| PRJNA1077361 | Illumina WGS, 6 Lake Superior fish (3 lean, 3 siscowet; LS01–LS09), ~15x | 257 Gb | SNVs and SV genotyping; the same fish the paper reused |
| PRJNA1565482 | RAD-seq, 222 fish, lean / siscowet / humper by site and year (Smith et al. 2026) | 174 Gb | Allele frequencies at candidates; the chr1 60–80 Mb signal |
| PRJNA795963 | 742 runs, lean × siscowet common-garden families (Euclide et al. 2022) | 593 Gb | Heritable-trait association; check library type (labelled WGS, ~0.8 Gb per fish) |
| PRJNA1188166 | lcWGS, 190 fish, Great Slave Lake (Bernos et al. 2024) | 1,789 Gb | Second lake; use only if ecotype labels exist |
| PRJNA316738 | Liver RNA-seq, lean and siscowet, ± lamprey parasitism, 36 bp SE | 18 Gb | Expression at candidates; annotation evidence |
| PRJNA79487, PRJNA187505, PRJNA233960 | Older lean vs siscowet transcriptomes (Goetz et al.) | small | Expression at candidates, incl. *hp* |
| PRJNA682236 | RNA-seq, 43 runs, multi-sample (Trent) | 308 Gb | Annotation evidence; multi-tissue if labelled |
| PRJNA608030 | RAD-capture linkage map | – | Anchoring contigs; recombination |
| PRJNA359354 | GBS (Ion Proton), 501 Lake Superior fish, all four ecotypes by sample name: 158 FT (siscowet), 150 LT (lean), 116 RF (redfin), 77 HT (humper) (Perreault-Payette et al. 2017) | 129 Gb | The only public redfin data; allele frequencies across four ecotypes |
| PRJNA397597, PRJNA474442, PRJNA313908 | Single-end RAD/GBS, 673 + 425 + 321 fish; sample names are population codes (BO, MI, SA) | 417 Gb | Low priority unless ecotype labels turn up in the papers |
| Other *Salvelinus* assemblies | *S. alpinus*, *S. fontinalis*, *S. malma*, *S. confluentus* (chromosome level) | – | Outgroups to polarize SVs and ohnolog divergence |

The full run table (3,268 runs, 4.5 Tb of bases, 1.8 TB as SRA files) is in
`metadata/sra_runs.tsv`, pulled per BioProject on 2026-12-05. PRJNA608030 lists 365 experiments
but returned no run rows and needs a second look. I found no public WGBS, RRBS, ATAC or ChIP
data for this species.

## 4. Analyses

### Track A: runs on data available today

**A1. Test the chr1/chr3 translocation and the three candidate genes with HiFi reads.** Quick, and
decisive either way.

- Map all 8 fish to SaNama_1.0 and to both ecotype assemblies (pbmm2, HiFi preset; keep MAPQ).
- Locate the 25-gene block (list in the paper's Supplementary Table 4) on SaNama_1.0 by protein
  and gene-order alignment. Confirm it falls in chr1 60–80 Mb.
- Look for reads spanning a chr1–chr3 junction, split alignments, and depth steps at the block
  edges. Look for the ~15 kb AT-rich repeat at the chr3 boundary.
- Check whether the block sits on one contig with chr3 flanks in `siscowet.purged.fa`, and with
  chr1 flanks in `lean.purged.fa`.
- Genotype the two *ankrd11* deletions and the *hp* 319 bp deletion in each of the 8 fish.
- Test the Smith et al. inversion alternative from the same alignments.
- Outcome: translocation, inversion, both, or neither, with read-level evidence per fish.

**A2. Per-fish variant calls.**

- SNVs and indels: DeepVariant (PacBio model), joint genotyping with GLnexus.
- SVs: Sniffles2 multi-sample and pbsv against SaNama_1.0, plus assembly-based calls from A3.
  Keep SVs supported by two methods, as the paper did, so the sets are comparable.
- Phase with WhatsHap or HiPhase. Phasing feeds A5.
- Flag variants in low-MAPQ and collapsed-homeolog regions rather than dropping them silently.

**A3. Assemblies and a first Lake Superior graph.**

- Per-fish assembly only where depth allows, which may be bc2096 alone. Do not assemble fish
  below ~10x. For the rest, SVs come from reads (A2), and the ecotype-pooled assemblies stand in.
- Scaffold the two ecotype assemblies against SaNama_1.0 (RagTag), then against the closest
  pangenome assembly once released.
- Build a small graph (Minigraph-Cactus or PGGB, per chromosome) from SaNama_1.0, the two ecotype
  assemblies and any usable per-fish assembly. This is the scaffold Track B extends.

**A4. Methylation, recomputed from the BAMs.**

- modkit pileup, CpG, strands combined. Pin the modkit version: 0.6.4 rejected these reads and
  0.5.0 worked. Record the version in every manifest.
- Call on SaNama_1.0 for the main result. Repeat on both ecotype assemblies to measure reference
  bias, since SaNama_1.0 is a lean fish.
- Mask CpGs destroyed or created by SNVs in each fish (from A2), so sequence differences are not
  counted as methylation differences.
- DMRs with DSS (handles low coverage by smoothing). Empirical FDR from all 35 ways of splitting
  8 fish into 4 + 4. Run as covariate where the model allows.
- Report regions, not single CpGs. At this depth single-CpG tests are underpowered, and the
  shallowest fish (bc2069) limits how many CpGs all eight share. Run every test twice: all
  eight fish, and without bc2069.
- Also call methylation on reads pooled by ecotype (20–30x each) to describe regions such as the
  *ankrd11* valley at full resolution. Pooled calls describe; they do not test.

**A5. Is a methylation difference cis or not?** The analysis that n = 4 per group can still do well.

- Haplotag reads with the A2 phasing, then run modkit per haplotype.
- In fish heterozygous for an SV or SNV near a DMR, compare methylation of the two haplotypes
  within the same fish. Tissue, environment and age are held constant, so a difference is cis.
- Classify each DMR: cis-linked to a named variant, not cis in informative fish, or untestable.
- First targets: the *ankrd11* intron 1 valley and deletion, then all DMRs within 10 kb of an SV.

**A6. Ohnolog framework.**

- Rebuild early/late-diverging ohnolog pairs on SaNama_1.0 (self-synteny with MCScanX or
  GENESPACE, Ks per pair, the paper's thresholds) so results do not wait for their annotations.
- Test whether ecotype SVs and DMRs are enriched or depleted in late-diverging regions, with
  gene density and mappability as covariates.
- Compare methylation divergence between the two copies of each ohnolog pair, by ecotype. The
  paper did this in two fish; we do it in eight.

**A7. Population frequencies from public short reads.**

- Map PRJNA1077361 (6 WGS fish), PRJNA1565482 (222 RAD fish), PRJNA359354 (501 GBS fish) and
  PRJNA795963 to SaNama_1.0.
- FST and dXY between ecotypes, genome-wide and at the A1–A5 candidates. Reproduce the chr1
  60–80 Mb signal as a positive control.
- Genotype A2/A3 SVs in the 6 WGS fish from the graph (vg giraffe + vg call, or PanGenie).
- Humper and redfin enter here; our HiFi data has neither.

**A8. Expression at candidates.** Re-quantify PRJNA316738 and the Goetz transcriptomes against
SaNama_1.0 (non-parasitized fish only for the ecotype contrast). Ask a narrow question: are genes
at candidate loci, including *hp*, differentially expressed, and does direction match methylation?

### Track B: starts when the pangenome data are released or shared

- **B1.** Mirror assemblies, annotations and Lake Superior raw reads to gannet.
- **B2.** Remap the 8 HiFi fish to SE08 and to a Lake Superior siscowet assembly (SS02). Repeat
  A1, A4 and A5 in those coordinates.
- **B3.** Add our assemblies to the graph for Lake Superior chromosomes of interest first, whole
  genome second. Genotype their 189,555 SVs in our 8 fish from HiFi reads.
- **B4.** Recall ONT 5mC from their high-coverage lean and siscowet reads if raw signal or
  modBAMs are deposited, and compare with HiFi 5mC at shared loci (platform and tissue check).
- **B5.** Genotype SVs in their 29 Illumina fish plus the 6 public ones for ecotype frequencies.

### Ranking candidates

A locus is reported as a candidate only with evidence from at least two independent lines:
(1) SV or coding difference between ecotypes in HiFi fish, (2) DMR with cis support,
(3) allele-frequency difference in a population set, (4) expression difference,
(5) presence in the pangenome paper's set. Every table states which lines apply.

## 5. Limits to state up front

- **Low and uneven depth per fish.** Heterozygous SV and SNV calls will miss alleles in the
  shallow fish; a missing call is not a reference genotype. Haplotype-level methylation (A5) will
  be informative mainly in the deeper fish.
- **n = 4 per ecotype, two ecotypes.** Enough to find and characterize variants and to run
  within-fish cis tests. Not enough to estimate allele frequencies; A7 and B5 do that.
- **Unknown sex and collection site** for our fish until the metadata are found. All eight are
  liver, so tissue is not a confounder, but a methylation difference could reflect sex if that
  is unbalanced.
- **Methylation is one tissue at one time point.** It can show a difference, not that the
  difference causes a phenotype.
- **Duplicated genome.** Late-diverging regions are exactly where mapping and assembly collapse.
  Report MAPQ and depth alongside every result in those regions.
- **Reference bias.** SaNama_1.0 is lean. Any siscowet-specific sequence is invisible on it,
  hence the repeat on ecotype assemblies and later on the graph.

## 6. Compute and storage

Conventions follow project-red-whale, project-herring-copy and project-zostera-copy.

### Gannet: all data staged here, all results saved here

```
/volume1/v1_web/project-nama-cush/          https://gannet.fish.washington.edu/v1_web/project-nama-cush/
  raw/hifi/<run>/            HiFi BAMs with MM/ML tags (first thing to copy)
  raw/<BIOPROJECT>/          public FASTQ + mirror_manifest.tsv
  reference/<ASSEMBLY>/      SaNama_1.0, ecotype assemblies, later SE08 etc.
  assemblies/  alignments/  variants/  methylation/  graph/  popgen/  expression/
```

- Repo holds a manifest per output set (file, bytes, SHA-256, URL). Nothing large is committed.
- `data/data_host.yaml` records the paths, as in the sibling repos. No machine path in configs.
- Expected footprint: HiFi BAMs 0.06 TB; public short reads ~1.5 TB as FASTQ; pangenome release
  ~2 TB if raw ONT is mirrored (Lake Superior subset ~0.5 TB); derived outputs ~1 TB.
  About 4–5 TB total. Gannet had 171 TB free on 2026-10-23.

### Where each job runs

| Machine | Jobs | Why |
|---|---|---|
| **Raven** (48 threads, 247 GB) | HiFi mapping, modkit, DeepVariant, Sniffles2/pbsv, phasing, hifiasm, A1 locus work; nightly SRA-to-gannet mirror | 60 GB of BAMs fits one node easily; raven has write access to gannet |
| **Klone** | Short-read mapping of the RAD, lcWGS and WGS sets (Nextflow; tasks on `srlab ckpt-all`, head job on `coenv compute`); PGGB / Minigraph-Cactus per chromosome and vg genotyping (`srlab cpu-g2-mem2x`, 503 GB); BRAKER3 if re-annotating | Many small parallel tasks, or memory beyond raven |
| **Desktops / Mac** | Metadata, statistics on per-region tables, DMR calling from bedMethyl, figures, Quarto site | Small inputs pulled from gannet over HTTPS |

Rules carried over from the sibling projects:

- Klone: work, logs and `NXF_TEMP` on `/gscratch/srlab/$USER/nama-cush/`, not `/gscratch/scrubbed`
  (21-day purge; it filled and killed runs on 2026-11-25 and 2026-12-04). Use node-local `/scr`
  for large temp. Do not export `TMPDIR`. Repo checkout in `/gscratch/srlab/$USER/github/`.
- Klone: Apptainer with biocontainers pinned by tag, pulled serially. `publish_mode = 'copy'`.
- Raven: data on the RAID0 volume is not safe until it is also on gannet. Check `df -h` first.
  Long jobs under tmux or `setsid nohup`, resumable with `.done` markers.
- Whether klone can write to gannet is recorded differently in red-whale (yes, 2026-12-01) and
  zostera (no). Test once at setup; if it fails, pull to raven and upload from there.

## 7. Order of work

| Phase | Work | Done when |
|---|---|---|
| 0 | Copy HiFi BAMs into the project tree on gannet with checksums; count bases per fish. Recover sample metadata. Email the pangenome authors. Finish the SRA inventory and start the mirror. Set up gannet tree, `data_host.yaml`, klone and raven profiles | BAMs readable from gannet; metadata table committed; mirror running |
| 1 | A1 | Read-level verdict on the translocation and the three genes, per fish |
| 2 | A2, A4, A5 | Variant, methylation and cis-classification tables with manifests |
| 3 | A3, A6 | Scaffolded assemblies, first graph, ohnolog partition and enrichment tests |
| 4 | A7, A8 | Population frequencies and expression at candidates |
| 5 | Track B | Starts on data release; B2 first |
| 6 | Candidate ranking, site, manuscript | – |

Phases 1 and 2 need only data already in hand. Phase 4's mirroring starts in Phase 0 because
downloads are the slow part.

## 8. Decisions needed from Steven

1. **Sample metadata**: tissue is liver. Who collected the 8 fish, and where is the record of
   lake, sex and ecotype assignment?
2. **Contact with the Buffalo / USGS group**: ask for early access, or wait for release?
3. **More sequencing**: humper and redfin fish, or a second tissue, would address the two largest
   limits. In scope or not?
