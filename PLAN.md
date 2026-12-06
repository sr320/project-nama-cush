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
- **Sample metadata, updated 2026-12-06.** Tissue is liver (from Steven, 2026-12-05). The
  read-group sample name in the BAMs is `AS-266_Goetz-Pool1`, and Steven confirmed the fish came
  through the Goetz lab. Parentage results (`metadata/hifi_crosses.tsv`) show all eight are
  hatchery crosses of PIT-tagged parents, lean x lean or siscowet x siscowet, with IDs `F2LT-*`.
  They were reared, not wild-caught. Still not recorded: generation and number of wild founders,
  source lake and site of the founders, age, length and lipid at sampling. The paper's methylation is from muscle, so its methylation results and ours are not
  directly comparable; liver is the more relevant tissue for lipid metabolism and for *hp*.
- **The fish are four families, not eight independent fish.** Siscowet bc2071, bc2072 and bc2096
  are full sibs and bc2073 shares no parent with them. Leans bc2041 and bc2069 are full sibs;
  bc2068 and bc2070 share a dam. The sheet does not list barcodes; fish were matched by
  relatedness (`code/02.13-relatedness.py`) and by sex from sdY reads (`code/02.15-sex-sdy.sh`).
  Sex is 2 male and 2 female in lean, 1 male and 3 female in siscowet.

### 3.2 Public data (NCBI, queried 2026-12-05)

| Accession | What | Size | Use |
|---|---|---|---|
| GCF_016432855.1 SaNama_1.0 | Reference; Seneca lean doubled haploid; linkage-map anchored | 2.3 Gb | Coordinates until SE08 is released |
| PRJNA682269 | Reference raw reads: PacBio Sequel CLR 267 Gb, Hi-C 151 Gb | 418 Gb | Hi-C not usable for our fish; low priority |
| PRJNA1077361 | Illumina WGS, 6 Lake Superior fish (3 lean, 3 siscowet; LS01–LS09), ~15x | 257 Gb | SNVs and SV genotyping; the same fish the paper reused |
| PRJNA1565482 | RAD-seq, 222 fish, lean / siscowet / humper by site and year (Smith et al. 2026) | 174 Gb | Allele frequencies at candidates; the chr1 60–80 Mb signal |
| PRJNA795963 | 742 runs, lean × siscowet common-garden families (Euclide et al. 2022) | 593 Gb | Heritable-trait association. RAD-seq (SbfI bestRAD), not WGS; cross per fish on Dryad (see `metadata/literature_notes.md`) |
| PRJNA1188166 | lcWGS, 190 fish, Great Slave Lake (Bernos et al. 2024) | 1,789 Gb | Second lake. No ecotype labels (genetic clusters only, ~1.1x); not used for the ecotype contrast |
| PRJNA316738 | Liver RNA-seq, lean and siscowet, ± lamprey parasitism, 36 bp SE | 18 Gb | Expression at candidates; annotation evidence |
| PRJNA79487, PRJNA187505, PRJNA233960 | Older lean vs siscowet transcriptomes (Goetz et al.) | small | Expression at candidates, incl. *hp* |
| PRJNA682236 | RNA-seq, 43 runs, multi-sample (Trent) | 308 Gb | Annotation evidence; multi-tissue if labelled |
| PRJNA608030 | RAD-capture linkage map | – | Anchoring contigs; recombination |
| PRJNA359354 | GBS (Ion Proton), 501 Lake Superior fish, all four ecotypes by sample name: 158 FT (siscowet), 150 LT (lean), 116 RF (redfin), 77 HT (humper) (Perreault-Payette et al. 2017) | 129 Gb | The only public redfin data; allele frequencies across four ecotypes |
| PRJNA313908 | RADseq, 321 fish, 12 Laurentian Shield lakes; SRA labels piscivorous 180, planktivorous 117, stocked 24 (Bernatchez et al. 2016) | – | Parallelism outside Lake Superior at candidates |
| PRJNA397597, PRJNA474442 | Single-end RAD/GBS, 673 + 425 fish, Quebec populations, no ecotype labels (Perrier et al. 2017; Ferchaud et al. 2018) | – | Not used |
| Other *Salvelinus* assemblies | *S. alpinus*, *S. fontinalis*, *S. malma*, *S. confluentus* (chromosome level) | – | Outgroups to polarize SVs and ohnolog divergence |

The full run table (3,268 runs, 4.5 Tb of bases, 1.8 TB as SRA files) is in
`metadata/sra_runs.tsv`, pulled per BioProject on 2026-12-05. PRJNA608030 lists 365 experiments
but returned no run rows and needs a second look. I found no public WGBS, RRBS, ATAC or ChIP
data for this species.

## 4. Analyses

### Two primary references

Every read-based analysis is run on both, and results are reported on both. The siscowet
assembly became a primary reference on 2026-12-05, and the pre-purge version was chosen the
same day (reason below).

| | SaNama_1.0 (GCF_016432855.1) | Siscowet pre-purge assembly (`pb-hifiasm-siscowet-assembly.fa`) |
|---|---|---|
| Source | Seneca Lake lean, doubled haploid | hifiasm on the four siscowet HiFi fish pooled, as assembled |
| Contiguity | 42 chromosomes, linkage-map anchored | 24,184 contigs, 4.01 Gb, N50 514 kb |
| Genes | RefSeq | To be made: Liftoff from RefSeq, then Helixer or BRAKER3 |
| Sees | Anything shared with lean | Siscowet-specific sequence and arrangement |
| Blind to | Sequence absent from a lean genome | Sequence absent from these four siscowet |

**Why pre-purge.** The purged assembly (`siscowet.purged.fa`, 8,159 contigs, 2.84 Gb) lacks about
1.3 Mb around the candidate block (SaNama_1.0 chr1 58.87 to 60.22 Mb). The three pre-purge
contigs that carry it (ptg001558l, ptg004907l, ptg001716l) were removed by purge_dups, most likely
as copies of the chr30 homeolog. Siscowet reads from the block would then be forced onto the
homeolog. The purge removed 1.17 Gb in all, so other late-diverging regions are probably
affected too.

**What pre-purge costs.** The assembly is 4.01 Gb for a genome of about 2.4 Gb, so much of it is
present twice as alternative haplotypes. Where that happens:

- Reads split between the two copies and get mapping quality 0. A MAPQ filter would empty exactly
  those regions, so depth and MAPQ are reported for every result and filters are applied per
  region, not globally.
- One locus can appear as two contigs. Results are collapsed to SaNama_1.0 position through the
  lift-over before counting loci.
- A haplotig map (which contigs are alternative copies of which) is built once, from the assembly
  aligned to itself and to SaNama_1.0, and every table is annotated with it.

How the two references are kept comparable:

- **Coordinates.** Reads are mapped to the contigs as assembled. Chromosome positions for display
  come from aligning contigs to SaNama_1.0. That placement cannot be used as evidence about
  arrangement, because it is copied from the lean reference.
- **Crossing between them.** A whole-genome alignment of the two (minimap2 asm5, chained) gives a
  lift-over. Every result table carries both coordinates where the region aligns, and is flagged
  where it does not.
- **A result counts as reference-robust** when it appears on both. A result on one only is kept
  and labelled.
- **Limits of the siscowet assembly.** Each contig is a mosaic of the haplotypes of four fish. It
  is contig-level, so any rearrangement larger than a contig is invisible on it. Contigs can be
  chimeric: one purged contig joins chr4 to chr1 through a 5 kb repeat that reads do not span.
- The purged siscowet assembly and the lean assemblies are secondary checks only.

Alignments of all eight fish to both references already exist from project-lake-trout (pbmm2
1.17, CCS preset, from the same BAMs: `analyses/05-pacbio-align/` and `analyses/17-pacbio-align/`)
and are reused after a read-count check.

### Track A: runs on data available today

**A1. Test the chr1/chr3 translocation and the three candidate genes with HiFi reads.** Quick, and
decisive either way.

- Map all 8 fish to both primary references and to the lean assembly (pbmm2, HiFi preset; keep MAPQ).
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
- SVs: Sniffles2 multi-sample and pbsv against each primary reference, plus assembly-based calls
  from A3. SNVs and indels likewise on both.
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
- Call on both primary references. DMRs are called on each and matched through the lift-over.
- Mask CpGs destroyed or created by SNVs in each fish (from A2), so sequence differences are not
  counted as methylation differences.
- DMRs with DSS (handles low coverage by smoothing). Run as covariate where the model allows.
  The 35 ways of splitting 8 fish into 4 + 4 are not an empirical null: five of them keep the
  three siscowet sibs together and those dominate. Test in fish that share no parent instead
  (`code/02.14-family-aware.py`), and treat family as the unit.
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

- The ohnolog partition needs chromosome-scale synteny, so it is built on SaNama_1.0 only and
  carried to siscowet coordinates through the lift-over.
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
- **Two families per ecotype, two ecotypes.** Three of the four siscowet are full sibs, and the
  leans are a full-sib pair and a half-sib pair. Enough to find and characterize variants and to
  run within-fish cis tests. A difference between the groups can be a difference between
  families, so every ecotype contrast is checked in fish that share no parent, and only one
  siscowet (bc2073) is outside the sib family. Not enough to estimate allele frequencies; A7 and
  B5 do that.
- **Hatchery lines.** The fish descend from an unknown number of wild founders, so a fixed
  difference between the lean and siscowet lines may be a founder effect. The public population
  samples (A7) are the check. The gain is a shared rearing environment: a methylation difference
  between the lines is not a response to depth or diet in the lake.
- **Sex** is known (2 male, 2 female lean; 1 male, 3 female siscowet). Both lean males are the
  two shallowest fish, so sex and depth are confounded in that pair.
- **Methylation is one tissue at one time point.** It can show a difference, not that the
  difference causes a phenotype.
- **Duplicated genome.** Late-diverging regions are exactly where mapping and assembly collapse.
  Report MAPQ and depth alongside every result in those regions.
- **Reference bias.** SaNama_1.0 is lean and the siscowet assembly is siscowet, so each favours
  its own ecotype's reads. Running both, and later the graph, is how that is measured.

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
| **Tillicum** (H200 GPUs, $0.90 per GPU-hour) | DeepVariant on both references through Parabricks; Helixer gene models on the siscowet assembly; GPU BWA-MEM for the public WGS sets; Dorado if ONT raw signal is released | The only steps here with a GPU implementation. Everything else is CPU-bound and stays on raven or klone |
| **Desktops / Mac** | Metadata, statistics on per-region tables, DMR calling from bedMethyl, figures, Quarto site | Small inputs pulled from gannet over HTTPS |

Tillicum specifics (from the UW docs and the account notice, 2026-12-05):

- Account `srlab` has 100 free GPU-hours and a usage limit set at 100 hours. Track with `hyakusage`.
- Login `tillicum.hyak.uw.edu` with Duo, so a person starts each session. Partition `gpu-h200`,
  request with `--gres=gpu:N`; each GPU brings at most 8 CPUs and about 200 GB RAM. `normal` QOS
  runs up to 24 h. `gpu-h200-mig` gives a one-seventh GPU slice at 0.143 of the rate.
- Storage: `/gpfs/projects/srlab` is 100 GB, shared by the whole lab and purged at project end.
  Working files go in `/gpfs/scrubbed/` (60-day purge). Nothing is kept there; inputs come from
  gannet and results go back to gannet. Transfers run on the login node.
- Parabricks and Helixer are not installed as modules. Both run as containers with
  `apptainer run --nv`; keep the Apptainer cache out of the 10 GB home.
- Budget: DeepVariant for 8 fish on 2 references and one Helixer run should fit well inside the
  100 hours. That is an estimate; the first fish is the benchmark, run before the rest.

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

1. **Sample metadata**: parentage and sex received 2026-12-06. Still needed: generation and
   founders of the hatchery lines, whether the parents are related, age and size at sampling,
   which of bc2072 and bc2096 is F2LT-417, and what "LL" means under deformity.
2. **Contact with the Buffalo / USGS group**: ask for early access, or wait for release?
3. **More sequencing**: more families now matter most. One more unrelated siscowet family, and
   unrelated leans, would do more for the ecotype contrast than depth, humper and redfin fish or
   a second tissue. In scope or not?
