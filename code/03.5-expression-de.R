#!/usr/bin/env Rscript
# PLAN.md A8: lean v siscowet liver expression from PRJNA316738 (Goetz et al. 2016), salmon
# quantifications from 03.4-expression-salmon.sh. Lanes are summed per fish (tximport, gene level,
# transcript -> gene from the RefSeq GFF). DESeq2 contrasts:
#   main:        non-parasitized lean v siscowet (6 v 6), the clean ecotype contrast
#   secondary:   parasitized lean v siscowet (6 v 6), to see whether the direction holds
# Writes genome-wide tables and a chr38 17.0-21.6 Mb table with SNV scan peaks marked.
# Usage: 03.5-expression-de.R <quant_dir> <tx2gene.tsv> <runs.tsv> <genomic_genes.tsv> <out_dir>
#   genomic_genes.tsv: gene, chrom, start, end, product (protein-coding genes from the RefSeq GFF)
suppressMessages({ library(tximport); library(DESeq2) })
a <- commandArgs(TRUE)
qdir <- a[1]; tx2g <- read.delim(a[2], header = FALSE, col.names = c("tx", "gene"))
runs <- read.delim(a[3]); genes <- read.delim(a[4]); out <- a[5]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

files <- file.path(qdir, runs$run, "quant.sf"); names(files) <- runs$run
stopifnot(all(file.exists(files)))
txi <- tximport(files, type = "salmon", tx2gene = tx2g, ignoreTxVersion = FALSE)
# sum lanes per fish
fish <- unique(runs$fish)
sumcols <- function(m) sapply(fish, function(f) rowSums(m[, runs$run[runs$fish == f], drop = FALSE]))
counts <- round(sumcols(txi$counts))
meta <- unique(runs[, c("fish", "ecotype", "treatment")]); rownames(meta) <- meta$fish
meta <- meta[fish, ]; meta$ecotype <- factor(meta$ecotype, levels = c("lean", "siscowet"))
write.table(data.frame(gene = rownames(counts), counts, check.names = FALSE),
            file.path(out, "gene_counts_per_fish.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# mapping summary
mr <- sapply(runs$run, function(r) {
  j <- readLines(file.path(qdir, r, "aux_info", "meta_info.json"))
  as.numeric(sub('.*"percent_mapped": ([0-9.]+).*', "\\1", grep("percent_mapped", j, value = TRUE)))
})
write.table(data.frame(runs, percent_mapped = mr), file.path(out, "mapping.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

contrast <- function(trt) {
  keep <- meta$treatment == trt
  dds <- DESeqDataSetFromMatrix(counts[, keep], meta[keep, ], ~ ecotype)
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("ecotype", "siscowet", "lean"))
  nc <- counts(dds, normalized = TRUE)
  d <- data.frame(gene = rownames(res), baseMean = res$baseMean,
                  log2FC_siscowet_vs_lean = res$log2FoldChange, lfcSE = res$lfcSE,
                  pvalue = res$pvalue, padj = res$padj,
                  lean_mean_norm = rowMeans(nc[, meta$ecotype[keep] == "lean"]),
                  siscowet_mean_norm = rowMeans(nc[, meta$ecotype[keep] == "siscowet"]))
  d <- merge(d, genes, by = "gene", all.x = TRUE)
  d <- d[order(d$pvalue), ]
  write.table(d, file.path(out, sprintf("de_%s.tsv", trt)), sep = "\t", quote = FALSE, row.names = FALSE)
  d
}
np <- contrast("nonparasitized"); pa <- contrast("parasitized")

reg <- merge(np[, c("gene", "chrom", "start", "end", "product", "baseMean", "log2FC_siscowet_vs_lean", "pvalue", "padj")],
             pa[, c("gene", "log2FC_siscowet_vs_lean", "pvalue", "padj")],
             by = "gene", suffixes = c("_np", "_parasitized"))
reg <- reg[which(reg$chrom == "NC_052344.1" & reg$start <= 21600000 & reg$end >= 17000000), ]
reg <- reg[order(reg$start), ]
reg$in_scan_peak <- ifelse(reg$start <= 19100000 & reg$end >= 18800000, "peak2",
                    ifelse(reg$start <= 20100000 & reg$end >= 19800000, "peak6", ""))
write.table(reg, file.path(out, "de_chr38_region.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

s <- c(fish = ncol(counts),
       genes_tested_np = nrow(np), padj05_np = sum(np$padj < 0.05, na.rm = TRUE),
       genes_tested_parasitized = nrow(pa), padj05_parasitized = sum(pa$padj < 0.05, na.rm = TRUE),
       chr38_region_genes_tested = nrow(reg),
       chr38_region_padj05_np = sum(reg$padj_np < 0.05, na.rm = TRUE),
       chr38_region_p05_np = sum(reg$pvalue_np < 0.05, na.rm = TRUE),
       median_percent_mapped = median(mr))
write.table(data.frame(metric = names(s), value = s), file.path(out, "summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(s)
print(reg[which(reg$in_scan_peak != "" | reg$pvalue_np < 0.05), c("gene", "start", "product", "baseMean",
      "log2FC_siscowet_vs_lean_np", "pvalue_np", "padj_np", "log2FC_siscowet_vs_lean_parasitized", "pvalue_parasitized")])
