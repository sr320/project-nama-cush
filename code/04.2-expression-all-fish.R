#!/usr/bin/env Rscript
# Lean v siscowet liver expression from PRJNA316738 using all 24 fish.
# 03.5 compared 6 v 6 within the non-parasitized and within the parasitized fish.
# Here the 12 lean are compared with the 12 siscowet in one model, with lamprey
# parasitism as a covariate (~ treatment + ecotype), which doubles the fish
# behind the ecotype contrast.
# Usage: 04.2-expression-all-fish.R <gene_counts_per_fish.tsv(.gz)> <genes.tsv> <out.tsv>
#   fish names carry the design: NP = non-parasitized, P = parasitized; LL = lean, SL = siscowet
suppressMessages(library(DESeq2))
a <- commandArgs(TRUE)
x <- read.delim(a[1], check.names = FALSE); genes <- read.delim(a[2])
counts <- as.matrix(x[, -1]); rownames(counts) <- x$gene
meta <- data.frame(row.names = colnames(counts),
                   treatment = factor(ifelse(grepl("^NP", colnames(counts)), "nonparasitized", "parasitized")),
                   ecotype = factor(ifelse(grepl("LL", colnames(counts)), "lean", "siscowet"), levels = c("lean", "siscowet")))
print(table(meta))
dds <- DESeqDataSetFromMatrix(counts, meta, ~ treatment + ecotype)
dds <- dds[rowSums(counts(dds) >= 10) >= 6, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("ecotype", "siscowet", "lean"))
nc <- counts(dds, normalized = TRUE)
d <- data.frame(gene = rownames(res), baseMean = res$baseMean, log2FC_siscowet_vs_lean = res$log2FoldChange,
                lfcSE = res$lfcSE, pvalue = res$pvalue, padj = res$padj,
                lean_mean_norm = rowMeans(nc[, meta$ecotype == "lean"]),
                siscowet_mean_norm = rowMeans(nc[, meta$ecotype == "siscowet"]))
d <- merge(d, genes, by = "gene", all.x = TRUE)
d <- d[order(d$pvalue), ]
write.table(d, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat("tested", nrow(d), "padj<0.05", sum(d$padj < 0.05, na.rm = TRUE), "padj<0.1", sum(d$padj < 0.1, na.rm = TRUE),
    "share p<0.05", mean(d$pvalue < 0.05, na.rm = TRUE), "\n")
