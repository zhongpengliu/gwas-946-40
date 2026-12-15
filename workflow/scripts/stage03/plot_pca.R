#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(RColorBrewer)
  library(scatterplot3d)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: plot_pca.R <eigenvec> <eigenval> <sample.pop> <out_prefix>")
vec <- as.data.frame(fread(args[1], header = FALSE))
val <- as.data.frame(fread(args[2], header = FALSE))
pop <- as.data.frame(fread(args[3], header = FALSE))
out_pre <- args[4]

rownames(vec) <- as.character(vec$V2)
pop_map <- setNames(as.character(pop$V2), as.character(pop$V1))
grp <- factor(ifelse(is.na(pop_map[rownames(vec)]), "Unknown", pop_map[rownames(vec)]))
pct <- round(val$V1 * 100 / sum(val$V1), 2)

p12 <- ggplot(data.frame(X = vec[[3]], Y = vec[[4]], Group = grp), aes(X, Y, color = Group)) +
  geom_point(size = 2.1, alpha = 0.85) + scale_color_brewer(palette = "Set1") +
  xlab(sprintf("PC1 (%.2f%%)", pct[1])) + ylab(sprintf("PC2 (%.2f%%)", pct[2])) +
  ggtitle("Population PCA (PC1 vs PC2)") + theme_bw(base_size = 12)
ggsave(paste0(out_pre, ".pc1_pc2.pdf"), p12, width = 8, height = 6)

p_scree <- ggplot(data.frame(PC = seq_along(pct), Var = pct), aes(factor(PC), Var)) +
  geom_col(fill = "#3498DB", color = "black", width = 0.65) +
  xlab("PC") + ylab("Variance Explained (%)") + ggtitle("PCA Scree Plot") + theme_bw(base_size = 12)
ggsave(paste0(out_pre, ".scree.pdf"), p_scree, width = 7, height = 5)
