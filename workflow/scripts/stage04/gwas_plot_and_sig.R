#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(CMplot)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: gwas_plot_and_sig.R <std_gwas.tsv> <out_prefix> <bonf_p> <sugg_p>")
gwas <- fread(args[1], header = TRUE, select = c("SNP", "CHR", "BP", "P"))
prefix <- args[2]; bonf_cut <- as.numeric(args[3]); sugg_cut <- as.numeric(args[4])
gwas <- gwas[!is.na(P) & is.finite(P) & P > 0 & P <= 1]
plot_df <- as.data.frame(gwas)
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
chisq <- qchisq(plot_df$P, df = 1, lower.tail = FALSE)
lam <- median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)

# CMplot draws on our PNG device. Reserve room for the rotated axis title.
plot_margin <- c(5, 6, 3, 2)
png(paste0(prefix, "_manhattan.png"), width = 1440, height = 620, res = 120)
par(mar = plot_margin)
CMplot(plot_df, plot.type = "m", type = "p", LOG10 = TRUE, col = c("blue4", "orange3"),
       mar = plot_margin, lab.cex = 1.1,
       cex = 0.35, threshold = c(bonf_cut, sugg_cut), threshold.col = c("red", "grey30"),
       threshold.lty = c(1, 2), amplify = TRUE, signal.col = c("red", "dodgerblue3"),
       file.output = FALSE, verbose = FALSE)
dev.off()

png(paste0(prefix, "_qq.png"), width = 720, height = 720, res = 120)
par(mar = plot_margin)
CMplot(plot_df, plot.type = "q", box = TRUE, conf.int = TRUE, threshold.col = "red",
       mar = plot_margin, lab.cex = 1.1, main.cex = 1.25,
       main = sprintf("QQ (lambda = %.3f)", lam), file.output = FALSE, verbose = FALSE)
dev.off()
