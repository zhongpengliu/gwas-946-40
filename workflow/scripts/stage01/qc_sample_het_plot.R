#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: qc_sample_het_plot.R <sample_qc_summary.tsv> <het_cutoff> <out.pdf>")
dt <- fread(args[1]); cutoff <- as.numeric(args[2]); out_pdf <- args[3]
hlabel <- sprintf("Total: %d   Mean: %.3f   Median: %.3f\nCutoff: %.3f   Removed(HET): %d",
                  nrow(dt), mean(dt$HET, na.rm = TRUE), median(dt$HET, na.rm = TRUE), cutoff, sum(dt$FAIL_HET == 1))
p <- ggplot(dt, aes(x = HET)) +
  geom_histogram(bins = 40, color = "black", fill = "#F0AD4E", boundary = 0) +
  geom_vline(xintercept = cutoff, linetype = "dashed", color = "#D9534F", linewidth = 0.9) +
  xlab("Sample Observed Heterozygosity (HET)") + ylab("Sample Count") +
  ggtitle("Sample Heterozygosity Distribution (Decoupled Core SNPs)") +
  annotate("text", x = Inf, y = Inf, label = hlabel, vjust = 1.4, hjust = 1.05, size = 3.6) +
  theme_bw(base_size = 12)
ggsave(out_pdf, p, width = 9, height = 6)
