#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Usage: qc_missing_plot.R <plink.lmiss> <plink.imiss> <out.prefix> <sample.max.missing> <core.max.geno>")
lfile <- args[1]; ifile <- args[2]; prefix <- args[3]
imiss <- fread(ifile)
lmiss <- fread(lfile, select = "F_MISS")

slabel <- sprintf("Total: %d   Mean: %.4f   Max: %.4f", nrow(imiss), mean(imiss$F_MISS), max(imiss$F_MISS))
psample <- ggplot(imiss, aes(x = F_MISS)) +
  geom_histogram(bins = 35, color = "black", fill = "#E69F00", boundary = 0) +
  geom_vline(xintercept = as.numeric(args[4]), linetype = "dashed", color = "red", linewidth = 0.8) +
  xlab("Sample Missing Rate (F_MISS)") + ylab("Sample Count") +
  ggtitle("Sample Genotyping Missing Rate (Core Panel)") +
  annotate("text", x = Inf, y = Inf, label = slabel, vjust = 1.6, hjust = 1.05, size = 3.8) +
  theme_bw(base_size = 12)

vlabel <- sprintf("Total: %s   Mean: %.4f", format(nrow(lmiss), big.mark = ","), mean(lmiss$F_MISS))
pvariant <- ggplot(lmiss, aes(x = F_MISS)) +
  geom_histogram(bins = 40, color = "black", fill = "#56B4E9", boundary = 0) +
  geom_vline(xintercept = as.numeric(args[5]), linetype = "dashed", color = "red", linewidth = 0.8) +
  xlab("Variant Missing Rate (F_MISS)") + ylab("Variant Count") +
  ggtitle("Variant Genotyping Missing Rate (Core Panel)") +
  annotate("text", x = Inf, y = Inf, label = vlabel, vjust = 1.6, hjust = 1.05, size = 3.8) +
  theme_bw(base_size = 12)

ggsave(paste0(prefix, ".sample_missing.pdf"), psample, width = 9, height = 6)
ggsave(paste0(prefix, ".variant_missing.pdf"), pvariant, width = 9, height = 6)
