#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Fast3VmrMLM))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("Usage: run_fast3_qei.R <geno_prefix> <phe_csv> <out_dir> <n_threads> <n_env> [svpal] [svrad] [svmlod] [seed=2026]")
fileGen <- args[1]; filePhe <- args[2]; fileOut <- args[3]; nThreads <- as.integer(args[4]); nEnv <- as.integer(args[5])
svpal <- if (length(args) >= 6) as.numeric(args[6]) else 0.01
svrad <- if (length(args) >= 7) as.numeric(args[7]) else 2e4
svmlod <- if (length(args) >= 8) as.numeric(args[8]) else 3
seed <- if (length(args) >= 9) as.integer(args[9]) else 2026L
set.seed(seed)
dir.create(fileOut, recursive = TRUE, showWarnings = FALSE)
Fast3VmrMLM_MEJA(fileGen = fileGen, filePhe = filePhe, fileKin = NULL, filePS = NULL,
                 fileOut = fileOut, genoType = "SNP", trait = 1, n_en = c(nEnv),
                 svpal = svpal, svrad = svrad, svmlod = svmlod, nThreads = nThreads, DrawPlot = FALSE)
cat("FAST3_QEI_DONE\n")
