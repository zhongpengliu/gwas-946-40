#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Fast3VmrMLM))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: run_fast3_qtn.R <geno_prefix> <phe_csv> <out_dir> <n_threads> [svpal] [svrad] [svmlod] [seed=2026]")
fileGen <- args[1]; filePhe <- args[2]; fileOut <- args[3]; nThreads <- as.integer(args[4])
svpal <- if (length(args) >= 5) as.numeric(args[5]) else 0.01
svrad <- if (length(args) >= 6) as.numeric(args[6]) else 2e4
svmlod <- if (length(args) >= 7) as.numeric(args[7]) else 3
seed <- if (length(args) >= 8) as.integer(args[8]) else 2026L
set.seed(seed)
dir.create(fileOut, recursive = TRUE, showWarnings = FALSE)
Fast3VmrMLM(fileGen = fileGen, filePhe = filePhe, fileKin = NULL, filePS = NULL,
            fileOut = fileOut, genoType = "SNP", trait = 1,
            svpal = svpal, svrad = svrad, svmlod = svmlod, nThreads = nThreads, DrawPlot = FALSE)
cat("FAST3_QTN_DONE\n")
