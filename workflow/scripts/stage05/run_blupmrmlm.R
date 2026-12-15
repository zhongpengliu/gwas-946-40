#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(mrMLM); library(gaston); library(abess)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: run_blupmrmlm.R <geno_csv> <phe_csv> <out_dir> <n_threads> [svmlod] [svrad] [support] [seed=2026]")
fileGen <- normalizePath(args[1], mustWork = TRUE)
filePhe <- normalizePath(args[2], mustWork = TRUE)
outDir <- args[3]; dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
outDir <- normalizePath(outDir, mustWork = TRUE)
svmlod <- if (length(args) >= 5) as.numeric(args[5]) else 3
svrad <- if (length(args) >= 6) as.numeric(args[6]) else 20
support <- if (length(args) >= 7) as.integer(args[7]) else 50
seed <- if (length(args) >= 8) as.integer(args[8]) else 2026L
set.seed(seed)

setwd(outDir)
BLUPmrMLM(fileGen = fileGen, filePhe = filePhe, fileKin = NULL, trait = 1, trait_NA = FALSE,
          fileCov = NULL, PopStrType = NULL, dir = paste0(outDir, "/"), LDmove = TRUE,
          svrad = svrad, svpal = 0.01, svmlod = svmlod, Calc_para = FALSE, Fixed_select = FALSE,
          support.size = support, adequate_fit = TRUE, midresult.output = TRUE)
cat("BLUPMRMLM_DONE\n")
