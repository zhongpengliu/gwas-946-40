#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(rMVP)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) stop("Usage: run_rmvp_farmcpu.R <vcf_or_precomp_dir> <traits.clean.tsv> <chrom.mapid> <pca_covariates.tsv> <trait> <out_dir> [seed=2026] [precomp_mvp_dir] [threads=1]")
vcf_or_dir <- args[1]
phe_file   <- normalizePath(args[2], mustWork = TRUE)
cmap_file  <- normalizePath(args[3], mustWork = TRUE)
q_file     <- normalizePath(args[4], mustWork = TRUE)
tr         <- args[5]
out_dir    <- args[6]
seed       <- if (length(args) >= 7) as.integer(args[7]) else 2026L
precomp    <- if (length(args) >= 8 && nzchar(args[8])) normalizePath(args[8], mustWork = TRUE) else ""
set.seed(seed)
ncpus <- if (length(args) >= 9L) as.integer(args[9]) else 1L
if (is.na(ncpus) || ncpus < 1L) stop("Invalid thread count")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)

phe_raw <- fread(phe_file, header = TRUE, colClasses = list(character = "Taxa"))
if (anyNA(phe_raw$Taxa) || anyDuplicated(phe_raw$Taxa)) stop("Invalid FarmCPU phenotype IDs")
if (!(tr %in% colnames(phe_raw))) stop("Trait missing from traits.clean.tsv: ", tr)

if (nzchar(precomp) && file.exists(file.path(precomp, "mvp.geno.desc"))) {
  cat(sprintf("[Stage05 FarmCPU] Attaching precomputed big.matrix from %s\n", precomp))
  genotype <- attach.big.matrix("mvp.geno.desc", backingpath = precomp)
  map      <- read.table(file.path(precomp, "mvp.geno.map"), header = TRUE, stringsAsFactors = FALSE)
  ind_vec  <- trimws(readLines(file.path(precomp, "mvp.geno.ind")))
  idx <- match(ind_vec, as.character(phe_raw$Taxa))
  if (anyNA(idx) || anyDuplicated(ind_vec) || length(ind_vec) != nrow(phe_raw)) stop("Sample order mismatch between precomp mvp.geno.ind and traits.clean.tsv!")
  phenotype <- data.frame(Taxa = ind_vec, Val = as.numeric(phe_raw[[tr]][idx]), stringsAsFactors = FALSE)
  colnames(phenotype) <- c("Taxa", tr)
} else {
  if (length(Sys.glob("mvp.geno.*")) || file.exists("mvp.phe")) {
    stop("FarmCPU output already exists. Use a new batch.")
  }
  vcf_file <- normalizePath(vcf_or_dir, mustWork = TRUE)
  phe_in <- file.path(out_dir, "rmvp_farmcpu_phe.tsv")
  fwrite(phe_raw[, c("Taxa", tr), with = FALSE], file = phe_in, sep = "\t", quote = FALSE, na = "NA")
  MVP.Data(fileVCF = vcf_file, filePhe = phe_in, fileKin = FALSE, filePC = FALSE, out = "mvp", ncpus = ncpus)
  genotype  <- attach.big.matrix("mvp.geno.desc")
  map       <- read.table("mvp.geno.map", header = TRUE, stringsAsFactors = FALSE)
  phenotype <- read.table("mvp.phe", header = TRUE, stringsAsFactors = FALSE)
  ind_vec   <- trimws(readLines("mvp.geno.ind"))
  if (!identical(ind_vec, as.character(phenotype[[1]])) || !identical(ind_vec, as.character(phe_raw$Taxa))) {
    stop("Sample order mismatch between mvp.geno.ind, mvp.phe, and traits.clean.tsv/q_rmvp!")
  }
}

# Align by IID even when a precomputed rMVP matrix has a different sample order.
pc <- fread(q_file, header = TRUE, colClasses = list(character = "IID"))
idx_pc <- match(ind_vec, pc$IID)
pc_names <- grep("^PC[0-9]+$", names(pc), value = TRUE)
if (anyNA(idx_pc) || anyDuplicated(pc$IID) || nrow(pc) != length(ind_vec) || !length(pc_names)) {
  stop("FarmCPU covariate IDs or PC columns do not match genotypes")
}
CV_mat <- as.matrix(pc[idx_pc, ..pc_names])
storage.mode(CV_mat) <- "double"
if (any(!is.finite(CV_mat))) stop("Invalid FarmCPU covariates")

MVP(phe = phenotype[, 1:2, drop = FALSE], geno = genotype, map = map,
    CV.FarmCPU = CV_mat, nPC.FarmCPU = 0,
    priority = "speed", ncpus = ncpus, maxLoop = 10, method.bin = "static",
    threshold = 0.05, method = c("FarmCPU"), file.output = "pmap", outpath = out_dir)
cat("RMVP_FARMCPU_DONE\n")
