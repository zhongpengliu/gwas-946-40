#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(rMVP)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "..", "rmvp_traits.R"))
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

if (!nzchar(precomp)) vcf_file <- normalizePath(vcf_or_dir, mustWork = TRUE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir)
setwd(out_dir)

if (nzchar(precomp)) {
  cat(sprintf("[Stage05 FarmCPU] Attaching precomputed big.matrix from %s\n", precomp))
  genotype <- attach.big.matrix("mvp.geno.desc", backingpath = precomp)
} else {
  if (length(Sys.glob("mvp.geno.*")) || file.exists("mvp.phe")) {
    stop("FarmCPU output already exists. Use a new batch.")
  }
  MVP.Data(fileVCF = vcf_file, fileKin = FALSE, filePC = FALSE, out = "mvp", ncpus = ncpus)
  genotype <- attach.big.matrix("mvp.geno.desc")
  precomp <- out_dir
}
map <- read.table(file.path(precomp, "mvp.geno.map"), header = TRUE, stringsAsFactors = FALSE)
ind_vec <- trimws(readLines(file.path(precomp, "mvp.geno.ind")))
phenotype <- read_rmvp_traits(phe_file, tr, ind_vec)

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
