#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(rMVP)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script)), "..", "rmvp_traits.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
  stop("Usage: prepare_rmvp.R <vcf> <traits.clean.tsv> <q_rmvp.tsv> <traits_comma> <out_dir> <seed> <threads>")
}
vcf_file   <- normalizePath(args[1], mustWork = TRUE)
phe_file   <- normalizePath(args[2], mustWork = TRUE)
q_file     <- normalizePath(args[3], mustWork = TRUE)
traits_req <- strsplit(args[4], ",", fixed = TRUE)[[1]]
out_dir    <- args[5]
seed       <- as.integer(args[6])
set.seed(seed)

ncpus <- as.integer(args[7])
if (is.na(ncpus) || ncpus < 1L) stop("Invalid CPU count")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)
setwd(out_dir)

if (length(Sys.glob("mvp.geno.*")) || file.exists("mvp.phe")) {
  stop("rMVP output already exists. Use a new batch.")
}

# Import genotypes only. The Stage 03 covariate matrix is in FAM order.
cat(sprintf("[Stage04] rMVP %s, SNP.impute default = %s\n", as.character(packageVersion("rMVP")),
            paste(deparse(formals(MVP.Data)$SNP.impute), collapse = " ")))
MVP.Data(fileVCF = vcf_file, fileKin = FALSE, filePC = FALSE, out = "mvp", ncpus = ncpus)
genotype <- attach.big.matrix("mvp.geno.desc")
ind_vec <- trimws(readLines("mvp.geno.ind"))
phenotype <- read_rmvp_traits(phe_file, traits_req, ind_vec, require_order = TRUE)
K <- MVP.K.VanRaden(genotype, cpu = ncpus)
# Use unified Stage 03 PCA matrix (no internal PCA recomputation)
CV_mat <- as.matrix(fread(q_file, header = TRUE))
storage.mode(CV_mat) <- "double"
if (any(!is.finite(CV_mat))) stop("Nonfinite rMVP covariates")
if (nrow(CV_mat) != nrow(phenotype)) {
  stop(sprintf("Row mismatch between CV (%d) and phenotype (%d)", nrow(CV_mat), nrow(phenotype)))
}

# Fit the same VanRaden K once. Each independent MLM scan reads these exact inputs.
saveRDS(list(K = K, CV = CV_mat, traits = phenotype), "mlm_inputs.rds", compress = FALSE)
cat("rMVP inputs prepared for", length(traits_req), "traits\n")
