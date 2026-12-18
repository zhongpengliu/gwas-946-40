#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(rMVP)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8) {
  stop("Usage: prepare_rmvp.R <vcf> <traits.clean.tsv> <chrom.mapid> <q_rmvp.tsv> <traits_comma> <out_dir> <seed> <threads>")
}
vcf_file   <- normalizePath(args[1], mustWork = TRUE)
phe_file   <- normalizePath(args[2], mustWork = TRUE)
cmap_file  <- normalizePath(args[3], mustWork = TRUE)
q_file     <- normalizePath(args[4], mustWork = TRUE)
traits_req <- strsplit(args[5], ",", fixed = TRUE)[[1]]
out_dir    <- args[6]
seed       <- as.integer(args[7])
set.seed(seed)

ncpus <- as.integer(args[8])
if (is.na(ncpus) || ncpus < 1L) stop("Invalid CPU count")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, mustWork = TRUE)
setwd(out_dir)


if (length(Sys.glob("mvp.geno.*")) || file.exists("mvp.phe")) {
  stop("rMVP output already exists. Use a new batch.")
}

# Build rMVP phenotype input aligned strictly to traits.clean.tsv
phe_raw <- fread(phe_file, header = TRUE, colClasses = c(Taxa = "character"))
phe_in_path <- file.path(out_dir, "rmvp_pheno_input.tsv")
fwrite(phe_raw[, c("Taxa", traits_req), with = FALSE], file = phe_in_path, sep = "\t", quote = FALSE, na = "NA")

cat(sprintf("[Stage04] rMVP %s, SNP.impute default = %s\n", as.character(packageVersion("rMVP")),
            paste(deparse(formals(MVP.Data)$SNP.impute), collapse = " ")))
MVP.Data(fileVCF = vcf_file, filePhe = phe_in_path, fileKin = FALSE, filePC = FALSE, out = "mvp", ncpus = ncpus)
genotype  <- attach.big.matrix("mvp.geno.desc")
phenotype <- read.table("mvp.phe", header = TRUE, stringsAsFactors = FALSE,
                        check.names = FALSE, colClasses = c(Taxa = "character"))
ind_vec <- trimws(readLines("mvp.geno.ind"))
if (anyDuplicated(ind_vec) || !identical(ind_vec, as.character(phenotype[[1]])) || !identical(ind_vec, as.character(phe_raw$Taxa))) {
  stop("Sample order mismatch between mvp.geno.ind, mvp.phe, and traits.clean.tsv/q_rmvp!")
}

# Reject accidental missing-value recoding or a stale rMVP phenotype cache.
for (tr in traits_req) {
  if (!tr %in% names(phenotype) ||
      !isTRUE(all.equal(as.numeric(phenotype[[tr]]), as.numeric(phe_raw[[tr]])))) {
    stop("rMVP phenotype differs from Stage 02 for ", tr)
  }
}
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
