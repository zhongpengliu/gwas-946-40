#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(rMVP)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
  stop("Usage: run_rmvp_mlm.R <vcf> <traits.clean.tsv> <chrom.mapid> <q_rmvp.tsv> <traits_comma> <out_dir> [seed=2026]")
}
vcf_file   <- normalizePath(args[1], mustWork = TRUE)
phe_file   <- normalizePath(args[2], mustWork = TRUE)
cmap_file  <- normalizePath(args[3], mustWork = TRUE)
q_file     <- normalizePath(args[4], mustWork = TRUE)
traits_req <- strsplit(args[5], ",", fixed = TRUE)[[1]]
out_dir    <- args[6]
seed       <- if (length(args) >= 7) as.integer(args[7]) else 2026L
set.seed(seed)

ncpus <- as.integer(Sys.getenv("OMP_NUM_THREADS", unset = "8"))
if (is.na(ncpus) || ncpus < 1L) ncpus <- 8L

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)

cmap <- fread(cmap_file, header = FALSE)
chr_to_num <- setNames(as.character(cmap$V2), as.character(cmap$V1))

if (file.exists("mvp.geno.desc")) {
  unlink(c("mvp.geno.bin", "mvp.geno.desc", "mvp.geno.ind", "mvp.geno.map", "mvp.phe"))
}

# Build rMVP phenotype input aligned strictly to traits.clean.tsv
phe_raw <- fread(phe_file, header = TRUE)
phe_in_path <- file.path(out_dir, "rmvp_pheno_input.tsv")
fwrite(phe_raw[, c("Taxa", traits_req), with = FALSE], file = phe_in_path, sep = "\t", quote = FALSE, na = "NA")

MVP.Data(fileVCF = vcf_file, filePhe = phe_in_path, fileKin = FALSE, filePC = FALSE, out = "mvp", ncpus = ncpus)
genotype  <- attach.big.matrix("mvp.geno.desc")
map       <- read.table("mvp.geno.map", header = TRUE, stringsAsFactors = FALSE)
phenotype <- read.table("mvp.phe", header = TRUE, stringsAsFactors = FALSE)
ind_vec <- trimws(readLines("mvp.geno.ind"))
if (!identical(ind_vec, as.character(phenotype[[1]])) || !identical(ind_vec, as.character(phe_raw$Taxa))) {
  stop("Sample order mismatch between mvp.geno.ind, mvp.phe, and traits.clean.tsv/q_rmvp!")
}

K <- MVP.K.VanRaden(genotype, cpu = ncpus)
# Use unified Stage 03 PCA matrix (no internal PCA recomputation)
CV_mat <- as.matrix(fread(q_file, header = TRUE))
storage.mode(CV_mat) <- "double"
if (nrow(CV_mat) != nrow(phenotype)) {
  stop(sprintf("Row mismatch between CV (%d) and phenotype (%d)", nrow(CV_mat), nrow(phenotype)))
}

for (tr in traits_req) {
  col_idx <- match(tr, colnames(phenotype))
  if (is.na(col_idx)) stop("Trait missing from mvp.phe: ", tr)
  phe_sub <- phenotype[, c(1, col_idx), drop = FALSE]
  cat(sprintf("[Stage04 rMVP-MLM] Running %s (CV_cols=%d, seed=%d)...\n", tr, ncol(CV_mat), seed))
  MVP(
    phe = phe_sub, geno = genotype, map = map, K = K,
    CV.MLM = CV_mat, nPC.MLM = 0,
    priority = "speed", ncpus = ncpus, vc.method = "BRENT",
    threshold = 0.05, method = c("MLM"), file.output = "pmap", outpath = out_dir
  )
}
cat("RMVP_MLM_ALL_DONE\n")
