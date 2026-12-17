#!/usr/bin/env Rscript
# Stage 05: GAPIT-BLINK on shared 30k panel with EXTERNAL Q covariate (PCA.total = 0!)
suppressPackageStartupMessages({
  library(data.table)
  library(BEDMatrix)
})
env_libs <- Sys.getenv("PROJECT_R_LIBS", unset = "")
if (nzchar(env_libs)) {
  .libPaths(c(unlist(strsplit(env_libs, .Platform$path.sep, fixed = TRUE)), .libPaths()))
}
library(GAPIT)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) stop("Usage: run_blink.R <geno30k_prefix> <traits.clean.tsv> <chrom.mapid> <q_gapit.tsv> <trait> <out_dir> [seed=2026]")
prefix <- args[1]; phe_path <- args[2]; cmap_path <- args[3]; q_path <- args[4]; tr <- args[5]; out_dir <- args[6]
seed <- if (length(args) >= 7) as.integer(args[7]) else 2026L
set.seed(seed)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)

bim <- fread(paste0(prefix, ".bim"), header = FALSE)
fam <- fread(paste0(prefix, ".fam"), header = FALSE, colClasses = list(character = 2))
fam_ids <- as.character(fam$V2)
bm <- BEDMatrix(prefix, simple_names = TRUE)

read_aligned <- function(path) {
  tab <- as.data.frame(fread(path, header = TRUE, colClasses = list(character = "Taxa")))
  idx <- match(fam_ids, tab$Taxa)
  if (anyNA(fam_ids) || anyDuplicated(fam_ids) || anyDuplicated(tab$Taxa) || anyNA(idx)) {
    stop("Missing or duplicated IDs when aligning ", path)
  }
  tab[idx, , drop = FALSE]
}
myY <- read_aligned(phe_path)[, c("Taxa", tr), drop = FALSE]
myCV <- read_aligned(q_path)
if (ncol(myCV) < 2L || any(!is.finite(as.matrix(myCV[, -1, drop = FALSE])))) {
  stop("BLINK requires finite PC covariates")
}

chr_map <- fread(cmap_path, header = FALSE)
chr_to_num <- setNames(as.character(chr_map$V2), as.character(chr_map$V1))
chrom_num <- ifelse(as.character(bim$V1) %in% names(chr_to_num), chr_to_num[as.character(bim$V1)], sub("^[Cc]hr", "", as.character(bim$V1)))
myGM <- data.frame(SNP = bim$V2, Chromosome = as.integer(chrom_num), Position = bim$V4, stringsAsFactors = FALSE)

gmat <- as.matrix(bm[]); storage.mode(gmat) <- "double"
col_means <- colMeans(gmat, na.rm = TRUE)
col_means[!is.finite(col_means)] <- 0
na_idx <- which(is.na(gmat), arr.ind = TRUE)
if (nrow(na_idx) > 0L) gmat[na_idx] <- col_means[na_idx[, 2]]
myGD <- data.frame(Taxa = fam_ids, gmat, check.names = FALSE, stringsAsFactors = FALSE)
colnames(myGD)[-1] <- bim$V2
rm(gmat); gc()

# Kansas is the whole-genome result before the optional regional NYC reruns.
# GAPIT can omit its Kansas CSV when nothing crosses its threshold. Read the
# primary fit directly for both cases, preserving the normal BLINK iterations.
fit <- GAPIT(
  Y = myY, GD = myGD, GM = myGM, CV = myCV,
  model = "Blink", PCA.total = 0,
  file.output = FALSE, Multi_iter = FALSE, Random.model = FALSE,
  Geno.View.output = FALSE, PCA.View.output = FALSE, Phenotype.View = FALSE
)
tab <- fit$GWAS
if (!is.data.frame(tab) || !all(c("SNP", "P.value", "effect") %in% names(tab)) ||
    nrow(tab) != nrow(myGM) || !setequal(tab$SNP, myGM$SNP)) {
  stop("Incomplete GAPIT primary BLINK table")
}
write.csv(tab, paste0("BLINK.Kansas.", tr, ".csv"), row.names = FALSE)
cat("BLINK Kansas primary scan:", nrow(tab), "markers. Check blink_audit.json.\n")
