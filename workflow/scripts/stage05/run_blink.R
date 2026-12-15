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
fam <- fread(paste0(prefix, ".fam"), header = FALSE)
fam_ids <- as.character(fam$V2)
bm <- BEDMatrix(prefix, simple_names = TRUE)

myY <- as.data.frame(fread(phe_path, header = TRUE))[, c("Taxa", tr), drop = FALSE]
myY <- myY[match(fam_ids, as.character(myY$Taxa)), , drop = FALSE]
myY$Taxa <- fam_ids

myCV <- as.data.frame(fread(q_path, header = TRUE))
myCV <- myCV[match(fam_ids, as.character(myCV$Taxa)), , drop = FALSE]
myCV$Taxa <- fam_ids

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

# Enforce PCA.total = 0 when external CV is supplied (prevents double structure adjustment)
GAPIT(
  Y = myY, GD = myGD, GM = myGM, CV = myCV,
  model = "Blink", PCA.total = 0,
  file.output = TRUE, Random.model = FALSE,
  Geno.View.output = FALSE, PCA.View.output = FALSE, Phenotype.View = FALSE
)

all_csv <- list.files(path = ".", pattern = "\\.csv$", full.names = FALSE)
cand <- all_csv[grepl("GWAS_Results|GWAS\\.Results", all_csv, ignore.case = TRUE)]
cand <- cand[grepl("BLINK|Blink", cand, ignore.case = TRUE)]
cand <- cand[!grepl("Filter_GWAS|StdErr", cand, ignore.case = TRUE)]
hit <- cand[grepl(tr, cand, fixed = TRUE)]
if (length(hit)) cand <- hit
pref <- cand[grepl("\\(NYC\\)|NYC", cand)]
if (length(pref)) cand <- pref
if (!length(cand)) stop("No BLINK GWAS_Results CSV produced")

dt <- fread(cand[[1]])
pcol <- intersect(c("P.value", "P", "p.value", "pvalue"), names(dt))[1]
snpcol <- intersect(c("SNP", "rs", "Marker", "Name"), names(dt))[1]
chrcol <- intersect(c("Chromosome", "Chr", "CHR"), names(dt))[1]
poscol <- intersect(c("Position", "Pos", "BP", "POS"), names(dt))[1]
effcol <- intersect(c("effect", "Effect", "BETA"), names(dt))[1]
eff_vec <- if (!is.na(effcol)) as.character(dt[[effcol]]) else rep("NA", nrow(dt))

a1_map <- setNames(as.character(bim$V5), as.character(bim$V2))
a2_map <- setNames(as.character(bim$V6), as.character(bim$V2))
snps <- as.character(dt[[snpcol]])

out_dt <- data.table(
  SNP = snps, CHR = sub("^[Cc]hr", "", as.character(dt[[chrcol]])), BP = dt[[poscol]],
  A1 = ifelse(snps %in% names(a1_map), a1_map[snps], "NA"),
  A2 = ifelse(snps %in% names(a2_map), a2_map[snps], "NA"),
  BETA = eff_vec, SE = "NA", P = as.numeric(dt[[pcol]]), STAT = "NA", MODEL = "blink"
)
out_dt <- out_dt[is.finite(P) & P >= 0 & P <= 1]
out_dt[P < 1e-300, P := 1e-300]
fwrite(out_dt, "blink.manht.tsv", sep = "\t", quote = FALSE, na = "NA")
thr <- 0.05 / max(nrow(out_dt), 1L)
sig_dt <- out_dt[P < thr]
fwrite(sig_dt, "blink.sig.tsv", sep = "\t", quote = FALSE, na = "NA")
writeLines(sprintf('{"model": "blink", "n_snps_30k": %d, "bonf_30k": %.6e, "n_sig": %d, "pca_external_cv": true}',
                   nrow(out_dt), thr, nrow(sig_dt)), "blink_audit.json")
