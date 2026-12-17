#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(BEDMatrix)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: prep_blup_num_geno.R <geno30k_prefix> <phe_csv> <out_geno_csv> [max_snps=50000]")
prefix <- args[[1]]; phe <- args[[2]]; out <- args[[3]]
max_snps <- if (length(args) >= 4) as.integer(args[[4]]) else 50000L

bim <- fread(paste0(prefix, ".bim"), header = FALSE)
fam <- fread(paste0(prefix, ".fam"), header = FALSE)
if (nrow(bim) > max_snps) stop("Too many SNPs for BLUPmrMLM: ", nrow(bim))
bm <- BEDMatrix(prefix, simple_names = TRUE)
phe_dt <- fread(phe, header = TRUE, colClasses = list(character = 1))
phe_ids <- as.character(phe_dt[[1]])
idx <- match(phe_ids, as.character(rownames(bm)))
if (!length(idx) || anyNA(idx) || anyDuplicated(phe_ids)) stop("Empty, missing or duplicated BLUP phenotype IDs")

allele1 <- as.character(bim$V5); allele1[is.na(allele1) | allele1 == ""] <- "A"
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
tmp_out <- paste0(out, ".tmp")
writeLines(paste(c("rs#", "chrom", "pos", "genotype for code 1", phe_ids), collapse = ","), tmp_out)
g <- t(as.matrix(bm[idx, , drop = FALSE]))
storage.mode(g) <- "double"; g[] <- g - 1
dt <- cbind(data.table(rs = bim$V2, chrom = bim$V1, pos = bim$V4, allele = allele1), as.data.table(g))
fwrite(dt, tmp_out, col.names = FALSE, sep = ",", append = TRUE, na = "NA")
file.rename(tmp_out, out)
