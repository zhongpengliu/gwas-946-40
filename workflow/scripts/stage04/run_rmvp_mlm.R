#!/usr/bin/env Rscript
# One trait per Slurm job. Reuse the panel and precomputed VanRaden K without re-importing the VCF.
suppressPackageStartupMessages(library(rMVP))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Usage: run_rmvp_mlm.R <shared_dir> <trait> <seed> <threads> <csv>")
shared <- normalizePath(args[1], mustWork = TRUE)
tr <- args[2]
seed <- as.integer(args[3])
ncpus <- as.integer(args[4])
out <- args[5]
if (is.na(ncpus) || ncpus < 1L || file.exists(out)) stop("Invalid CPU count or existing result")
set.seed(seed)
inputs <- readRDS(file.path(shared, "mlm_inputs.rds"))
if (!tr %in% names(inputs$traits)) stop("Unknown trait: ", tr)
genotype <- attach.big.matrix("mvp.geno.desc", backingpath = shared)
map <- read.table(file.path(shared, "mvp.geno.map"), header = TRUE, stringsAsFactors = FALSE)
phe <- inputs$traits[, c(1, match(tr, names(inputs$traits))), drop = FALSE]
if (!identical(as.character(phe[[1]]), trimws(readLines(file.path(shared, "mvp.geno.ind"))))) {
  stop("rMVP sample order differs from Stage 02")
}
run_dir <- file.path(shared, paste0("scan-", tr))
if (!dir.create(run_dir)) stop("Scan directory exists: ", run_dir)
setwd(run_dir)
cat(sprintf("[Stage04 rMVP-MLM] %s, seed=%d, CPUs=%d\n", tr, seed, ncpus))
MVP(phe = phe, geno = genotype, map = map, K = inputs$K, CV.MLM = inputs$CV, nPC.MLM = 0,
    priority = "speed", ncpus = ncpus, vc.method = "BRENT",
    threshold = 0.05, method = c("MLM"), file.output = "pmap", outpath = run_dir)
current <- file.path(run_dir, paste0(tr, ".MLM.csv"))
if (!file.exists(current) || file.size(current) <= 0L || !file.rename(current, out)) {
  stop("Missing or unusable fresh rMVP result for ", tr)
}
cat("RMVP_MLM_DONE", tr, "\n")
