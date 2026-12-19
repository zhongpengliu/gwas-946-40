#!/usr/bin/env Rscript
# Stage05, single quantitative trait. Read the pruned panel and aligned table.
# Check the number of retained samples and the final hits in blupmrllm_audit.json.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 9:10) stop("Expected model.R panel traits.tsv trait raw_dir max_snps lod radius_kb seed [workers]")
workers <- if (length(args) == 10L) as.integer(args[10]) else 1L
if (is.na(workers) || workers < 1L) stop("Invalid worker count")
source(args[1])
prefix <- args[2]
trait <- args[4]
out <- args[5]
limit <- as.integer(args[6])
lod <- as.numeric(args[7])
radius <- as.numeric(args[8])
set.seed(as.integer(args[9]))
if (!is.finite(lod) || lod <= 0 || !is.finite(radius) || radius < 0) stop("Invalid LOD or radius")

# The original input was A1 count minus one, with missing genotypes coded 0.
bim <- data.table::fread(paste0(prefix, ".bim"), header=FALSE, colClasses=list(character=2))
if (!nrow(bim) || nrow(bim) > limit) stop("Invalid pruned marker count")
map <- data.frame(SNP=bim$V2, CHR=bim$V1, BP=bim$V4)
bed <- BEDMatrix::BEDMatrix(prefix, simple_names=TRUE)
phe <- data.table::fread(args[3], header=TRUE, select=c("Taxa", trait), colClasses=list(character="Taxa"))
if (!identical(rownames(bed), phe$Taxa) || !identical(colnames(bed), map$SNP)) {
  stop("BLUPmrMLM sample or marker order differs from the panel")
}
use <- !is.na(phe[[trait]])
y <- as.matrix(phe[[trait]][use])
g <- as.matrix(bed[use, , drop=FALSE]) - 1
variable <- variable_markers(g)
if (!any(variable)) stop("No variable BLUP markers among observed samples")
g[is.na(g)] <- 0
if (nrow(g) < 15 || any(!is.finite(y)) || var(y)[1] <= 0) stop("Invalid BLUP phenotype")
cat(trait, "samples:", nrow(g), "markers:", ncol(g), "mrMLM:", as.character(packageVersion("mrMLM")), "\n")

# Use the original mrMLM and gaston kernels for the full pruned scan.
big <- bigmemory::as.big.matrix(g, type="double")
kin <- mrMLM::Kbm(big@address)
kin <- kin / mean(diag(kin))
vc <- gaston::lmm.aireml(Y=y, X=matrix(1, nrow(g), 1), K=list(kin),
                         EMsteps=3L, verbose=FALSE, get.P=TRUE)
# A single EM notice is not a final fit verdict. Check gaston's own gradient tolerance.
eps <- formals(gaston::lmm.aireml)$eps
fit <- variance_fit(vc$norm_grad, eps)
cat("BLUP variance fit:", fit, "iterations:", vc$niter, "gradient:", vc$norm_grad, "eps:", eps, "\n")
scan <- mrMLM::LMM_bm(big@address, vc$P, as.matrix(vc$Py), vc$tau)
tests <- marker_tests(scan$snp_eff, scan$var_snp, variable)
tests$Variance_Fit <- fit
write.csv(data.frame(map, tests), file.path(out, "intermediate.csv"), row.names=FALSE)
print(table(tests$Status))

# Adaptive abess selection per chromosome, then empirical Bayes and LOD tests.
idx <- screen_markers(tests$P, map$CHR, map$BP, radius)
# Only the independent fits use workers. The two selection passes remain ordered.
workers <- min(workers, length(unique(map$CHR[idx])))
pool <- NULL
if (workers > 1L) {
  Sys.setenv(OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1)
  source(file.path(dirname(dirname(normalizePath(args[1]))), "local_workers.R"))
  pool <- local_workers(workers)
  parallel::clusterExport(pool, "residual_ss")
}
chosen <- idx[select_by_chr(g[, idx, drop=FALSE], map$CHR[idx], y, pool)]
hits <- blup_hits(y, g[, chosen, drop=FALSE], lod, pool=pool)
if (!is.null(pool)) parallel::stopCluster(pool)
stats <- map[chosen[hits$index], , drop=FALSE]
# Match the reported precision of mrMLM's final association table.
reported <- function(x) ifelse(abs(x) < 1e-4, signif(x, 5), round(x, 4))
stats$Effect <- reported(hits$effect)
stats$LOD <- reported(hits$lod)
write.csv(stats, file.path(out, "final_results.csv"), row.names=FALSE)
cat("BLUPMRMLM_DONE screened:", length(idx), "selected:", length(chosen), "hits:", nrow(stats), "\n")
