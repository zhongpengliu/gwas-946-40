#!/usr/bin/env Rscript
# GAPIT 4.1.0 MLMM. Use the package function retaining Stage03 K and external PCs.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=10L) stop("Expected panel, phenotype, PCs, kinship, IDs, trait, output, seed, GAPIT library and reader")
source(args[10])
trait <- args[6]
set.seed(as.integer(args[8]))
g <- gapit_input(args[1],args[2],args[3],trait,args[9],args[7])
mlmm <- get("mlmm_cof", asNamespace("GAPIT"))
stopifnot(identical(names(formals(mlmm)), c("Y","X","cofs","K","nbchunks","maxsteps","thresh")))

# Both dimensions of K follow the ordered FID/IID file. Subset every input by the same mask.
ids <- fread(args[5],header=FALSE,colClasses="character")
K <- as.matrix(fread(args[4],header=FALSE))
stopifnot(identical(ids$V1,g$fam$V1), identical(ids$V2,g$fam$V2),
          all(dim(K)==nrow(ids)), all(is.finite(K)), isSymmetric(K,check.attributes=FALSE))
y <- g$Y[[trait]]
keep <- !is.na(y)
K <- K[keep,keep,drop=FALSE]
pc <- as.matrix(g$CV[keep,-1,drop=FALSE])
X <- g$X[keep,,drop=FALSE]
rm(g)
gc()
eigenvalues <- eigen(K,symmetric=TRUE,only.values=TRUE)$values
if (min(eigenvalues) < -1e-8*max(1,max(eigenvalues))) stop("Invalid MLMM kinship")
cat("MLMM",trait,"N",sum(keep),"SNPs",ncol(X),"PCs",ncol(pc),"K=Stage03\n")
setwd(args[7])
fit <- mlmm(Y=y[keep], X=X, cofs=pc, K=K, nbchunks=2L, maxsteps=10L, thresh=NULL)

# fwd0 represents a valid empty model. The package uses the literal string "NA" for it.
steps <- fit$step_table
best <- steps[which.min(steps$extBIC),]
out <- fit$opt_extBIC$out
selected <- if (best$ncof==0L) character() else fit$opt_extBIC$cof
stopifnot(nrow(out)==ncol(X), !anyDuplicated(out$SNP), setequal(colnames(X),out$SNP),
          length(selected)==best$ncof, all(selected %in% out$SNP), all(is.finite(steps$extBIC)),
          all(is.finite(out$pval)), all(out$pval>=0 & out$pval<=1), all(is.finite(out$effect)))
if (length(selected)) {
  design <- cbind(1,pc,X[,selected,drop=FALSE])
  stopifnot(qr(design)$rank==ncol(design))
}
# Preserve the package's first minimum even for almost tied forward and backward models.
steps$extBIC <- sprintf("%.17g",steps$extBIC)
fwrite(steps,"steps.tsv",sep="\t")
fwrite(data.frame(SNP=selected),"selected.tsv",sep="\t")
fwrite(out,"mlmm.tsv",sep="\t")
cat("extBIC",as.character(best$step_),"selected",length(selected),"max forward",max(steps$ncof),"\n")
