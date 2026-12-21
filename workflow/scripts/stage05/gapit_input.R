# Shared BLINK/MLMM input. Align by IID, keeping the panel order and the original phenotype units.
align_rows <- function(tab, ids) {
  index <- match(ids, tab$Taxa)
  if (anyNA(ids) || anyDuplicated(ids) || anyNA(tab$Taxa) || anyDuplicated(tab$Taxa) || anyNA(index))
    stop("Missing or duplicate GAPIT sample IDs")
  tab[index,,drop=FALSE]
}

check_design <- function(y, pc) {
  keep <- !is.na(y)
  if (!is.numeric(y) || !all(is.finite(y[keep])) || ncol(pc)<1L || !all(is.finite(pc)) ||
      length(y)!=nrow(pc) || sum(keep)<=ncol(pc)+2L)
    stop("Invalid GAPIT phenotype or PC matrix")
  design <- cbind(1,pc[keep,,drop=FALSE])
  if (qr(cbind(design,y[keep]))$rank!=ncol(design)+1L)
    stop("Collinear covariates or phenotype with no residual variation")
}

gapit_input <- function(prefix, phe, cv, trait, library_dir) {
  .libPaths(c(library_dir,.libPaths()))
  suppressPackageStartupMessages({
    library(data.table)
    library(BEDMatrix)
    library(GAPIT, lib.loc=library_dir)
  })
  stopifnot(as.character(packageVersion("GAPIT"))=="4.1.0")
  fam <- fread(paste0(prefix,".fam"), header=FALSE, colClasses=list(character=1:2))
  bim <- fread(paste0(prefix,".bim"), header=FALSE, colClasses=list(character=2))
  ids <- fam$V2
  read_table <- function(path) {
    tab <- fread(path, header=TRUE, na.strings="NA", colClasses=list(character="Taxa"))
    align_rows(as.data.frame(tab),ids)
  }
  pheno <- read_table(phe)[,c("Taxa",trait),drop=FALSE]
  pcs <- read_table(cv)
  stopifnot(names(pcs)[1]=="Taxa", !anyDuplicated(names(pcs)))
  check_design(pheno[[trait]],as.matrix(pcs[,-1,drop=FALSE]))

  bed <- BEDMatrix(prefix,simple_names=TRUE)
  stopifnot(identical(rownames(bed),ids), identical(colnames(bed),bim$V2),
            !anyDuplicated(bim$V2), !anyNA(bim$V2), !any(bim$V2 %in% c("",".","NA","Taxa")))
  # Mean dosage imputation uses the full genotype panel for both methods.
  X <- bed[, , drop=FALSE]
  storage.mode(X) <- "double"
  mu <- colMeans(X,na.rm=TRUE)
  if (any(!is.finite(mu))) stop("HD marker has no called genotypes")
  miss <- which(is.na(X),arr.ind=TRUE)
  if (nrow(miss)) X[miss] <- mu[miss[,2]]
  list(fam=fam, bim=bim, Y=pheno, CV=pcs, X=X)
}
