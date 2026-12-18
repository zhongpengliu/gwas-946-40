# BLUPmrMLM 5.1.1 single-trait design, without external kinship or covariates.
# Input columns follow the SNP map. Keep that correspondence even for 0 or 1 hit.

# Only observed genotypes can establish variation. Imputation comes later.
variable_markers <- function(g) {
  classes <- colSums(g == -1, na.rm=TRUE) > 0
  classes <- classes + (colSums(g == 0, na.rm=TRUE) > 0)
  classes <- classes + (colSums(g == 1, na.rm=TRUE) > 0)
  classes >= 2
}

variance_fit <- function(gradient, eps) {
  if (!is.numeric(gradient) || length(gradient) != 1L || !is.finite(gradient) || gradient < 0 ||
      !is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0) return("UNVERIFIED")
  if (gradient < eps) "CONVERGED" else "NOT_CONVERGED"
}

marker_tests <- function(beta, variance, variable) {
  if (length(beta) != length(variable) || length(variance) != length(variable)) {
    stop("BLUP marker statistic count differs from BIM")
  }
  status <- rep("OK", length(variable))
  status[!is.finite(beta)] <- "INVALID_EFFECT"
  status[!is.finite(variance) | variance <= 0] <- "INVALID_VARIANCE"
  status[!variable] <- "MONOMORPHIC"
  valid <- which(status == "OK")
  if (!length(valid)) stop("No estimable BLUP markers")
  wald <- beta[valid]^2 / variance[valid]
  if (any(!is.finite(wald))) stop("Nonfinite BLUP Wald statistic")
  p <- rep(NA_real_, length(variable))
  p[valid] <- pchisq(wald, df=1, lower.tail=FALSE)
  data.frame(P=p, Status=status)
}

# Retain independent markers in ascending P order, filling the original minimum
# from weaker markers only if the initial screen left too few.
screen_markers <- function(p, chr, bp, radius_kb) {
  minimum <- if (length(p) <= 50000) 50L else if (length(p) <= 200000) 100L else 200L
  minimum <- min(minimum, length(p) %/% 2L)
  available <- rep(TRUE, length(p))
  selected <- integer()
  for (i in order(p, na.last=NA)) {
    if (p[i] > 0.01 && length(selected) >= minimum) break
    if (!available[i]) next
    selected <- c(selected, i)
    distance <- abs(bp - bp[i])
    available[chr == chr[i] & distance > 0 & distance <= 1000 * radius_kb] <- FALSE
  }
  sort(selected)
}

select_chr <- function(idx, g, y) {
  set.seed(66)  # mrMLM uses this seed independently for each chromosome.
  if (length(idx) <= 2L) return(idx)
  fit <- abess::abess(g[, idx, drop=FALSE], y, nfolds=20)
  b <- coef(fit, support.size=fit$best.size, sparse=FALSE)[-1, 1]
  if (length(b) != length(idx) || any(!is.finite(b))) stop("Invalid abess selection")
  idx[b != 0]
}

select_by_chr <- function(g, chr, y, pool=NULL) {
  groups <- lapply(unique(chr), function(chrom) which(chr == chrom))
  if (is.null(pool) || length(groups) < 2L) {
    parts <- lapply(groups, select_chr, g=g, y=y)
  } else {
    parts <- parallel::parLapply(pool, groups, select_chr, g=g, y=y)
  }
  as.integer(unlist(parts, use.names=FALSE))
}

eb_effects <- function(y, g) {
  large <- nrow(g) >= 1500L
  fit <- mrMLM::ebayes_EM(x=matrix(1, nrow(g), 1), z=g, y=y,
                          iter_max=if (large) 500L else 5000L,
                          err_max=if (large) 1e-8 else 1e-10)
  as.numeric(fit$u)
}

# Gaussian likelihood ratio with residual variance estimated for each model.
# RSS form avoids underflow when multiplying very small likelihoods.
residual_ss <- function(x, y) {
  gram <- crossprod(x)
  if (abs(min(eigen(gram, symmetric=TRUE, only.values=TRUE)$values)) < 1e-6) {
    diag(gram) <- diag(gram) + 0.01
  }
  b <- solve(gram) %*% crossprod(x, y)
  ss <- sum((y - x %*% b)^2)
  if (!is.finite(ss) || ss <= 0) stop("Nonpositive or invalid BLUP residual variance")
  ss
}

dropped_ss <- function(j, design, y) {
  residual_ss(design[, -(j+1), drop=FALSE], y)
}

blup_hits <- function(y, g, min_lod, fit=eb_effects, pool=NULL) {
  # The second fit tests only the remaining markers after removing first-pass effects.
  hits <- data.frame(index=integer(), effect=numeric(), lod=numeric())
  remaining <- seq_len(ncol(g))
  for (pass in 1:2) {
    if (!length(remaining)) break
    effects <- fit(y, g[, remaining, drop=FALSE])
    if (length(effects) != length(remaining) || any(!is.finite(effects))) {
      stop("Missing or invalid BLUP effects")
    }
    active <- which(abs(effects) > 1e-5)
    if (!length(active)) break
    x <- cbind(1, g[, remaining[active], drop=FALSE])
    full <- residual_ss(x, y)
    if (is.null(pool) || length(active) < 2L) {
      reduced <- vapply(seq_along(active), dropped_ss, numeric(1), design=x, y=y)
    } else {
      reduced <- unlist(parallel::parLapply(pool, seq_along(active), dropped_ss, design=x, y=y))
    }
    lod <- nrow(g)/2 * log10(reduced/full)
    chosen <- which(lod >= min_lod)
    if (!length(chosen)) break
    idx <- active[chosen]
    add <- data.frame(index=remaining[idx], effect=effects[idx], lod=lod[chosen])
    hits <- rbind(hits, add)
    if (pass == 1) {
      y <- y - g[, add$index, drop=FALSE] %*% add$effect
      remaining <- remaining[-idx]
    }
  }
  hits[order(hits$index), , drop=FALSE]
}
