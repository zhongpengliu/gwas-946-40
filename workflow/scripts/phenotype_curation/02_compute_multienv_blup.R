suppressPackageStartupMessages(library(lme4))

base <- file.path(Sys.getenv("PHENOTYPE_CURATION_DIR",
                              "/public/home/liuzhongpeng/population_snp/Phenotype_curation"), "output")
# Screening defaults for this panel, not inferential significance thresholds.
min_pair_n <- as.numeric(Sys.getenv("BLUP_MIN_PAIR_N", "30"))
min_repeat_fraction <- as.numeric(Sys.getenv("BLUP_MIN_REPEAT_FRACTION", "0.5"))
stopifnot(is.finite(min_pair_n), min_pair_n >= 3, min_pair_n == floor(min_pair_n),
          is.finite(min_repeat_fraction), min_repeat_fraction > 0, min_repeat_fraction <= 1)
mb <- file.path(base, "multienv_blup")
gr <- file.path(base, "gwas_ready")
dir.create(file.path(gr, "by_trait_raw"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(gr, "by_trait_rankINT"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(mb, "by_trait"), showWarnings = FALSE, recursive = TRUE)

dat <- read.delim(file.path(base, "single_env", "phenotypes_946_all255_clean.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(Taxa = "character"))
rules <- read.csv(file.path(mb, "trait_family_rules.csv"), stringsAsFactors = FALSE)
meta <- read.delim(file.path(base, "sample_metadata_946.tsv"), check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(Taxa = "character"))
taxa <- dat$Taxa
subpop <- meta[["亚种"]][match(taxa, meta$Taxa)]
stopifnot(length(taxa) > 0, !anyNA(taxa), all(nzchar(taxa)), !anyDuplicated(taxa),
          !anyDuplicated(meta$Taxa), all(taxa %in% meta$Taxa), !anyDuplicated(colnames(dat)),
          !anyDuplicated(rules$output_col))

# A connected set of informative environment pairs can be unbalanced.
# Count every shared sample, and use only adequately supported correlations.
assess_overlap <- function(m, family) {
  n <- ncol(m)
  observed <- rowSums(is.finite(m))
  n_repeated <- sum(observed >= 2)
  fraction <- n_repeated / max(sum(observed > 0), 1)
  shared <- crossprod(1 * is.finite(m))
  cm <- if (n > 1) suppressWarnings(cor(m, use = "pairwise.complete.obs")) else matrix(NA_real_, n, n)
  edges <- shared >= min_pair_n & is.finite(cm)
  diag(edges) <- FALSE
  connected <- seq_len(n) == 1
  repeat {
    more <- connected | (rowSums(edges[, connected, drop = FALSE]) > 0)
    if (all(more == connected)) break
    connected <- more
  }
  pair <- which(upper.tri(shared), arr.ind = TRUE)
  details <- if (nrow(pair)) data.frame(
    family_id = family, env_a = colnames(m)[pair[,1]], env_b = colnames(m)[pair[,2]],
    n_joint = shared[pair], correlation = cm[pair], eligible = edges[pair])
  list(ok = n >= 2 && all(connected) && fraction >= min_repeat_fraction,
       n_repeated = n_repeated, fraction = fraction, details = details,
       correlations = cm[upper.tri(cm) & edges])
}

calc_skew <- function(x) {
  x <- x[!is.na(x)]; n <- length(x)
  if (n < 3 || sd(x) == 0) return(NA_real_)
  m <- mean(x); s <- sd(x)
  (n / ((n - 1) * (n - 2))) * sum(((x - m) / s)^3)
}
calc_kurt <- function(x) {
  x <- x[!is.na(x)]; n <- length(x)
  if (n < 4 || sd(x) == 0) return(NA_real_)
  m <- mean(x); s <- sd(x)
  (n * (n + 1) / ((n - 1) * (n - 2) * (n - 3))) * sum(((x - m) / s)^4) - 3 * (n - 1)^2 / ((n - 2) * (n - 3))
}
calc_r2_subpop <- function(x, grp) {
  ok <- !is.na(x) & !is.na(grp)
  x <- x[ok]; grp <- grp[ok]
  if (length(x) < 3 || length(unique(grp)) < 2 || sd(x) == 0) return(NA_real_)
  gm <- ave(x, grp, FUN = mean)
  sum((gm - mean(x))^2) / sum((x - mean(x))^2)
}
norm_advice <- function(x, sk, ku) {
  nu <- length(unique(x[!is.na(x)]))
  if (nu <= 10) "Discrete_or_Ordinal"
  else if (!is.na(sk) && !is.na(ku) && (abs(sk) > 0.7 || abs(ku) > 1.5)) "Skewed_or_HeavyTail_CheckRankINT"
  else "NearNormal_RawOK"
}
rank_int <- function(x) {
  res <- rep(NA_real_, length(x))
  ok <- !is.na(x); n <- sum(ok)
  if (n >= 3) {
    r <- rank(x[ok], ties.method = "average")
    res[ok] <- round(qnorm((r - 0.375) / (n + 0.25)), 5)
  }
  res
}

blup_mat <- data.frame(Taxa = taxa, stringsAsFactors = FALSE)
res <- list()
pairs <- list()

for (i in seq_len(nrow(rules))) {
  r <- rules[i, ]
  cols <- strsplit(r$included_traits, ";")[[1]]
  if (!length(cols) || anyNA(cols) || any(!nzchar(cols))) {
    stop("No input columns for ", r$family_id)
  }
  stopifnot(!anyDuplicated(cols), all(cols %in% colnames(dat)))
  m <- as.matrix(dat[, cols, drop = FALSE])
  storage.mode(m) <- "double"
  if (r$scale_mode == "zscore") {
    for (j in seq_len(ncol(m))) m[, j] <- (m[, j] - mean(m[, j], na.rm = TRUE)) / sd(m[, j], na.rm = TRUE)
  }
  m[!is.finite(m)] <- NA_real_
  overlap <- assess_overlap(m, r$family_id)
  pairs[i] <- list(overlap$details)
  off <- overlap$correlations
  long <- data.frame(Taxa = rep(taxa, times = ncol(m)),
                     Env = rep(cols, each = length(taxa)),
                     Val = as.vector(m), stringsAsFactors = FALSE)
  long <- long[!is.na(long$Val), ]
  long$Taxa <- factor(long$Taxa)
  long$Env <- factor(long$Env)
  fit <- tryCatch(lmer(Val ~ (1 | Taxa) + (1 | Env), data = long, REML = TRUE),
                  error = function(e) e)
  converged <- FALSE
  fit_note <- ""
  blup <- rep(NA_real_, length(taxa))
  Vg <- Venv <- Ve <- H2 <- NA_real_
  sing <- NA
  rr <- NA_real_
  n_i <- table(long$Taxa)
  n_harm <- if (length(n_i)) 1 / mean(1 / as.numeric(n_i)) else NA_real_
  if (inherits(fit, "error")) {
    fit_note <- conditionMessage(fit)
  } else {
    opt <- fit@optinfo$conv
    fit_note <- paste(opt$lme4$messages, collapse = " | ")
    # An optimizer can converge on a singular boundary. Track that separately.
    converged <- isTRUE(opt$opt == 0) && (is.null(opt$lme4$code) || isTRUE(opt$lme4$code == 0)) &&
                 all(startsWith(as.character(opt$lme4$messages), "boundary (singular)"))
    gm <- unname(fixef(fit)[["(Intercept)"]])
    re <- ranef(fit)$Taxa
    blup[match(rownames(re), taxa)] <- gm + re[, 1]
    vc <- as.data.frame(VarCorr(fit))
    Vg <- vc$vcov[vc$grp == "Taxa"]
    Venv <- vc$vcov[vc$grp == "Env"]
    Ve <- vc$vcov[vc$grp == "Residual"]
    # Approximate line-mean H² under one record per accession and environment.
    # Residual variance includes unmodelled genotype × environment variation.
    H2 <- Vg / (Vg + Ve / n_harm)
    sing <- isSingular(fit)
    rmean <- rowMeans(m, na.rm = TRUE)
    ok <- !is.na(blup) & is.finite(rmean)
    rr <- suppressWarnings(cor(blup[ok], rmean[ok]))
  }
  n_obs <- length(n_i)
  dup <- identical(toupper(as.character(r$near_duplicate_warning)), "TRUE")
  mpr <- if (length(off) > 0) mean(off, na.rm = TRUE) else NA_real_
  lvl <- if (dup) {
    "NearDup_SingleRep"
  } else if (!overlap$ok) {
    "Review_Overlap"
  } else if (isTRUE(sing) || !converged || !is.finite(H2)) {
    "Review_Fit"
  } else if (n_obs >= 600 && H2 >= 0.50 && is.finite(mpr) && mpr >= 0.15) {
    "Core_HighStability"
  } else if (n_obs >= 450 && H2 >= 0.30) {
    "Secondary_ModerateStability"
  } else "LowStability_or_GE"
  sk <- calc_skew(blup); ku <- calc_kurt(blup)
  blup_mat[[r$output_col]] <- blup
  write.table(data.frame(Taxa = taxa, Val = blup), file = file.path(mb, "by_trait", paste0("trait.", r$output_col, ".txt")),
              quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE, na = "NA")
  res[[i]] <- data.frame(family_id = r$family_id, output_col = r$output_col, n_envs = ncol(m),
                         n_taxa_obs = n_obs, n_taxa_repeated = overlap$n_repeated,
                         repeat_fraction = overlap$fraction, overlap_ok = overlap$ok,
                         min_pair_n = min_pair_n, min_repeat_fraction = min_repeat_fraction,
                         fit_converged = converged, fit_note = fit_note,
                         missing_rate = round(1 - n_obs / length(taxa), 4),
                         mean_envs_per_taxa = round(mean(as.numeric(n_i)), 3),
                         harmonic_mean_envs = round(n_harm, 3),
                         Vg = signif(Vg, 5), Venv = signif(Venv, 5), Ve = signif(Ve, 5), H2 = H2,
                         singular_fit = sing, mean_pairwise_r = round(mpr, 3),
                         min_pairwise_r = round(if (length(off) > 0) min(off, na.rm = TRUE) else NA_real_, 3),
                         max_pairwise_r = round(if (length(off) > 0) max(off, na.rm = TRUE) else NA_real_, 3),
                         blup_vs_env_mean_r = round(rr, 3), near_duplicate_warning = dup,
                         recommend_level = lvl,
                         skew = round(sk, 3), kurt = round(ku, 3),
                         R2_subpop = round(calc_r2_subpop(blup, subpop), 4),
                         normality_advice = norm_advice(blup, sk, ku), stringsAsFactors = FALSE)
  cat(sprintf("[%d/%d] %s n_env=%d n_obs=%d H2=%.3f level=%s\n", i, nrow(rules), r$family_id, ncol(m), n_obs, H2, lvl))
}

herit <- do.call(rbind, res)
write.csv(do.call(rbind, pairs), file.path(mb, "trait_environment_overlap.csv"),
          row.names = FALSE, na = "NA")
write.csv(herit, file.path(mb, "trait_family_heritability.csv"), row.names = FALSE, na = "NA")
write.table(blup_mat, file.path(mb, "phenotypes_946_multienv_BLUP_all38.tsv"), quote = FALSE, sep = "\t",
            row.names = FALSE, na = "NA")
core_cols <- herit$output_col[herit$recommend_level == "Core_HighStability"]
write.table(blup_mat[, c("Taxa", core_cols), drop = FALSE], file.path(mb, "phenotypes_946_multienv_BLUP_core.tsv"),
            quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
cat("core BLUP cols:", length(core_cols), "\n")

# ---- purified master (22 core BLUP + clean single-env) ----
summ <- read.csv(file.path(base, "trait_summary_255_clean.csv"), stringsAsFactors = FALSE)
covered_traits <- unlist(strsplit(rules$included_traits, ";"))
covered <- unique(sub("_.*$", "", covered_traits))
cand <- summ[!(summ$prefix %in% covered) & summ$missing_rate_clean <= 0.25 &
               summ$n_uniq >= 20 & !is.na(summ$R2_subpop) & summ$R2_subpop <= 0.15, ]
single_auto <- cand$trait
reps <- c("P6_2018_Beijing", "C5_2018_Beijing", "T1_2018_Beijing", "K85_2018_Beijing", "NLfyl_22LiaoNing")
# Prespecified representatives of flagged duplicate families require only the
# missingness screen. Record this exception separately from automatic selection.
reps <- intersect(reps, summ$trait[!is.na(summ$missing_rate_clean) & summ$missing_rate_clean <= 0.25])
single <- unique(c(single_auto, reps))
cat("single-env selected:", length(single), "\n")
print(single)
cat("auto candidates (non-covered):", length(single_auto), "\n")
if (length(single) != 18) cat("WARNING_SINGLE_COUNT_NOT_18\n")

master <- cbind(blup_mat[, c("Taxa", core_cols), drop = FALSE], dat[, single, drop = FALSE])
stopifnot(!any(duplicated(colnames(master))))
write.table(master, file.path(gr, "phenotypes_946_master_recommended.tsv"), quote = FALSE,
            sep = "\t", row.names = FALSE, na = "NA")
master_int <- master
for (cn in colnames(master)[-1]) master_int[[cn]] <- rank_int(master[[cn]])
write.table(master_int, file.path(gr, "phenotypes_946_master_recommended_rankINT.tsv"), quote = FALSE,
            sep = "\t", row.names = FALSE, na = "NA")

qc <- list()
for (cn in colnames(master)[-1]) {
  write.table(data.frame(Taxa = taxa, Val = master[[cn]]), file.path(gr, "by_trait_raw", paste0("trait.", cn, ".txt")),
              quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE, na = "NA")
  write.table(data.frame(Taxa = taxa, Val = master_int[[cn]]), file.path(gr, "by_trait_rankINT", paste0("trait.", cn, ".txt")),
              quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE, na = "NA")
  x <- master[[cn]]
  is_b <- cn %in% herit$output_col
  hrow <- if (is_b) herit[herit$output_col == cn, ] else NULL
  sk <- calc_skew(x); ku <- calc_kurt(x)
  qc[[cn]] <- data.frame(trait = cn, source_type = if (is_b) "multienv_BLUP" else "single_env",
                         selection = if (is_b) "Core_HighStability" else if (cn %in% reps) "Representative" else "Automatic",
                         n_envs = if (is_b) hrow$n_envs else 1,
                         n_valid = sum(!is.na(x)), missing_rate = round(mean(is.na(x)), 4),
                         H2 = if (is_b) hrow$H2 else NA_real_,
                         R2_subpop = round(calc_r2_subpop(x, subpop), 4),
                         raw_skew = round(sk, 3), raw_kurt = round(ku, 3),
                         rankINT_skew = round(calc_skew(master_int[[cn]]), 3),
                         rankINT_kurt = round(calc_kurt(master_int[[cn]]), 3),
                         normality_advice = norm_advice(x, sk, ku), stringsAsFactors = FALSE)
}
qcdf <- do.call(rbind, qc)
write.csv(qcdf, file.path(gr, "master_recommended_qc_summary.csv"), row.names = FALSE, na = "NA")
cat("master cols:", ncol(master) - 1, "\n")
