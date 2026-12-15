#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(lme4)
  library(emmeans)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4 || length(args) > 5) {
  stop("Usage: build_phenotypes.R <traits_table> <rep_table> <clean.fam> <out_dir> [shift_tol=1e-6]")
}
traits_file <- args[1]
rep_file    <- args[2]
fam_file    <- args[3]
out_dir     <- args[4]
shift_tol   <- if (length(args) == 5) as.numeric(args[5]) else 1e-6

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "traits_by_name"), recursive = TRUE, showWarnings = FALSE)

fam <- fread(fam_file, header = FALSE)
clean_taxa <- as.character(fam$V2)

raw <- as.data.frame(fread(traits_file, header = TRUE))
colnames(raw)[1] <- "Taxa"
raw$Taxa <- as.character(raw$Taxa)
raw_clean <- raw[match(clean_taxa, raw$Taxa), ]
raw_clean$Taxa <- clean_taxa

# Audit constant-shift year pairs (e.g. y2 = y1 + 3.000) before fitting BLUP/H2
audit_locs <- list()
collapsed_locs <- character(0)
for (loc in c("1455", "1811")) {
  c1 <- paste0("HD_", loc, "_y1")
  c2 <- paste0("HD_", loc, "_y2")
  if (all(c(c1, c2) %in% colnames(raw_clean))) {
    v1 <- as.numeric(raw_clean[[c1]])
    v2 <- as.numeric(raw_clean[[c2]])
    ok <- !is.na(v1) & !is.na(v2)
    diff_v <- v2[ok] - v1[ok]
    m_d <- if (length(diff_v) > 0) mean(diff_v) else NA_real_
    sd_d <- if (length(diff_v) > 1) sd(diff_v) else NA_real_
    is_shift <- is.finite(sd_d) && sd_d < shift_tol
    if (is_shift) collapsed_locs <- c(collapsed_locs, loc)
    audit_locs[[loc]] <- list(n_pair = sum(ok), mean_diff_y2_minus_y1 = m_d, sd_diff = sd_d, constant_shift_detected = is_shift)
  }
}

rep_dat <- as.data.frame(fread(rep_file, header = TRUE))
rep_dat <- rep_dat[rep_dat$Line %in% clean_taxa, ]
rep_dat$Line <- factor(rep_dat$Line, levels = clean_taxa)
rep_dat$Year <- as.factor(rep_dat$Year)
rep_dat$Loc  <- as.factor(rep_dat$Loc)
rep_dat$Phe  <- as.numeric(rep_dat$Phe)

# Collapse shifted Year=2 rows so effective sample size & H2 are not artificially inflated
if (length(collapsed_locs) > 0) {
  warn_lines <- c(
    "WARNING: Constant-shift duplicate year measurements detected:",
    sprintf("  Locations collapsed to single observation per line: %s", paste(collapsed_locs, collapse = ", ")),
    "  Fitting cross-elevation BLUP/BLUE after dropping shifted duplicate year rows to prevent variance collapse."
  )
  writeLines(warn_lines, con = file.path(out_dir, "PHENOTYPE_SHIFT_WARNING.txt"))
  rep_fit <- rep_dat[!(as.character(rep_dat$Loc) %in% collapsed_locs & as.character(rep_dat$Year) != "1"), , drop = FALSE]
  rep_fit$Year <- droplevels(rep_fit$Year)
} else {
  writeLines("No constant-shift year duplicates detected.", con = file.path(out_dir, "PHENOTYPE_SHIFT_WARNING.txt"))
  rep_fit <- rep_dat
}

n_year <- nlevels(rep_fit$Year)
n_loc  <- nlevels(rep_fit$Loc)
n_rep  <- if ("Rep" %in% colnames(rep_fit)) nlevels(as.factor(rep_fit$Rep)) else 1L

ctrl <- lmerControl(check.nobs.vs.rankZ = "ignore", check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")
if (n_year > 1) {
  rand_terms <- "(1|Loc) + (1|Year) + (1|Loc:Year) + (1|Line:Loc)"
  form_blup <- as.formula(paste0("Phe ~ (1|Line) + ", rand_terms))
  form_blue <- Phe ~ Line + (1|Loc) + (1|Year)
} else {
  # Single effective measurement per elevation -> variance partition Line + Loc + residual (G*E / error)
  form_blup <- Phe ~ (1|Line) + (1|Loc)
  form_blue <- Phe ~ Line + (1|Loc)
}

m_blup <- lmer(form_blup, data = rep_fit, control = ctrl)
grand_mean <- unname(fixef(m_blup)[["(Intercept)"]])
re_line <- ranef(m_blup)$Line
blup_df <- data.frame(Taxa = rownames(re_line), HD_BLUP = round(grand_mean + re_line[, 1], 4), stringsAsFactors = FALSE)

vc <- as.data.frame(VarCorr(m_blup))
Vg  <- vc$vcov[vc$grp == "Line"]
Ve  <- vc$vcov[vc$grp == "Residual"]
Vge <- ifelse(any(vc$grp == "Line:Loc"), vc$vcov[vc$grp == "Line:Loc"], 0)
H2  <- Vg / (Vg + Vge / max(n_loc, 1) + Ve / max(n_loc * n_year * n_rep, 1))

herit_file <- file.path(out_dir, "traits_rep.varcor_Heritability.txt")
write.table(vc, file = paste0(herit_file, ".tmp"), quote = FALSE, sep = "\t", row.names = FALSE)
cat(sprintf("\nLine=%d Effective_Years=%d Loc=%d Collapsed_Shift_Locs=%s\nHeritability = %.6f\n",
            nrow(blup_df), n_year, n_loc, ifelse(length(collapsed_locs)>0, paste(collapsed_locs, collapse=","), "None"), H2),
    file = paste0(herit_file, ".tmp"), append = TRUE)
file.rename(paste0(herit_file, ".tmp"), herit_file)

m_blue <- lmer(form_blue, data = rep_fit, control = ctrl)
emm <- as.data.frame(emmeans(m_blue, "Line", lmer.df = "asymptotic"))
blue_df <- data.frame(Taxa = as.character(emm$Line), HD_BLUE = round(emm$emmean, 4), stringsAsFactors = FALSE)

row_mean_na <- function(a, b) {
  res <- rowMeans(cbind(a, b), na.rm = TRUE)
  res[is.na(a) & is.na(b)] <- NA_real_
  round(res, 4)
}

all_traits <- data.frame(
  Taxa       = raw_clean$Taxa,
  HD_1455_y1 = as.numeric(raw_clean$HD_1455_y1),
  HD_1811_y1 = as.numeric(raw_clean$HD_1811_y1),
  HD_1455_y2 = as.numeric(raw_clean$HD_1455_y2),
  HD_1811_y2 = as.numeric(raw_clean$HD_1811_y2),
  stringsAsFactors = FALSE
)
all_traits$HD_BLUP     <- blup_df$HD_BLUP[match(all_traits$Taxa, blup_df$Taxa)]
all_traits$HD_BLUE     <- blue_df$HD_BLUE[match(all_traits$Taxa, blue_df$Taxa)]
all_traits$HD_1455     <- if ("1455" %in% collapsed_locs) round(all_traits$HD_1455_y1, 4) else row_mean_na(all_traits$HD_1455_y1, all_traits$HD_1455_y2)
all_traits$HD_1811     <- if ("1811" %in% collapsed_locs) round(all_traits$HD_1811_y1, 4) else row_mean_na(all_traits$HD_1811_y1, all_traits$HD_1811_y2)
all_traits$HD_diff_alt <- round(all_traits$HD_1811 - all_traits$HD_1455, 4)

tmp_mat <- file.path(out_dir, "traits.clean.tsv.tmp")
write.table(all_traits, file = tmp_mat, quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
file.rename(tmp_mat, file.path(out_dir, "traits.clean.tsv"))

stats_rows <- list()
for (tr in colnames(all_traits)[-1]) {
  vec <- all_traits[[tr]]
  sub_df <- data.frame(Taxa = all_traits$Taxa, Val = vec)
  tf <- file.path(out_dir, "traits_by_name", paste0("trait.", tr, ".txt"))
  write.table(sub_df, file = paste0(tf, ".tmp"), quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE, na = "NA")
  file.rename(paste0(tf, ".tmp"), tf)

  valid <- vec[!is.na(vec)]
  m <- mean(valid); s <- sd(valid)
  sw_p <- if (length(valid) >= 3 && length(valid) <= 5000 && sd(valid) > 0) shapiro.test(valid)$p.value else NA_real_
  stats_rows[[tr]] <- data.frame(phenotype = tr, n_non_missing = length(valid), n_missing = sum(is.na(vec)),
                                 mean = round(m, 4), sd = round(s, 4), min = round(min(valid), 4), max = round(max(valid), 4),
                                 shapiro_pvalue = signif(sw_p, 4), stringsAsFactors = FALSE)
}
write.table(do.call(rbind, stats_rows), file = file.path(out_dir, "traits_check.stats-pvalue.txt"),
            quote = FALSE, sep = "\t", row.names = FALSE)

# Write JSON audit manually without extra R packages
loc_json <- paste(sapply(names(audit_locs), function(loc) {
  x <- audit_locs[[loc]]
  sprintf('"%s": {"n_pair": %d, "mean_diff": %.6f, "sd_diff": %.6f, "constant_shift": %s}',
          loc, x$n_pair, x$mean_diff_y2_minus_y1, x$sd_diff, tolower(as.character(x$constant_shift_detected)))
}), collapse = ", ")
audit_json <- sprintf('{\n  "n_samples": %d,\n  "heritability_H2": %.6f,\n  "effective_years": %d,\n  "collapsed_shift_locs": [%s],\n  "year_shift_checks": {%s}\n}\n',
                      nrow(all_traits), H2, n_year,
                      ifelse(length(collapsed_locs) > 0, paste(sprintf('"%s"', collapsed_locs), collapse = ", "), ""),
                      loc_json)
tmp_aj <- file.path(out_dir, "phenotype_audit.json.tmp")
writeLines(audit_json, con = tmp_aj)
file.rename(tmp_aj, file.path(out_dir, "phenotype_audit.json"))
