#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# Only consume the matched matrix/log lists declared by this run's DAG.
read_admixture <- function(fam_file, q_files, log_files) {
  samples <- fread(fam_file, header = FALSE, colClasses = list(character = 2L))$V2
  if (!length(samples) || anyNA(samples) || anyDuplicated(samples)) stop("Invalid FAM sample IDs")
  ks <- as.integer(sub(".*\\.([0-9]+)\\.Q$", "\\1", basename(q_files)))
  if (anyNA(ks) || anyDuplicated(ks) || any(ks < 1) ||
      !identical(basename(log_files), sprintf("admix.%d.log", ks))) stop("Mismatched Q/log K lists")
  ord <- order(ks)
  ks <- ks[ord]; q_files <- q_files[ord]; log_files <- log_files[ord]
  cv <- numeric(length(ks))
  for (i in seq_along(ks)) {
    line <- grep("CV error", readLines(log_files[i], warn = FALSE), value = TRUE)
    if (length(line) != 1L || !grepl(sprintf("K=%d)", ks[i]), line, fixed = TRUE))
      stop("Missing or conflicting CV error in ", log_files[i])
    cv[i] <- as.numeric(trimws(sub("^.*:", "", line)))
    if (!is.finite(cv[i]) || cv[i] < 0) stop("Invalid CV error in ", log_files[i])
    q <- as.matrix(fread(q_files[i], header = FALSE))
    if (nrow(q) != length(samples) || ncol(q) != ks[i] || !is.numeric(q) ||
        any(!is.finite(q)) || any(q < 0 | q > 1) || any(abs(rowSums(q) - 1) > 1e-4))
      stop("Invalid ADMIXTURE matrix in ", q_files[i])
  }
  best <- which.min(cv)
  list(samples = samples, q_files = q_files, cv = data.frame(K = ks, CV_error = cv),
       best_k = ks[best], qmat = as.matrix(fread(q_files[best], header = FALSE)))
}

main <- function(args) {
  library(pophelper)
  if (length(args) < 5 || (length(args) - 3L) %% 2L)
    stop("Usage: infer_subpop.R <ld.fam> <min_q> <out_dir> <Q files...> <matching logs...>")
  n <- (length(args) - 3L) / 2L
  min_q <- as.numeric(args[2])
  if (!is.finite(min_q) || min_q < 0 || min_q > 1) stop("Invalid subpop_min_q")
  out_dir <- args[3]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  data <- read_admixture(args[1], args[3 + seq_len(n)], args[3 + n + seq_len(n)])
  samples <- data$samples; q_files <- data$q_files; cv_df <- data$cv
  best_k <- data$best_k; qmat <- data$qmat; k_nums <- cv_df$K
  write.table(cv_df, file = file.path(out_dir, "admixture_cv_error.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  p_cv <- ggplot(cv_df, aes(x = K, y = CV_error)) +
    geom_line(linewidth = 0.8, color = "#2C3E50") + geom_point(size = 3, color = "#E74C3C") +
    scale_x_continuous(breaks = cv_df$K) + theme_bw(base_size = 12) +
    ggtitle(sprintf("ADMIXTURE Cross-Validation Error (Optimal K = %d)", best_k))
  ggsave(file.path(out_dir, "admixture_cv_error.pdf"), p_cv, width = 7, height = 5)

  max_q <- apply(qmat, 1, max); dom_k <- apply(qmat, 1, which.max)
  subpop <- ifelse(max_q >= min_q, paste0("Subpop", dom_k), "Admixed")
  pop_df <- data.frame(Sample = samples, Subpop = subpop, DomK = dom_k, MaxQ = round(max_q, 4), best_K = best_k, stringsAsFactors = FALSE)
  colnames_q <- paste0("Q", seq_len(ncol(qmat)))
  qmat_df <- as.data.frame(round(qmat, 5)); colnames(qmat_df) <- colnames_q
  full_df <- cbind(pop_df, qmat_df)

  tmp_sp <- file.path(out_dir, "sample_subpop.tsv.tmp")
  write.table(full_df, file = tmp_sp, sep = "\t", quote = FALSE, row.names = FALSE)
  file.rename(tmp_sp, file.path(out_dir, "sample_subpop.tsv"))
  write.table(cv_df[cv_df$K == best_k, , drop = FALSE], file = file.path(out_dir, "admixture_bestK.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(pop_df[, c("Sample", "Subpop")], file = file.path(out_dir, "structure.inferred.pop"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

  pop_ord <- pop_df[order(pop_df$DomK, -pop_df$MaxQ), ]
  qlist <- readQ(q_files, filetype = "basic", indlabfromfile = FALSE)
  for (i in seq_along(qlist)) {
    rownames(qlist[[i]]) <- samples
    qlist[[i]] <- qlist[[i]][pop_ord$Sample, , drop = FALSE]
  }
  xlist <- if (length(qlist) > 1) alignK(qlist) else qlist
  p_grp <- plotQ(xlist, sortind = NA, imgoutput = "join", returnplot = TRUE, exportplot = FALSE,
                 useindlab = TRUE, sharedindlab = TRUE, showindlab = FALSE,
                 splab = paste0("K=", k_nums),
                 grplab = data.frame(Group = pop_ord$Subpop, stringsAsFactors = FALSE),
                 grplabsize = 3.2, linesize = 0.5, pointsize = 2.5, ordergrp = TRUE)
  ggsave(file.path(out_dir, "admixture_orderedgroup.pdf"), p_grp$plot[[1]], width = 16, height = 8)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
