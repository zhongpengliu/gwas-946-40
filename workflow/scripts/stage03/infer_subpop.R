#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(pophelper)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage: infer_subpop.R <admixture_dir> <ld.fam> <min_q> <out_dir>")
admix_dir <- args[1]; fam_file <- args[2]; min_q <- as.numeric(args[3]); out_dir <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fam <- fread(fam_file, header = FALSE)
samples <- as.character(fam$V2)

log_files <- sort(list.files(admix_dir, pattern = "^admix\\.[0-9]+\\.log$", full.names = TRUE))
cv_rows <- lapply(log_files, function(lf) {
  lines <- readLines(lf, warn = FALSE)
  cv_line <- grep("CV error", lines, value = TRUE)
  if (length(cv_line) > 0) {
    data.frame(K = as.integer(sub(".*K=([0-9]+).*", "\\1", cv_line[1])),
               CV_error = as.numeric(sub(".*:\\s*([0-9.]+).*", "\\1", cv_line[1])))
  }
})
cv_df <- do.call(rbind, cv_rows)
cv_df <- cv_df[order(cv_df$K), ]
write.table(cv_df, file = file.path(out_dir, "admixture_cv_error.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
best_k <- cv_df$K[which.min(cv_df$CV_error)]

p_cv <- ggplot(cv_df, aes(x = K, y = CV_error)) +
  geom_line(linewidth = 0.8, color = "#2C3E50") + geom_point(size = 3, color = "#E74C3C") +
  scale_x_continuous(breaks = cv_df$K) + theme_bw(base_size = 12) +
  ggtitle(sprintf("ADMIXTURE Cross-Validation Error (Optimal K = %d)", best_k))
ggsave(file.path(out_dir, "admixture_cv_error.pdf"), p_cv, width = 7, height = 5)

q_files <- sort(list.files(admix_dir, pattern = "\\.[0-9]+\\.Q$", full.names = TRUE))
k_nums <- as.integer(sub(".*\\.([0-9]+)\\.Q$", "\\1", basename(q_files)))
ord_k <- order(k_nums); q_files <- q_files[ord_k]; k_nums <- k_nums[ord_k]

best_q_file <- q_files[which(k_nums == best_k)[1]]
qmat <- as.matrix(fread(best_q_file, header = FALSE))
max_q <- apply(qmat, 1, max); dom_k <- apply(qmat, 1, which.max)
subpop <- ifelse(max_q >= min_q, paste0("Subpop", dom_k), "Admixed")
pop_df <- data.frame(Sample = samples, Subpop = subpop, DomK = dom_k, MaxQ = round(max_q, 4), best_K = best_k, stringsAsFactors = FALSE)
colnames_q <- paste0("Q", seq_len(ncol(qmat)))
qmat_df <- as.data.frame(round(qmat, 5)); colnames(qmat_df) <- colnames_q
full_df <- cbind(pop_df, qmat_df)

tmp_sp <- file.path(out_dir, "sample_subpop.tsv.tmp")
write.table(full_df, file = tmp_sp, sep = "\t", quote = FALSE, row.names = FALSE)
file.rename(tmp_sp, file.path(out_dir, "sample_subpop.tsv"))
write.table(cv_df, file = file.path(out_dir, "admixture_bestK.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pop_df[, c("Sample", "Subpop")], file = file.path(out_dir, "structure.inferred.pop"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

pop_ord <- pop_df[order(pop_df$DomK, -pop_df$MaxQ), ]
qlist <- readQ(q_files, filetype = "basic", indlabfromfile = FALSE)
for (i in seq_along(qlist)) {
  rownames(qlist[[i]]) <- samples
  qlist[[i]] <- qlist[[i]][pop_ord$Sample, , drop = FALSE]
}
xlist <- alignK(qlist)
p_grp <- plotQ(xlist, sortind = NA, imgoutput = "join", returnplot = TRUE, exportplot = FALSE,
               useindlab = TRUE, sharedindlab = TRUE, showindlab = FALSE,
               splab = paste0("K=", k_nums),
               grplab = data.frame(Group = pop_ord$Subpop, stringsAsFactors = FALSE),
               grplabsize = 3.2, linesize = 0.5, pointsize = 2.5, ordergrp = TRUE)
ggsave(file.path(out_dir, "admixture_orderedgroup.pdf"), p_grp$plot[[1]], width = 16, height = 8)
