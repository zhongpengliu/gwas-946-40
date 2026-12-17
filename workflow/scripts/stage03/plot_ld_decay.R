#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: plot_ld_decay.R <out_prefix> <name1=stat1.gz> ...")
out_pre <- args[1]; inputs <- args[-1]
curve_list <- list(); summary_rows <- list()
for (item in inputs) {
  sp <- strsplit(item, "=", fixed = TRUE)[[1]]
  grp_name <- sp[1]; stat_path <- sp[2]
  if (!file.exists(stat_path)) stop("Missing LD statistics: ", stat_path)
  dt <- fread(cmd = paste("gzip -dc", shQuote(stat_path)))
  setnames(dt, c(1L, 4L), c("Dist", "Sum_r2"))
  dt <- dt[Dist > 0 & NumberPairs > 0]
  if (!nrow(dt) || any(!is.finite(dt$Sum_r2))) stop("No valid LD statistics: ", stat_path)
  dt[, Dist_kb := ceiling(Dist / 1000)]
  # Each pair contributes equally, even if observed distances differ in frequency.
  binned <- dt[, .(r2 = sum(Sum_r2) / sum(as.numeric(NumberPairs))), by = Dist_kb][order(Dist_kb)]
  binned[, Group := grp_name]
  curve_list[[grp_name]] <- binned
  max_r2 <- max(binned$r2, na.rm = TRUE); half_r2 <- max_r2 / 2.0
  idx_half <- which(binned$r2 <= half_r2)[1]
  idx_02 <- which(binned$r2 <= 0.20)[1]
  summary_rows[[grp_name]] <- data.frame(
    Group = grp_name, Max_r2 = round(max_r2, 4), Half_r2_target = round(half_r2, 4),
    Half_decay_kb = if (!is.na(idx_half)) binned$Dist_kb[idx_half] else NA_real_,
    Decay_to_0.2_kb = if (!is.na(idx_02)) binned$Dist_kb[idx_02] else NA_real_,
    stringsAsFactors = FALSE
  )
}
all_curves <- rbindlist(curve_list)
sum_df <- do.call(rbind, summary_rows)
write.table(sum_df, file = paste0(out_pre, ".summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p <- ggplot(all_curves, aes(x = Dist_kb, y = r2, color = Group)) +
  geom_line(linewidth = 1.0) + geom_hline(yintercept = 0.20, linetype = "dashed", color = "grey40") +
  xlab("Physical Distance (kb)") + ylab(expression(Mean ~ LD ~ (r^2))) +
  ggtitle("Genome-Wide LD Decay") + theme_bw(base_size = 12)
ggsave(paste0(out_pre, ".pdf"), p, width = 8.5, height = 6)
ggsave(paste0(out_pre, ".png"), p, width = 8.5, height = 6, dpi = 300)
