#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(gridExtra)
})
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) return(args[i + 1])
  default
}
qtl_f   <- get_arg("--qtl")
top_f   <- get_arg("--top-genes")
pips_f  <- get_arg("--susie-pips")
hap_f   <- get_arg("--hap-strat")
trait_nm <- get_arg("--trait", "")
out_dir <- get_arg("--out-dir")
t_suf   <- if (nzchar(trait_nm)) paste0(" [", trait_nm, "]") else ""
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

save_both <- function(plot_obj, stem, w = 10, h = 6.5) {
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot_obj, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot_obj, width = w, height = h)
}

placeholder_plot <- function(title_txt, msg_txt) {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = msg_txt, size = 5) +
    labs(title = title_txt) + theme_void(base_size = 12)
}

# Fig 1: Multi-software Consensus
qtl <- fread(qtl_f)
if (nrow(qtl) > 0) {
  qtl[, Mid_Mb := (Start + End) / 2e6]
  qtl[, Total_Votes := N_CampA + N_CampB]
  qtl[, Tier_Fac := factor(Evidence_Tier, levels = c("Tier 1", "Tier 2", "Tier 3"))]
  p1 <- ggplot(qtl, aes(x = Mid_Mb, y = Total_Votes, color = Tier_Fac, shape = QC_Flag == "PASS")) +
    geom_segment(aes(xend = Mid_Mb, y = 0, yend = Total_Votes), alpha = 0.5) +
    geom_point(size = 3) + facet_grid(. ~ CHR, scales = "free_x", space = "free_x") +
    scale_color_manual(values = c("Tier 1" = "#C0392B", "Tier 2" = "#2980B9", "Tier 3" = "#95A5A6")) +
    labs(title = paste0("Fig 1. Multi-Software Consensus QTL Landscape", t_suf), x = "Position (Mb)", y = "Regional model count (Camp A + B)") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
} else {
  p1 <- placeholder_plot("Fig 1. Multi-Software Consensus", "No QTL intervals exceeded threshold.")
}
save_both(p1, "Fig1_Multimodel_Consensus", 12, 6)

# Fig 2: Fine-mapping & Gene Evidence Matrix
topg <- fread(top_f)
if (nrow(topg) > 0) {
  topg[, Label := paste0(QTL_ID, " | ", ifelse(Known_Symbol != "-", Known_Symbol, Gene_ID))]
  topg[, Label := factor(Label, levels = rev(unique(Label)))]
  topg[, Max_PIP := as.numeric(Max_PIP)]
  p2 <- ggplot(topg, aes(x = Evidence_Dimensions_Met, y = Label, color = -log10(pmax(as.numeric(MAGMA_P), 1e-30)))) +
    geom_point(data = topg[!is.na(Max_PIP)], aes(size = Max_PIP), alpha = 0.9) +
    geom_point(data = topg[is.na(Max_PIP)], shape = 4, size = 2) +
    scale_size_continuous(range = c(2, 6), limits = c(0, 1)) +
    scale_x_continuous(breaks = 0:4, limits = c(0, 4.2)) +
    scale_color_gradient(low = "#3498DB", high = "#C0392B") +
    labs(title = paste0("Fig 2. Four-Dimensional Unweighted Candidate Gene Triangulation", t_suf),
         subtitle = "Cross indicates unavailable PIP. Gray indicates unavailable MAGMA P.", x = "Dimensions Supported (0-4 Stars)", y = "QTL | Candidate Gene", size = "SuSiE Max PIP (x = NA)", color = "-log10(MAGMA P)") +
    theme_bw(base_size = 10)
} else {
  p2 <- placeholder_plot("Fig 2. Fine-Mapping & Gene Matrix", "0 Tier 1/2 QTLs passed filtering; no candidate genes prioritized.")
}
save_both(p2, "Fig2_FineMapping_Gene_Triangulation", 11, 6.5)

# Fig 3: Haplotype Effects Stratified by ADMIXTURE Subpopulation
hap <- fread(hap_f)
if (nrow(hap) > 0) {
  y_col <- if ("Mean_Trait" %in% names(hap)) "Mean_Trait" else "Mean_HD_BLUP"
  y_lab <- if (nzchar(trait_nm)) paste0("Mean ", trait_nm) else "Mean Trait Value"
  p3 <- ggplot(hap[Subpop_Stratum == "All"], aes(x = Hap_Group, y = .data[[y_col]], fill = Hap_Group)) +
    geom_col(alpha = 0.85, color = "black") +
    facet_wrap(~ Gene_ID, scales = "free_x") +
    labs(title = paste0("Fig 3. Observed Means by Haplotype and Typing Status", t_suf),
         x = "Haplotype / Raw Coverage State", y = y_lab) +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")
} else {
  p3 <- placeholder_plot("Fig 3. Candidate Haplotype Effects", "No candidate haplotypes met min_hap_samples threshold.")
}
save_both(p3, "Fig3_Candidate_Haplotype_Effects", 11, 6)
