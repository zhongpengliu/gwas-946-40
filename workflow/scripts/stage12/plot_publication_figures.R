#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (!is.na(i) && i < length(args)) return(args[i + 1])
  default
}
qtl_f   <- get_arg("--qtl")
top_f   <- get_arg("--top-genes")
hap_f   <- get_arg("--hap-strat")
trait_nm <- get_arg("--trait", "")
out_dir <- get_arg("--out-dir")
# Each PNG previews the first page. The corresponding PDF includes every row.
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
trait_title <- ""
if (nzchar(trait_nm)) {
  starts <- seq(1, nchar(trait_nm), by = 52)
  trait_title <- paste0("\n", paste(substring(trait_nm, starts, starts + 51), collapse = "\n"))
}
title_for <- function(title) paste0(title, trait_title)

save_pages <- function(pages, stem, w, h) {
  n <- length(pages)
  if (n > 1) {
    for (i in seq_along(pages)) {
      pages[[i]] <- pages[[i]] + labs(caption = sprintf("Page %d of %d. See PDF for all pages.", i, n))
    }
  }
  ggsave(file.path(out_dir, paste0(stem, ".png")), pages[[1]], width = w, height = h, dpi = 300)
  pdf(file.path(out_dir, paste0(stem, ".pdf")), width = w, height = h, onefile = TRUE)
  for (page in pages) print(page)
  dev.off()
  cat(stem, "pages", n, "\n")
}

empty_plot <- function(title, message) {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = message, size = 4) +
    labs(title = title_for(title)) + theme_void(base_size = 11) +
    theme(plot.margin = margin(15, 15, 15, 15))
}

figure <- get_arg("--figure", "all")
if (!figure %in% c("all", "1", "2", "3")) stop("Unknown figure")
row_pages <- function(data) split(data, ceiling(seq_len(nrow(data)) / 18))

if (figure %in% c("all", "1")) {
  # Show all chromosomes with intervals, including chromosomes with just one QTL.
  qtl <- fread(qtl_f)
  if (nrow(qtl)) {
    qtl[, Mid_Mb := (Start + End) / 2e6]
    qtl[, Total_Votes := N_CampA + N_CampB]
    qtl[, Review := ifelse(QC_Flag == "PASS", "Pass", "Review")]
    p1 <- ggplot(qtl, aes(Mid_Mb, Total_Votes, color = Evidence_Tier)) +
      geom_segment(aes(xend = Mid_Mb, y = 0, yend = Total_Votes), alpha = 0.5) +
      geom_point(aes(shape = Review), size = 2.5) +
      facet_wrap(~ CHR, ncol = min(4, uniqueN(qtl$CHR)), scales = "free_x") +
      scale_x_continuous(n.breaks = 3, guide = guide_axis(check.overlap = TRUE)) +
      scale_y_continuous(breaks = seq(0, max(qtl$Total_Votes))) +
      scale_color_manual(values = c("Tier 1" = "#AA4B22", "Tier 2" = "#24679A", "Tier 3" = "#75818A")) +
      labs(title = title_for("Fig 1. QTL intervals by chromosome"), x = "Position (Mb)",
           y = "Regional model count (Camp A + B)", color = "Evidence", shape = "QC") +
      theme_bw(base_size = 10) + theme(legend.position = "bottom")
  } else {
    p1 <- empty_plot("Fig 1. QTL intervals by chromosome", "No QTL intervals exceeded the threshold.")
  }
  save_pages(list(p1), "Fig1_Multimodel_Consensus", 12, 6.5)
}

if (figure %in% c("all", "2")) {
  dimensions <- as.integer(get_arg("--evidence-dimensions", "4"))
  if (!dimensions %in% c(3L, 4L)) stop("Expected 3 or 4 evidence dimensions")
  genes <- fread(top_f)
  if (any(!genes$Evidence_Dimensions_Met %in% 0:dimensions)) stop("Score outside configured evidence range")
  if (nrow(genes)) {
    genes[, Label := paste(QTL_ID, Gene_ID, sep = " | ")]
    genes[!is.na(Known_Symbol) & Known_Symbol != "-", Label := paste(Label, Known_Symbol)]
    genes[, Max_PIP := as.numeric(Max_PIP)]
    pages <- lapply(row_pages(genes), function(part) {
      part[, Label := factor(Label, levels = rev(unique(Label)))]
      ggplot(part, aes(Evidence_Dimensions_Met, Label, color = -log10(pmax(as.numeric(MAGMA_P), 1e-30)))) +
        geom_point(data = part[!is.na(Max_PIP)], aes(size = Max_PIP), alpha = 0.9) +
        geom_point(data = part[is.na(Max_PIP)], shape = 4, size = 2) +
        scale_size_continuous(range = c(2, 6), limits = c(0, 1)) +
        scale_x_continuous(breaks = 0:dimensions, limits = c(-0.1, dimensions + 0.1)) +
        scale_color_gradient(low = "#24679A", high = "#AA4B22") +
        labs(title = title_for("Fig 2. Candidate gene evidence"),
             subtitle = "A cross indicates missing PIP. Gray indicates missing MAGMA P.",
             x = sprintf("Evidence dimensions supported (out of %d)", dimensions), y = NULL, size = "Max PIP", color = "-log10(MAGMA P)") +
        theme_bw(base_size = 10)
    })
  } else {
    pages <- list(empty_plot("Fig 2. Candidate gene evidence", "No genes were selected in Tier 1 or 2 intervals."))
  }
  save_pages(pages, "Fig2_FineMapping_Gene_Triangulation", 11, 7)
}

if (figure %in% c("all", "3")) {
  # The same gene may occur in several QTLs. Never add its means across intervals.
  hap <- fread(hap_f)[Subpop_Stratum == "All"]
  if (nrow(hap)) {
    hap[, Candidate := paste(QTL_ID, Gene_ID, sep = " | ")]
    hap[, Group := as.character(Hap_Group)]
    if ("N" %in% names(hap)) hap[, Group := sprintf("%s (n=%d)", Group, N)]
    hap[, Type := ifelse(startsWith(Hap_Group, "Hap_"), "Common haplotype", "Other typing status")]
    pages <- lapply(row_pages(hap), function(part) {
      part[, Candidate := factor(Candidate, levels = unique(Candidate))]
      ggplot(part, aes(Mean_Trait, Group, color = Type)) +
        geom_point(size = 2.6) +
        facet_grid(Candidate ~ ., scales = "free_y", space = "free_y") +
        scale_color_manual(values = c("Common haplotype" = "#146D68", "Other typing status" = "#87633E")) +
        labs(title = title_for("Fig 3. Observed means by interval and gene"),
             subtitle = "Descriptive means across subpopulations. Haplotype labels are specific to each gene.",
             x = "Observed trait mean", y = NULL, color = NULL) +
        theme_bw(base_size = 10) +
        theme(strip.text.y = element_text(angle = 0), legend.position = "bottom")
    })
  } else {
    pages <- list(empty_plot("Fig 3. Observed means by interval and gene", "No candidate group means are available."))
  }
  save_pages(pages, "Fig3_Candidate_Haplotype_Effects", 11, 8)
}
