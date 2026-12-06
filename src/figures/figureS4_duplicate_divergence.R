#!/usr/bin/env Rscript
# figureS4_duplicate_divergence.R — Supplementary Figure S4 (Reviewer 1 comment 1)
#
# Expression of segmental-duplicate copies by age of the duplication (Ks, NG86), within species:
#   (a) co-expression of the two copies (Pearson r across the samples of a data set)
#   (b) difference between the copies in needle-minus-root expression (VST)
# Thin lines: one data set (a: 8 stress x tissue data sets; b: 4 species x stress sets) per duplicate class;
# thick lines: median over that species' data sets of the per-data-set medians. Values are medians per Ks bin; a
# data set's bin with fewer than 20 pairs is omitted (and so does not enter the thick line). Ks <= 0.05 (open symbols, shaded): most pairs share > 10% of their reads with
# the other copy (ap110_shared_reads_by_ks.tsv), so the two copies are not quantified separately there; the
# lines therefore start at the next bin.
# Input: results/integration/ap110/ap110_pair_measures.tsv (src/ComPlEx/ap110_duplicate_divergence.R).
# Run from the AbioticStressConifers dir.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("src/lib/fig_palette.R")
OUT <- "results/final_figures"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MINN <- 20
KB <- c(0, 0.05, 0.1, 0.2, 0.4, 2); KL <- c("0-\n0.05", "0.05-\n0.1", "0.1-\n0.2", "0.2-\n0.4", "0.4-\n2")
pm <- fread("results/integration/ap110/ap110_pair_measures.tsv")[ks_usable == TRUE]
pm[, bin := cut(Ks, KB, labels = KL, include.lowest = TRUE)]
pm[, cls := factor(fifelse(sd_class == "shared_SD", "Shared duplicates", "Lineage-specific duplicates"),
                   levels = c("Shared duplicates", "Lineage-specific duplicates"))]
pm[, sp := factor(species, levels = c("spruce", "pine"))]

summ <- function(y) {
  d <- pm[!is.na(get(y))]
  per_ds <- d[, .(m = median(get(y)), n = .N), by = .(dataset, sp, cls, bin)][n >= MINN]
  pooled <- per_ds[, .(m = median(m), n_datasets = .N), by = .(sp, cls, bin)]
  list(per_ds = per_ds, pooled = pooled)
}
panel <- function(y, ylab, title, note_top = FALSE) {   # note_top: put the shaded-bin note where it clears the points
  s <- summ(y); young <- KL[1]
  ggplot(mapping = aes(x = bin, y = m, colour = sp, linetype = cls)) +
    geom_blank(data = data.frame(bin = factor(KL, levels = KL)), aes(x = bin), inherit.aes = FALSE) +   # discrete x first
    annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "grey92") +
    annotate("text", x = 1, y = if (note_top) Inf else -Inf, label = "copies not\nseparable\nby reads", vjust = if (note_top) 1.2 else -0.3, size = 2.6, colour = "grey40") +
    geom_line(data = s$per_ds, aes(group = interaction(dataset, cls)), linewidth = 0.3, alpha = 0.45) +
    geom_line(data = s$pooled[bin != young], aes(group = interaction(sp, cls)), linewidth = 1.1) +
    geom_point(data = s$pooled[bin != young], size = 1.8) +
    geom_point(data = s$pooled[bin == young], size = 1.8, shape = 21, fill = "white", stroke = 0.9) +
    scale_colour_manual(NULL, values = PAL_SPECIES, labels = c(spruce = "Norway spruce", pine = "Scots pine")) +
    scale_linetype_manual(NULL, values = c("Shared duplicates" = "solid", "Lineage-specific duplicates" = "22")) +
    labs(x = "Age of the duplication (Ks)", y = ylab, title = title) +
    theme_paper(base_size = 10, major_y = FALSE) + theme(plot.title = element_text(size = 10, face = "plain"))
}
fig <- (panel("coexpr", "Co-expression of the two copies\n(median Pearson r)", "Co-expression of duplicate copies") |
        panel("organ_diff", "Difference between copies in\nneedle-minus-root expression (median)", "Organ-bias difference between copies", note_top = TRUE)) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold"))
ggsave(file.path(OUT, "FigureS4.pdf"), fig, width = 22, height = 11, units = "cm", device = cairo_pdf)   # renders the Ks labels
ggsave(file.path(OUT, "FigureS4.png"), fig, width = 22, height = 11, units = "cm", dpi = 300, device = ragg::agg_png)
cat("Saved FigureS4.pdf/.png\n")
