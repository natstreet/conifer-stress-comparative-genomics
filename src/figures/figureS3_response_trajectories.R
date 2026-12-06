#!/usr/bin/env Rscript
# figureS3_response_trajectories.R — Supplementary Figure S3 (Reviewer 2 comment 3)
#
# Share of 1:1 orthologue pairs whose two genes follow the same or a one-point-shifted response trajectory
# (concordant = same + shifted, main thresholds r >= 0.6, shift margin 0.3), observed vs 1,000 permutations of the
# Scots pine partners within the same group, per stress-tissue comparison:
#   (a) DE in one species, partner significant but below two-fold
#   (b) DE in one species, partner not significant
#   (c) DE in both species at the same sampling point
# Points: observed percentage (number of pairs above); grey bar: 95% range of the permutations; dash: their mean.
# Input: results/integration/ap109/ap109_summary.tsv (src/ComPlEx/ap109_response_trajectories.R).
# Run from the AbioticStressConifers dir.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("src/lib/fig_palette.R")
OUT <- "results/final_figures"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

s <- fread("results/integration/ap109/ap109_summary.tsv")[class == "concordant"]
SETS <- c(one_species_partner_sig_below_2fold = "DE in one species; partner\nsignificant, below two-fold",
          one_species_partner_not_significant = "DE in one species;\npartner not significant",
          both_shared_point = "DE in both species\nat the same point")
CTX <- c(cold_needle = "Cold\nneedle", cold_root = "Cold\nroot", drought_needle = "Drought\nneedle", drought_root = "Drought\nroot")
s <- s[set %in% names(SETS)]
stopifnot(nrow(s) == length(SETS) * length(CTX))
s[, panel := factor(SETS[set], levels = SETS)]
s[, x := factor(CTX[context], levels = CTX)]
s[, `:=`(obs = 100 * observed, exp = 100 * expected, lo = 100 * null_lo, hi = 100 * null_hi)]

panel <- function(d, first) {
  ggplot(d, aes(x = x)) +
    geom_crossbar(aes(y = exp, ymin = lo, ymax = hi, fill = "Shuffled partners, 95% range"), width = 0.18, colour = NA) +
    geom_errorbar(aes(ymin = exp, ymax = exp, colour = "Shuffled partners, mean"), width = 0.3, linewidth = 0.7) +
    geom_point(aes(y = obs, shape = "Orthologue pairs (number of pairs above)"), size = 3, colour = PAL$shared_dark) +
    geom_text(aes(y = obs, label = format(n_pairs, big.mark = ",")), vjust = -1.1, size = 2.8, colour = "grey30") +
    scale_fill_manual(NULL, values = "grey75") + scale_colour_manual(NULL, values = "grey35") +
    scale_shape_manual(NULL, values = 16) +
    scale_y_continuous(if (first) "Pairs with the same response trajectory (%)" else NULL,
                       limits = c(15, 97), breaks = seq(20, 90, 10)) +
    labs(x = NULL, title = as.character(d$panel[1])) +
    theme_paper(base_size = 10, major_y = FALSE) +
    theme(plot.title = element_text(size = 10, face = "plain"),
          axis.text.y = if (first) element_text() else element_blank())
}
fig <- wrap_plots(lapply(seq_along(SETS), function(i) panel(s[panel == SETS[[i]]], i == 1)), nrow = 1, guides = "collect") +
  plot_annotation(tag_levels = "a") & theme(legend.position = "bottom", plot.tag = element_text(face = "bold"))
ggsave(file.path(OUT, "FigureS3.pdf"), fig, width = 22, height = 11, units = "cm")
ggsave(file.path(OUT, "FigureS3.png"), fig, width = 22, height = 11, units = "cm", dpi = 300)
cat("Saved FigureS3.pdf/.png from", nrow(s), "rows of ap109_summary.tsv\n")
