#!/usr/bin/env Rscript
# figureS5b_pav_enrichment.R — Supplementary Figure S5b
#
# Genome-wide presence-absence variation (PAV) across the five co-expression categories, Norway spruce
# (pav_genome_wide.R). Bars: percentage of genes in each category that are complete deletions (no read on any CDS base in
# 5-95% of 365 trees) or partial deletions (<= 20% of CDS bases with >= 4 reads, reads still present), each against genes
# present in all trees; dashed lines: the same percentage among genes in the other four categories. Labels: Fisher odds
# ratio and BH-adjusted P (five categories, within each PAV set).
#
# Input : results/integration/pav_genome_wide/pav_category_fisher.tsv
# Output: results/integration/figures/fig_pav_categories.pdf (assembled into Figure S5 by assemble_figures.R)
# Run from the AbioticStressConifers directory.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("src/lib/fig_palette.R")
INTEG <- file.path(normalizePath(getwd()), "results/integration")
FIGS  <- file.path(INTEG, "figures"); dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)

CAT_ORD <- c("conserved", "cold_specific", "drought_specific", "multi_tissue", "not_coex")
CAT_LAB <- c(conserved = "Conserved", cold_specific = "Cold-specific", drought_specific = "Drought-specific",
             multi_tissue = "Multi-tissue", not_coex = "Not co-expressed")
SET_LAB <- c(complete = "Complete deletion", partial = "Partial deletion")

r <- fread(file.path(INTEG, "pav_genome_wide/pav_category_fisher.tsv"))[pav_set %in% names(SET_LAB)]
stopifnot(nrow(r) == 10)
r[, `:=`(label = factor(CAT_LAB[category], levels = CAT_LAB[CAT_ORD]), set = factor(SET_LAB[pav_set], levels = SET_LAB))]
fmtp <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
r[, `:=`(ann_or = sprintf("OR %.2f", OR),
         ann_p  = sprintf("italic(P)*'adj %s'", fmtp(padj)))]   # plotmath: italic P, roman 'adj', as in the text
dodge <- position_dodge(width = 0.8)

p <- ggplot(r, aes(x = label, y = pct_pav_in_cat, fill = set)) +
  geom_col(position = dodge, width = 0.75) +
  geom_errorbar(aes(ymin = pct_pav_other, ymax = pct_pav_other), position = dodge, width = 0.75,
                linetype = "dashed", linewidth = 0.4, colour = "#D7301F") +   # contrasting: grey25 equalled the complete-deletion fill (#404040)
  geom_text(aes(label = ann_p, y = pmax(pct_pav_in_cat, pct_pav_other)), position = dodge, vjust = -0.3, size = 2.3,
            parse = TRUE) +
  geom_text(aes(label = ann_or, y = pmax(pct_pav_in_cat, pct_pav_other)), position = dodge, vjust = -2.1, size = 2.3) +
  scale_fill_manual(NULL, values = c("Complete deletion" = PAL$shared_dark, "Partial deletion" = "grey70")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "Genes with presence-absence variation (%)") +
  theme_paper(base_size = 10, major_y = FALSE) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")
ggsave(file.path(FIGS, "fig_pav_categories.pdf"), p, width = 13, height = 10, units = "cm")
# ragg PNG for the assembled Figure S5: the pdf() device does not embed fonts, and the rasteriser used by
# assemble_figures.R has no Helvetica-Oblique, so the italic P of 'Padj' would print upright from the PDF
ggsave(file.path(FIGS, "fig_pav_categories.png"), p, width = 13, height = 10, units = "cm", dpi = 300, device = ragg::agg_png)
cat("Saved fig_pav_categories.pdf\n")
