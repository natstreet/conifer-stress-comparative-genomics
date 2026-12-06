#!/usr/bin/env Rscript
# figureS5a_notcoex_mechanism.R — Supplementary Figure S5a
#
# Mechanism classification of not_coex stress-responsive genes: the proportion of
# genes that are stress-responsive in at least one species but classified as
# not co-expressed, broken down by mechanism (no 1:1 ortholog; partner not DE;
# diverged regulation; ortholog not expressed). Percentages and counts shown.
#
# Input : results/integration/not_coex_de_genes.tsv and not_coex_de_genes_PINE.tsv (column `mechanism`)
# Output: results/integration/figures/fig_notcoex_mechanism.pdf (+ fig_notcoex_mechanism_values.tsv, legend values)
# Run from the AbioticStressConifers directory.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("src/lib/fig_palette.R")

# Run from the AbioticStressConifers/ project root (standalone or sourced by assemble_figures.R);
# getwd() is the project root in both cases. (commandArgs("--file=") is unreliable under source().)
PROJ_DIR    <- normalizePath(getwd())
INTEG       <- file.path(PROJ_DIR, "results/integration")
FIGS        <- file.path(INTEG, "figures")
dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)

# Both species (add the Scots pine bar). Norway spruce: not_coex_de_analysis.R; Scots pine: not_coex_de_pine.R
# (same rules, species swapped). Mechanisms mapped to species-neutral labels; a mechanism with no genes is drawn as 0.
lab <- c(no_1to1_ortholog = "No 1:1 orthologue", partner_not_DE = "Partner not DE",
         diverged_regulation = "Diverged regulation", partner_orth_not_expressed = "Orthologue not expressed")
SP  <- c(spruce = "Norway spruce", pine = "Scots pine")
rd <- function(f, sp) {
  x <- fread(file.path(INTEG, f))[, .(mechanism)]
  x[, mechanism := sub("^(pine|spruce)_not_DE$", "partner_not_DE", mechanism)]
  x[, mechanism := sub("^(pine|spruce)_orth_not_expressed$", "partner_orth_not_expressed", mechanism)]
  stopifnot(all(x$mechanism %in% names(lab)))
  x[, species := sp]
}
d <- rbind(rd("not_coex_de_genes.tsv", "spruce"), rd("not_coex_de_genes_PINE.tsv", "pine"))
cnt <- d[, .N, by = .(species, mechanism)]
cnt <- merge(CJ(species = names(SP), mechanism = names(lab)), cnt, by = c("species", "mechanism"), all.x = TRUE)
cnt[is.na(N), N := 0L]
cnt[, `:=`(pct = 100 * N / sum(N), n_species = sum(N)), by = species]
cnt[, label := factor(lab[mechanism], levels = lab)]
cnt[, panel := factor(sprintf("%s (n = %s)", SP[species], format(n_species, big.mark = ",")),
                      levels = unique(sprintf("%s (n = %s)", SP[names(SP)],
                                              format(cnt[match(names(SP), species), n_species], big.mark = ","))))]
cat("Mechanism breakdown:\n"); print(cnt[order(species, -N), .(species, mechanism, N, pct = round(pct, 1), n_species)])
fwrite(cnt[order(species, label), .(species, mechanism, label, N, pct = round(pct, 2), n_species)],
       file.path(FIGS, "fig_notcoex_mechanism_values.tsv"), sep = "\t")   # legend values

p <- ggplot(cnt, aes(x = label, y = pct, fill = label)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%s)", pct, format(N, big.mark = ",", trim = TRUE))), vjust = -0.2, size = 2.8, lineheight = 0.9) +
  facet_wrap(~ panel, nrow = 1) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(limits = c(0, max(cnt$pct) * 1.18), expand = c(0, 0)) +
  labs(x = NULL, y = "% of stress-responsive genes\nwithout a conserved co-expressolog") +
  theme_paper(base_size = 10, major_y = TRUE) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.margin = margin(5, 5, 5, 12))   # y title was clipped at the left

ggsave(file.path(FIGS, "fig_notcoex_mechanism.pdf"), p, width = 18, height = 9, units = "cm")
cat("Saved fig_notcoex_mechanism.pdf\n")
