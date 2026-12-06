#!/usr/bin/env Rscript
## sd_class_observed_expected.R - observed and chance-expected proportions of genes classified as conserved or not
## co-expressed, by duplicate class and species (quoted in Results and Supplementary Table S8, sheet 3).
## Inputs: results/integration/ap108/family/ap108famsize_gene_chance.tsv (ap108_gene_chance.py: per gene observed category
## and k = draws of the size-only family null giving the category, of 100) and results/integration/sd_gene_classes.tsv
## Classes shared_SD, lineage_SD, non_SD (no duplicated block); block_unclassed genes excluded.
## Conserved: genes tested in all four comparisons (only they can be conserved); not co-expressed: all testable genes.
## expected = mean over genes of k / draws (the proportion of draws giving the category).
## Output: results/integration/sd_class_observed_expected.tsv (species, category, sd_class, n_genes, observed, expected)
suppressPackageStartupMessages(library(data.table))
g <- fread("results/integration/ap108/family/ap108famsize_gene_chance.tsv")
cls <- fread("results/integration/sd_gene_classes.tsv")[, .(species, gene, sd_class)]
g <- merge(g, cls, by = c("species", "gene"), all.x = TRUE)
g[is.na(sd_class), sd_class := "non_SD"]
g <- g[sd_class != "block_unclassed"]
out <- rbind(
  g[n_tested == 4, .(category = "conserved", n_genes = .N, observed = mean(observed == "conserved"),
                     expected = mean(k_conserved / draws)), by = .(species, sd_class)],
  g[, .(category = "not_coex", n_genes = .N, observed = mean(observed == "not_coex"),
        expected = mean(k_not_coex / draws)), by = .(species, sd_class)])
out[, sd_class := factor(sd_class, levels = c("shared_SD", "lineage_SD", "non_SD"))]
out <- out[order(species, category, sd_class)][, `:=`(observed = signif(observed, 6), expected = signif(expected, 6))]
setcolorder(out, c("species", "category", "sd_class"))
fwrite(out, "results/integration/sd_class_observed_expected.tsv", sep = "\t")
print(out[, .(species, category, sd_class, n_genes, observed = round(observed, 3), expected = round(expected, 3))])
