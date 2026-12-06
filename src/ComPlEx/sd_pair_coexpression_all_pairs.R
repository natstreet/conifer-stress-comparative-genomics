#!/usr/bin/env Rscript
## sd_pair_coexpression_all_pairs.R - co-expressolog status of the two copies of every within-species segmental-duplicate pair
## (recompute the "both copies" share over ALL pairs, not one representative pair per block).
## Pairs: results/integration/ap110/ap110_pairs.tsv (every pair of duplicated-block genes of a species in the same N10 HOG;
## family class). Both copies must be tested genes (universes/testable_genes_<species>.tsv). Copy status from the
## gene category (gene_coexpression_<species>.tsv): co-expressolog = any category except not_coex. Pair classes as
## integration_analysis.R: both_coex (both copies have a cross-species co-expressolog), diverged (one does), both_not_coex.
## Output: results/integration/sd_pair_coexpression_all_pairs.tsv (species, sd_class, pair_coex_class, N, pct_within_class)
suppressPackageStartupMessages(library(data.table))
I <- "results/integration"
pairs <- fread(file.path(I, "ap110/ap110_pairs.tsv"))
out <- rbindlist(lapply(c("spruce", "pine"), function(sp) {
  tg <- fread(file.path(I, "universes", sprintf("testable_genes_%s.tsv", sp)))$gene
  cat_ <- fread(file.path(I, sprintf("gene_coexpression_%s.tsv", sp)))[, .(gene, category)]
  p <- pairs[species == sp & gene1 %in% tg & gene2 %in% tg]
  p <- merge(p, cat_[, .(gene1 = gene, c1 = category)], by = "gene1")
  p <- merge(p, cat_[, .(gene2 = gene, c2 = category)], by = "gene2")
  p[, pair_coex_class := fifelse(c1 != "not_coex" & c2 != "not_coex", "both_coex",
                         fifelse(c1 == "not_coex" & c2 == "not_coex", "both_not_coex", "diverged"))]
  p[, .N, by = .(sd_class, pair_coex_class)][, pct_within_class := round(100 * N / sum(N), 2), by = sd_class][, species := sp]
}))
setcolorder(out, c("species", "sd_class", "pair_coex_class"))
out <- out[order(species, sd_class, pair_coex_class)]
fwrite(out, file.path(I, "sd_pair_coexpression_all_pairs.tsv"), sep = "\t")
print(out)
