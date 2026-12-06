#!/usr/bin/env Rscript
## deg_overlap_vs_chance.R — overlap of the four stress x tissue DEG sets within each species, relative to
## the set sizes and to chance (Reviewer 1; Reviewer 2 comment 4).
##
## DEG set of a dataset: genes with padj < 0.01 and |log2FC| >= 2 in at least one timepoint contrast
## (the Table S2 / DE_all_* rule; per_point_de_calls.tsv.gz reproduces the DE_all_* sets exactly).
## For each pair of datasets (6 per species):
##   n_a, n_b          full DEG set sizes; overlap = genes DE in both (inclusive)
##   frac_of_smaller   overlap / min(n_a, n_b); jaccard = overlap / |union|
##   universe          genes with a non-NA padj in >= 1 contrast of BOTH datasets
##   n_a_u, n_b_u      DEG set sizes within the universe (a gene DE in both is in the universe by definition)
##   expected          n_a_u * n_b_u / universe (independence); obs_over_exp = overlap / expected
##   p_hyper           one-sided hypergeometric P (overlap >= observed); padj_bh = BH within species (6 tests);
##                     log10_p_hyper gives P where it underflows double precision (p_hyper printed as 0)
## Output: results/deg_overlap_vs_chance.tsv. Run from AbioticStressConifers/.
suppressPackageStartupMessages(library(data.table))
pp <- fread(cmd = "gzip -dc results/integration/joint_de/per_point_de_calls.tsv.gz")
tested <- pp[!is.na(padj), .(gene = unique(gene)), by = .(species, context)]
deg <- pp[!is.na(padj) & padj < 0.01 & !is.na(log2FoldChange) & abs(log2FoldChange) >= 2,
          .(gene = unique(gene)), by = .(species, context)]
sets <- c("cold_needle", "cold_root", "drought_needle", "drought_root")
out <- rbindlist(lapply(c("spruce", "pine"), function(sp) {
  rbindlist(lapply(combn(sets, 2, simplify = FALSE), function(p) {
    A <- deg[species == sp & context == p[1], gene]; B <- deg[species == sp & context == p[2], gene]
    U <- intersect(tested[species == sp & context == p[1], gene], tested[species == sp & context == p[2], gene])
    o <- length(intersect(A, B)); stopifnot(all(intersect(A, B) %in% U))
    a <- length(intersect(A, U)); b <- length(intersect(B, U)); n <- length(U)
    data.table(species = sp, set_a = p[1], set_b = p[2], n_a = length(A), n_b = length(B), overlap = o,
               frac_of_smaller = round(o / min(length(A), length(B)), 4),
               jaccard = round(o / length(union(A, B)), 4), universe = n, n_a_u = a, n_b_u = b,
               expected = round(a * b / n, 1), obs_over_exp = round(o / (a * b / n), 3),
               p_hyper = phyper(o - 1, b, n - b, a, lower.tail = FALSE),
               log10_p_hyper = round(phyper(o - 1, b, n - b, a, lower.tail = FALSE, log.p = TRUE) / log(10), 1))
  }))[, padj_bh := p.adjust(p_hyper, method = "BH")]
}))
out[, `:=`(p_hyper = signif(p_hyper, 3), padj_bh = signif(padj_bh, 3))]
fwrite(out, "results/deg_overlap_vs_chance.tsv", sep = "\t")
print(out)
