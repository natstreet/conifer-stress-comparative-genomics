#!/usr/bin/env Rscript
## joint_de_coverage.R — how much of each species' stress-responsive genes, and of each
## co-expression conservation category, lies in the 13,523 1:1 orthologue pairs (the rows a
## joint species x condition model can use).
##
## Stress-responsive (DE) genes: union over the four stress-tissue datasets of the deposited DE
## lists (data/DEG_lists/DE_all_<cond>_01_2L2FC.RData), as in Figure 2a/b.
## Categories:
##   Norway spruce, DE set     : results/integration/de_gene_coex_category.tsv (the paper's categories)
##   Norway spruce, genome-wide: results/integration/coex_category_universe.tsv
##   Scots pine                : the rule of not_coex_de_pine.R (the paper's reciprocal Scots pine
##       analysis): universe = genes in the pine expression matrices (PC, PD); category from each
##       gene's best-p co-expressolog pair in weighted_gene_pairs (conserved, else cold-specific,
##       drought-specific, multi-tissue); not_coex if it has none. DE genes outside the universe
##       are not_coex, as in that script. The paper reports only the pine not_coex set from this rule.
## Output: results/integration/joint_de/joint_de_coverage.tsv
## Run from AbioticStressConifers/.
suppressPackageStartupMessages(library(data.table))
OUT <- "results/integration/joint_de"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

bb <- fread("results/integration/integration_backbone_1to1.tsv")
ld <- function(cond) {
  e <- new.env(); load(sprintf("data/DEG_lists/DE_all_%s_01_2L2FC.RData", cond), envir = e)
  get(ls(e)[grep("DE_all", ls(e))], envir = e)
}
de_sp <- unique(unlist(lapply(c("SCN", "SCR", "SDN", "SDR"), ld)))
de_pi <- unique(unlist(lapply(c("PCN", "PCR", "PDN", "PDR"), ld)))

## Scots pine categories: the rule of not_coex_de_pine.R
pine_universe <- unique(unlist(lapply(c("data/expression/PC_expression.txt", "data/expression/PD_expression.txt"),
                                      function(f) fread(f, select = 1)[[1]])))
e <- new.env(); load("results/ComPlEx/RData/weighted_gene_pairs.RData", envir = e)
wp <- as.data.table(e$weighted_gene_pairs); setnames(wp, c("Species1", "Species2"), c("pa_gene", "ps_gene"))
# Pine gene category from ALL of the gene's co-expressologs (gene_coexpression_pine.tsv, tested genes)
wp_gene_cat <- fread("results/integration/gene_coexpression_pine.tsv")[, .(ps_gene = gene, coex_category = category)]
uni <- merge(data.table(ps_gene = pine_universe), wp_gene_cat, by = "ps_gene", all.x = TRUE)
uni[is.na(coex_category), coex_category := "not_coex"]
de_pi_cat <- merge(data.table(ps_gene = de_pi), uni, by = "ps_gene", all.x = TRUE)
de_pi_cat[is.na(coex_category), coex_category := "not_coex"]

cats <- c("conserved", "multi_tissue", "cold_specific", "drought_specific", "not_coex")
row <- function(species, set, genes, in_bb)
  data.table(species = species, gene_set = set, n_genes = length(genes),
             n_in_1to1 = sum(genes %in% in_bb), frac_in_1to1 = round(mean(genes %in% in_bb), 4))
sp_de <- fread("results/integration/de_gene_coex_category.tsv")
sp_gw <- fread("results/integration/coex_category_universe.tsv")
res <- rbindlist(c(
  list(row("Picea_abies", "all_stress_DE", de_sp, bb$pa_gene)),
  lapply(cats, function(k) row("Picea_abies", paste0("DE_", k), sp_de[coex_category == k, pa_gene], bb$pa_gene)),
  lapply(cats, function(k) row("Picea_abies", paste0("genomewide_", k), sp_gw[coex_category == k, pa_gene], bb$pa_gene)),
  list(row("Pinus_sylvestris", "all_stress_DE", de_pi, bb$ps_gene)),
  lapply(cats, function(k) row("Pinus_sylvestris", paste0("DE_", k), de_pi_cat[coex_category == k, ps_gene], bb$ps_gene)),
  lapply(cats, function(k) row("Pinus_sylvestris", paste0("genomewide_", k), uni[coex_category == k, ps_gene], bb$ps_gene))))
f <- file.path(OUT, "joint_de_coverage.tsv")
writeLines(c("# Norway spruce DE_* = de_gene_coex_category.tsv; genomewide_* = coex_category_universe.tsv.",
             "# Scots pine DE_* and genomewide_* use the category rule of not_coex_de_pine.R (pine expression universe)."), f)
fwrite(res, f, sep = "\t", append = TRUE, col.names = TRUE)
print(res)
