#!/usr/bin/env Rscript
## pine_sd_category_enrichment.R — reciprocal PINE-axis SD enrichment (makes the SD
## conservation axis symmetric). Mirrors the spruce analysis (integration_analysis.R + enrichment_tests_
## extended.R section A) exactly, but on the PINE side: the co-expressolog category is taken from the PINE
## gene (Species2), from all of its co-expressologs (gene_coexpression_pine.tsv), the universe is the tested pine genes,
## and the SD classes are every pine duplicated-block gene classed by its N10 HOG (sd_gene_classes.tsv).
##
## Category rule (identical to spruce; build_gene_coexpression.R): conserved = co-expressologs in all four comparisons,
## cold-/drought-specific = only that stress, multi-tissue = both stresses but not all four, not_coex = none.
## Fisher: each pine SD class vs the pine non_SD (no duplicated block) set, per category; BH within class over 5 categories.
##
## Inputs (all committed / deposited): results/integration/sd_gene_classes.tsv (build_sd_gene_classes.R),
##   results/integration/gene_coexpression_pine.tsv (build_gene_coexpression.R),
##   results/ComPlEx/RData/weighted_gene_pairs.tsv, data/expression/PC_expression.txt + PD_expression.txt.
## Outputs: results/integration/pine_sd_category_counts.tsv, pine_sd_coexpression_rate.tsv,
##          pine_sd_category_fisher.tsv  (the pine ORs/Padj + Fig 5b pine panel).
suppressPackageStartupMessages({ library(data.table) })

INTEG <- "results/integration"
CATEGORIES <- c("conserved", "cold_specific", "drought_specific", "multi_tissue", "not_coex")

## ── pine expression universe (mirror of spruce SC+SD) ──
pu1 <- fread("data/expression/PC_expression.txt", select = 1)[[1]]
pu2 <- fread("data/expression/PD_expression.txt", select = 1)[[1]]
pine_universe <- unique(c(pu1, pu2))
cat(sprintf("  Pine expression universe: %d genes\n", length(pine_universe)))

## ── co-expression category per PINE gene from ALL its co-expressologs (build_gene_coexpression.R) ──
wp_gene_cat <- fread(file.path(INTEG, "gene_coexpression_pine.tsv"))[, .(ps_gene = gene, coex_category = category)]

## ── pine SD gene classes (build_sd_gene_classes.R): every block gene by its N10 HOG; block genes in no HOG
## are block_unclassed (neither class nor comparison set); non-block genes are the non_SD comparison set ──
sd_gene_tbl <- fread(file.path(INTEG, "sd_gene_classes.tsv"))[species == "pine",
  .(ps_gene = gene, sd_class = fifelse(sd_class == "lineage_SD", "pine_only_SD", sd_class))]

## ── universe × SD class × category (mirror integration_analysis universe_dt2) ──
u <- data.table(ps_gene = pine_universe)
u <- merge(u, sd_gene_tbl,  by = "ps_gene", all.x = TRUE)
u[is.na(sd_class), sd_class := "non_SD"]
u <- merge(u, wp_gene_cat, by = "ps_gene", all.x = TRUE)
u[is.na(coex_category), coex_category := "not_coex"]

cat(sprintf("  Pine SD genes in universe: shared_SD=%d  pine_only_SD=%d  non_SD=%d\n",
            sum(u$sd_class == "shared_SD"), sum(u$sd_class == "pine_only_SD"), sum(u$sd_class == "non_SD")))

## co-expressolog rate by class (mirror sd_coexpression_rate.tsv)
u[, has_coex := coex_category != "not_coex"]
rate <- u[, .(n_total = .N, n_coex = sum(has_coex), rate_coex = round(mean(has_coex), 4)), by = sd_class][order(sd_class)]
fwrite(rate, file.path(INTEG, "pine_sd_coexpression_rate.tsv"), sep = "\t")

## counts table (mirror sd_category_counts.tsv)
counts <- u[, .N, by = .(sd_class, coex_category)][order(sd_class, coex_category)]
fwrite(counts, file.path(INTEG, "pine_sd_category_counts.tsv"), sep = "\t")

## ── universe of the SD x category tests: TESTABLE pine genes = ComPlEx nodes in >= 1 comparison
## (results/integration/universes/testable_genes_pine.tsv, build_testable_universe.R: expressed, with a spruce orthologue
## expressed in the same comparison). Other genes are not_coex by construction. "No orthogroup" is a placeholder.
## has_spruce_orth (gene content) is kept for the orthologue-absence test below, which is not a category test.
og27 <- fread("doc/genes_ortholog_categories.tsv", select = c("gene", "species", "Ortholog_Group"))[Ortholog_Group != "No orthogroup"]
og_with_spruce <- unique(og27[species == "Picea_abies", Ortholog_Group])
u[, has_spruce_orth := ps_gene %in% og27[species == "Pinus_sylvestris" & Ortholog_Group %in% og_with_spruce, gene]]
testable_pine <- fread(file.path(INTEG, "universes", "testable_genes_pine.tsv"))$gene
u[, testable := ps_gene %in% testable_pine]
stopifnot(u[testable == TRUE, all(has_spruce_orth)])
cat(sprintf("  Testable pine genes in the expression universe: %d of %d\n", u[testable == TRUE, .N], nrow(u)))
dir.create(file.path(INTEG, "universes"), showWarnings = FALSE)
fwrite(u[testable == TRUE, .(gene = ps_gene)], file.path(INTEG, "universes", "sd_category_pine.tsv"), sep = "\t")
fwrite(u[, .(gene = ps_gene)], file.path(INTEG, "universes", "expression_universe_pine.tsv"), sep = "\t")
counts <- u[testable == TRUE, .N, by = .(sd_class, coex_category)][order(sd_class, coex_category)]
fwrite(counts, file.path(INTEG, "pine_sd_category_counts_testable.tsv"), sep = "\t")
## gene content: share of each pine SD class without any spruce orthologue, vs non-SD genes
absence <- rbindlist(lapply(c("shared_SD", "pine_only_SD"), function(cls) {
  a <- u[sd_class == cls & !has_spruce_orth, .N]; b <- u[sd_class == cls & has_spruce_orth, .N]
  c0 <- u[sd_class == "non_SD" & !has_spruce_orth, .N]; d0 <- u[sd_class == "non_SD" & has_spruce_orth, .N]
  ft <- fisher.test(matrix(c(a, b, c0, d0), 2))
  data.table(sd_class = cls, n = a + b, n_without_orthologue = a, pct_without = round(100 * a / (a + b), 1),
             n_nonsd = c0 + d0, nonsd_without = c0, pct_nonsd_without = round(100 * c0 / (c0 + d0), 1),
             OR = signif(unname(ft$estimate), 6), pvalue = ft$p.value)
}))
print(absence)
fwrite(absence, file.path(INTEG, "pine_sd_orthologue_absence.tsv"), sep = "\t")

## ── Fisher: each pine SD class vs non_SD baseline, per category, within that universe (as enrichment_tests_extended A) ──
sd_totals <- counts[, .(n_sd = sum(N)), by = sd_class]
n_non_sd  <- sd_totals[sd_class == "non_SD", n_sd]
res <- rbindlist(lapply(c("shared_SD", "pine_only_SD"), function(sdc) {
  n_sdc <- sd_totals[sd_class == sdc, n_sd]; if (length(n_sdc) == 0) return(NULL)
  rbindlist(lapply(CATEGORIES, function(cat) {
    n_sdc_cat <- counts[sd_class == sdc      & coex_category == cat, N]
    n_bg_cat  <- counts[sd_class == "non_SD" & coex_category == cat, N]
    if (length(n_sdc_cat) == 0) n_sdc_cat <- 0L
    if (length(n_bg_cat)  == 0) n_bg_cat  <- 0L
    mat <- matrix(c(n_sdc_cat, n_sdc - n_sdc_cat, n_bg_cat, n_non_sd - n_bg_cat), nrow = 2)
    ft  <- fisher.test(mat)
    data.table(sd_class = sdc, coex_category = cat, n_sd = n_sdc, n_in_cat = n_sdc_cat,
               rate_sd = round(n_sdc_cat / n_sdc, 4), n_nonsd = n_non_sd, n_nonsd_cat = n_bg_cat,
               rate_nonsd = round(n_bg_cat / n_non_sd, 4), OR = signif(ft$estimate, 6), pvalue = ft$p.value)
  }))
}))
res[, padj := p.adjust(pvalue, method = "BH"), by = sd_class]   # BH within each SD class over the 5 categories
setorder(res, sd_class, pvalue)
fwrite(res, file.path(INTEG, "pine_sd_category_fisher.tsv"), sep = "\t")

cat("\n  Pine SD class vs non_SD — Fisher OR by co-expression category:\n")
print(res[, .(sd_class, coex_category, n_in_cat, rate_sd, rate_nonsd, OR, pvalue = signif(pvalue, 3), padj = signif(padj, 3))])
cat(sprintf("\n  Wrote pine_sd_category_fisher.tsv / _counts.tsv / _coexpression_rate.tsv\n"))
