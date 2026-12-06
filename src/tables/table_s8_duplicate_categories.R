#!/usr/bin/env Rscript
## table_s8_duplicate_categories.R - Supplementary Table S8: segmental duplicates across the co-expression categories
##
## Inputs (results/integration/): sd_category_fisher.tsv and pine_sd_category_fisher.tsv (enrichment_tests_extended.R,
## pine_sd_category_enrichment.R; full-precision OR), sd_breadth_by_class.tsv (sd_breadth_by_class.R; both species),
## sd_class_observed_expected.tsv (sd_class_observed_expected.R) and ap108/family/ap108_between_class_test.tsv
## (ap108_between_class_test.R: the three between-class scales with bootstrap intervals).
## Output: manuscript/supplementary/Supplementary_Table_S8_duplicate_categories.xlsx (three sheets, Legend, Caption)
suppressPackageStartupMessages({ library(data.table); library(writexl) })
outfile <- "manuscript/supplementary/Supplementary_Table_S8_duplicate_categories.xlsx"
I <- "results/integration"
CLS <- c(shared_SD = "shared", spruce_only_SD = "lineage-specific", pine_only_SD = "lineage-specific",
         lineage_SD = "lineage-specific", non_SD = "non-duplicate")
CAT <- c(conserved = "conserved", cold_specific = "cold-specific", drought_specific = "drought-specific",
         multi_tissue = "multi-tissue", not_coex = "not co-expressed")
SP <- c(spruce = "Norway spruce", pine = "Scots pine")
f <- rbind(fread(file.path(I, "sd_category_fisher.tsv"))[, species := "spruce"],
           fread(file.path(I, "pine_sd_category_fisher.tsv"))[, species := "pine"])
stopifnot(all(f$sd_class %in% names(CLS)), all(f$coex_category %in% names(CAT)))
s1 <- f[, .(Species = SP[species], `Duplicate class` = CLS[sd_class], Category = CAT[coex_category],
            `Genes in class` = n_sd, `Class genes in category` = n_in_cat, `Class proportion` = rate_sd,
            `Non-duplicate genes` = n_nonsd, `Non-duplicate genes in category` = n_nonsd_cat,
            `Non-duplicate proportion` = rate_nonsd, `Odds ratio` = signif(OR, 4), P = signif(pvalue, 3),
            `P (BH)` = signif(padj, 3))]
b <- fread(file.path(I, "sd_breadth_by_class.tsv"))
s2 <- b[, .(Species = SP[species], `Duplicate class` = CLS[sd_class], `Conservation breadth` = breadth, Genes = N,
            `Proportion of class` = frac_of_class)]
oe <- fread(file.path(I, "sd_class_observed_expected.tsv"))
bt <- fread(file.path(I, "ap108/family/ap108_between_class_test.tsv"))
bt <- bt[, .(species, category, sd_class = class, diff_vs_non_SD, diff_lo, diff_hi, OR_beyond_chance, OR_lo, OR_hi, P_BH,
             signal_class, signal_diff, signal_diff_lo, signal_diff_hi)]
s3 <- merge(oe, bt, by = c("species", "category", "sd_class"), all.x = TRUE)
s3 <- s3[order(-species, category, factor(sd_class, levels = c("shared_SD", "lineage_SD", "non_SD")))]
s3 <- s3[, .(Species = SP[species], Category = CAT[category], `Duplicate class` = CLS[sd_class],
             `Genes (tested in all four comparisons for conserved; in >= 1 for not co-expressed)` = n_genes,
             Observed = round(observed, 4), Expected = round(expected, 4),
             `Difference vs non-duplicate (observed - expected)` = round(diff_vs_non_SD, 4),
             `Difference 95% CI low` = round(diff_lo, 4), `Difference 95% CI high` = round(diff_hi, 4),
             `Odds ratio beyond chance vs non-duplicate` = round(OR_beyond_chance, 3), `OR 95% CI low` = round(OR_lo, 3),
             `OR 95% CI high` = round(OR_hi, 3), `OR P (BH)` = signif(P_BH, 3),
             `Proportion exceeding chance` = round((observed - expected) / (1 - expected), 4),
             `Proportion exceeding chance, difference vs non-duplicate` = round(signal_diff, 4),
             `Proportion difference 95% CI low` = round(signal_diff_lo, 4), `Proportion difference 95% CI high` = round(signal_diff_hi, 4))]
legend <- data.frame(Sheet = c("Fisher tests", "Fisher tests", "Breadth by class", "Chance comparison", "Chance comparison",
                               "Chance comparison", "Chance comparison"),
  Definition = c(
    "Classes: shared = every gene of a duplicated block whose hierarchical orthogroup (N10) has duplicated-block genes in both species; lineage-specific = only in this species; non-duplicate = tested genes in no duplicated block. Universe: genes tested for conserved co-expression.",
    "Category from all of a gene's co-expressologs; odds ratio and P from Fisher's exact test of class vs non-duplicate genes; BH within species x class over the five categories.",
    "Conservation breadth = number of the four comparisons in which the gene has a conserved co-expressolog.",
    "Expected = mean over genes of the share of 100 draws in which the gene's relatives in the other species, replaced by an unrelated orthogroup of the same size, give the category.",
    "Difference vs non-duplicate = (observed - expected) of the class minus that of non-duplicate genes.",
    "Odds ratio beyond chance = logistic regression of the category on class with logit(expected) as offset, relative to non-duplicate genes; BH over 8 tests.",
    "Proportion exceeding chance = (observed - expected) / (1 - expected). All intervals: 1,000 bootstrap resamples of orthogroups."),
  check.names = FALSE)
caption <- paste0("Supplementary Table S8. Segmental duplicates across the co-expression categories. First sheet: for Norway spruce ",
  "and Scots pine, for shared and lineage-specific segmental duplicates against non-duplicate genes among genes tested for ",
  "conserved co-expression, the number of genes in each class and co-expression category, odds ratio, Fisher's exact test ",
  "P-value and Benjamini\u2013Hochberg-adjusted P-value. Second sheet: distribution of conservation breadth (0\u20134) by duplicate ",
  "class. Third sheet: observed and expected proportions of genes classified as conserved or not co-expressed by duplicate ",
  "class, with the expected proportion estimated by replacing each gene's relatives in the other species with an unrelated ",
  "orthogroup of the same size (100 draws), and the comparison of each duplicate class with non-duplicate genes as the ",
  "difference in proportions, the odds ratio beyond chance and the proportion exceeding chance, with 95% bootstrap intervals.")
write_xlsx(list(`Fisher tests` = s1, `Breadth by class` = s2, `Chance comparison` = s3, Legend = legend,
                Caption = data.frame(Caption = caption, check.names = FALSE)), outfile)
invisible(system2("python3", c("manuscript/supplementary/strip_xlsx_drawings.py", outfile)))  # submission-clean xlsx
cat("Wrote", outfile, ":", nrow(s1), "Fisher rows,", nrow(s2), "breadth rows,", nrow(s3), "chance rows\n")
