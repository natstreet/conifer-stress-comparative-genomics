#!/usr/bin/env Rscript
# table_s12_test_statistics.R — Supplementary Table S12: test statistics for comparisons reported in the Results
# (the statistics moved out of the Results text, 20-21 Nov 2026). One row per test: Results section, comparison,
# test, effect or statistic, P or adjusted P, and the output file it is read from. Every value is read from a
# results file at run time; only labels are typed in.
# R port of an earlier Python builder of this table, with two changes: the network degree against
# dN/dS rows are read from degree_dnds_correlation(_PINE).tsv (tested 1:1 pairs, commit 815aa9d), and the Figure 4b
# row reads wilcox_p from conserved_coexpression_profile_summary.tsv instead of a typed "P < 2.2e-16".
# Run from the AbioticStressConifers directory.
# Output: manuscript/supplementary/Supplementary_Table_S12_test_statistics.xlsx (+ results/integration/table_s12_test_statistics.tsv)
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })

R <- "results"; I <- file.path(R, "integration")
OUT <- "manuscript/supplementary/Supplementary_Table_S12_test_statistics.xlsx"
rd <- function(f) { x <- readLines(f); fread(text = x[!startsWith(x, "#")], sep = "\t") }
one <- function(d, ...) { k <- list(...)   # plain indexing: data.table scoping would read a column named like the loop variable
  for (key_ in names(k)) d <- d[which(as.character(d[[key_]]) == as.character(k[[key_]])), ]
  stopifnot(nrow(d) == 1); d }
# P formatting as in the Python builder: 0 -> "< 1e-300"; >= 1e-3 -> 2 significant digits; else 1 decimal in e-notation.
fmtp <- function(p) { p <- as.numeric(p); if (p == 0) return("< 1e-300")
  if (p >= 1e-3) sub("\\.?0+$", "", formatC(p, digits = 2, format = "fg", flag = "#")) else sprintf("%.1e", p) }
rows <- list()
add <- function(sec, comp, test, stat, p, src) rows[[length(rows) + 1]] <<- data.table(sec, comp, test, stat, p, src)

S1 <- "Abiotic stress largely activates organ- and stress-specific genes"
ov <- rd(file.path(R, "deg_overlap_vs_chance.tsv"))
for (i in seq_len(nrow(ov))) with(ov[i], add(S1, sprintf("Overlap of DEG sets, %s: %s and %s", species, set_a, set_b),
  "Hypergeometric test, one-sided, BH-adjusted within species", sprintf("observed/expected = %.2f", obs_over_exp),
  paste("Padj", fmtp(padj_bh)), "results/deg_overlap_vs_chance.tsv"))
nul <- rd(file.path(I, "deg_overlap_size_null.tsv"))[test == "fig2c"]
for (i in seq_len(nrow(nul))) with(nul[i], add(S1,
  sprintf("Orthogroups DE in both species, %s (%s), against orthogroup-size-aware null", context, point),
  sprintf("Permutation within orthogroup-size classes (B = %s)", B), sprintf("observed/expected = %.2f", obs_over_exp),
  paste("empirical P", fmtp(empirical_P)), "results/integration/deg_overlap_size_null.tsv"))
cc <- rd(file.path(I, "orthogroup_direction_concordance.tsv")); cv <- setNames(as.character(cc$value), cc$metric)
add(S1, sprintf("Directional concordance of the %s shared orthogroups", format(as.integer(cv[["n_both_unambiguous"]]), big.mark = ",")),
  "Binomial test against concordance expected from each species' up/down proportions",
  sprintf("%.1f%% concordant against %.1f%% expected", as.numeric(cv[["pct_concordant"]]), 100 * as.numeric(cv[["expected_concordance_marginal_null"]])),
  paste("P", fmtp(cv[["binom_P_vs_marginal"]])), "results/integration/orthogroup_direction_concordance.tsv")

S2 <- "Comparative co-expression reveals a conserved regulatory core"
f4 <- rd(file.path(I, "fig4/conserved_coexpression_profile_summary.tsv"))
stopifnot(setequal(f4$stress, c("drought", "cold")))
add(S2, "Cross-species expression correlation in needles of conserved co-expressologs against shuffled partners (drought and cold)",
  "Wilcoxon rank-sum test", "see Figure 4b", sprintf("P %s (both stresses)", fmtp(max(f4$wilcox_p))),
  "results/integration/fig4/conserved_coexpression_profile_summary.tsv")

S3 <- "Coding-sequence constraint tracks the breadth of co-expression conservation"
pp <- rd(file.path(I, "dnds_conservation_breadth_stats_PINE.tsv"))
add(S3, "dN/dS against conservation breadth of the Scots pine gene (tested 1:1 pairs)", "Spearman correlation",
  paste("rho =", round(pp$spearman_rho[1], 2)), paste("P", fmtp(pp$spearman_p[1])), "results/integration/dnds_conservation_breadth_stats_PINE.tsv")
sc <- rd(file.path(I, "single_copy_dnds_breadth.tsv")); sc <- sc[trimws(definition) == "pipeline_strict_1to1"]; stopifnot(nrow(sc) == 1)
add(S3, "dN/dS against conservation breadth, pairs in hierarchical orthogroups with no other Norway spruce or Scots pine gene",
  "Spearman correlation", sprintf("rho = %.3f", sc$spearman_rho), paste("P", fmtp(sc$spearman_p)), "results/integration/single_copy_dnds_breadth.tsv")
wd <- rd(file.path(I, "wood_clique_dnds.tsv"))
for (x in list(c("wood_differentiated", "lineage-differentiated"), c("wood_gymno_specific", "gymnosperm-specific"))) {
  w <- one(wd, wood_class = x[1])
  add(S3, sprintf("dN/dS, wood-formation cliques: conserved against %s", x[2]), "Wilcoxon rank-sum test, two-sided", "",
      paste("P", fmtp(w$vs_conserved_p)), "results/integration/wood_clique_dnds.tsv") }
pn <- rd(file.path(I, "pnps_by_category_stats.tsv"))
for (x in list(c("kruskal_wallis_5cat", "pN/pS among the five co-expression categories", "Kruskal–Wallis test"),
               c("mannwhitney_conserved_vs_not_coex", "pN/pS, conserved against not co-expressed", "Mann–Whitney test, two-sided")))
  add(S3, x[2], x[3], "", paste("P", fmtp(one(pn, test = x[1])$p_value)), "results/integration/pnps_by_category_stats.tsv")

S4 <- "Segmental duplicates are unevenly distributed along the conservation axis"
for (x in list(c("sd_category_fisher.tsv", "Norway spruce"), c("pine_sd_category_fisher.tsv", "Scots pine"))) {
  d <- rd(file.path(I, x[1]))
  for (i in seq_len(nrow(d))) with(d[i], add(S4, sprintf("%s: %s against non-duplicate genes, %s", x[2], sd_class, coex_category),
    "Fisher's exact test, BH-adjusted", sprintf("OR = %.2f", as.numeric(OR)), paste("Padj", fmtp(padj)), paste0("results/integration/", x[1]))) }

S5 <- "Most stress-responsive genes without a conserved co-expressolog lack a 1:1 orthologue"
for (x in list(c("go/go_specific_subsets.tsv", "Norway spruce"), c("go/not_coex_de_go_PINE.tsv", "Scots pine"))) {
  d <- rd(file.path(I, x[1])); if ("category" %in% names(d)) d <- d[category == "spruce_lineage_specific_de"]
  for (term in c("signal transduction", "protein phosphorylation")) {
    g <- d[Term == term][1]
    add(S5, sprintf("%s, stress-responsive genes without a 1:1 orthologue: GO %s", x[2], term), "topGO weight01, Fisher's exact test",
        sprintf("%d of %d annotated", as.integer(g$Significant), as.integer(g$Annotated)), paste("P", fmtp(g$p)), paste0("results/integration/", x[1])) } }
se <- rd(file.path(I, "selection_category_enrichment.tsv"))[grepl("both", signal)]
for (i in seq_len(nrow(se))) with(se[i], add(S5, sprintf("Norway spruce genes with both XP-EHH and iHS signals, %s", category),
  "Fisher's exact test, BH-adjusted", sprintf("OR = %.2f", as.numeric(OR)), paste("Padj", fmtp(padj)), "results/integration/selection_category_enrichment.tsv"))
sw <- rd(file.path(I, "selection_periphery_wilcox.tsv"))
for (x in list(c("coexpressolog_degree", "conserved co-expressolog partners"), c("baseMean_expression", "expression (baseMean)")))
  add(S5, sprintf("Genes with both signals against background genes: %s", x[2]), "Wilcoxon rank-sum test, two-sided", "",
      paste("P", fmtp(one(sw, metric = x[1])$p_value)), "results/integration/selection_periphery_wilcox.tsv")

S7 <- "A presence–absence variable duplicate pair: CHS3"
pv <- rd(file.path(I, "pav_genome_wide/pav_category_fisher.tsv"))[pav_set %in% c("complete", "partial")]
for (i in seq_len(nrow(pv))) with(pv[i], add(S7, sprintf("%s deletions, %s", paste0(toupper(substr(pav_set, 1, 1)), substring(pav_set, 2)), category),
  "Fisher's exact test, BH-adjusted; in parentheses, BH-adjusted P from logistic regression with log coding-sequence length as covariate", sprintf("OR = %.2f", OR),
  sprintf("Padj %s (%s)", fmtp(padj), fmtp(padj_length_adjusted)), "results/integration/pav_genome_wide/pav_category_fisher.tsv"))

S8 <- "Coding-sequence constraint predicts conservation breadth independently of network degree"
pm <- rd(file.path(I, "pine_axis_models.tsv"))[model == "B_pine_1to1_subset"]
for (x in list(c("zdnds", "dN/dS"), c("zdeg", "network degree"))) { m <- one(pm, term = x[1])
  add(S8, sprintf("Scots pine 1:1-orthologue model: %s as predictor of conservation breadth (with network degree, dN/dS and mean expression)", x[2]),
      "Proportional-odds ordinal regression", sprintf("OR = %.2f per standard deviation", as.numeric(m$OR)), paste("P", fmtp(m$p)),
      "results/integration/pine_axis_models.tsv") }
for (x in list(c("Norway spruce", "degree_dnds_correlation.tsv"), c("Scots pine", "degree_dnds_correlation_PINE.tsv"))) {
  d <- rd(file.path(I, x[2])); v <- setNames(as.numeric(d$value), d$statistic)
  stopifnot(v[["n_usable"]] == 12289)   # tested 1:1 pairs (commit 815aa9d)
  add(S8, sprintf("%s: network degree against dN/dS, tested 1:1 orthologue pairs", x[1]), "Spearman correlation",
      sprintf("rho = %.2f", v[["spearman_rho"]]), paste("P", fmtp(v[["spearman_P"]])), paste0("results/integration/", x[2])) }

T <- rbindlist(rows)
REN <- list(c("spruce: ", "Norway spruce: "), c("pine: ", "Scots pine: "), c("cold_needle", "cold needles"), c("cold_root", "cold roots"),
  c("drought_needle", "drought needles"), c("drought_root", "drought roots"), c("spruce_only_SD", "lineage-specific segmental duplicates"),
  c("pine_only_SD", "lineage-specific segmental duplicates"), c("shared_SD", "shared segmental duplicates"), c("cold_specific", "cold-specific"),
  c("drought_specific", "drought-specific"), c("multi_tissue", "multi-tissue"), c("not_coex", "not co-expressed"), c("pooled", "pooled over sampling points"))
ren <- function(s) { for (r in REN) s <- gsub(r[1], r[2], s, fixed = TRUE); gsub("Scots Scots", "Scots", gsub("Norway Norway", "Norway", s, fixed = TRUE), fixed = TRUE) }
T[, comp := ren(comp)]
setnames(T, c("Results section", "Comparison", "Test", "Effect or statistic", "P or adjusted P", "Output file"))
LEG <- paste0("Supplementary Table S12. Test statistics for comparisons reported in the Results. Each row gives the comparison, the test, the ",
  "effect size or statistic and the P-value or Benjamini–Hochberg-adjusted P-value (Padj), with the output file it comes from. ",
  "OR, odds ratio; DEG, differentially expressed gene. P-values below the smallest representable double are given as < 1e-300.")
wb <- createWorkbook(); addWorksheet(wb, "S12")
writeData(wb, "S12", "Supplementary Table S12", startRow = 1); addStyle(wb, "S12", createStyle(textDecoration = "bold"), rows = 1, cols = 1)
writeData(wb, "S12", LEG, startRow = 2); mergeCells(wb, "S12", cols = 1:6, rows = 2)
addStyle(wb, "S12", createStyle(wrapText = TRUE, valign = "top"), rows = 2, cols = 1); setRowHeights(wb, "S12", rows = 2, heights = 60)
writeData(wb, "S12", T, startRow = 3, headerStyle = createStyle(textDecoration = "bold"))
setColWidths(wb, "S12", cols = 1:6, widths = c(34, 62, 40, 30, 26, 52))
saveWorkbook(wb, OUT, overwrite = TRUE)
invisible(system2("python3", c("manuscript/supplementary/strip_xlsx_drawings.py", OUT)))  # submission-clean xlsx: no orphan drawing, true dimension (as S1-S11)
fwrite(T, file.path(I, "table_s12_test_statistics.tsv"), sep = "\t")
cat(sprintf("Wrote %s (%d rows)\n", OUT, nrow(T)))
