#!/usr/bin/env Rscript
## table_s4_response_trajectories.R - Supplementary Table S4 (Reviewer 2 comment 3): response trajectories of 1:1
## orthologue pairs, observed vs permutation null, per stress-organ comparison and group of pairs.
## Input: results/integration/ap109/ap109_summary.tsv (main thresholds) and ap109_sensitivity.tsv (3 x 3 threshold grid),
## from src/ComPlEx/ap109_response_trajectories.R.
## Output: manuscript/supplementary/Supplementary_Table_S4_response_trajectories.xlsx (table, threshold sheet, Legend, Caption)
suppressPackageStartupMessages({ library(data.table); library(writexl) })
outfile <- "manuscript/supplementary/Supplementary_Table_S4_response_trajectories.xlsx"
I <- "results/integration/ap109"
SETS <- c(test_set = "DE in either species (all)", both_shared_point = "DE in both, same point",
          both_never_same_point = "DE in both, never the same point", one_species = "DE in one species only",
          one_species_partner_sig_below_2fold = "DE in one species; partner significant, below two-fold",
          one_species_partner_not_significant = "DE in one species; partner not significant")
CTX <- c(cold_needle = "Cold needle", cold_root = "Cold root", drought_needle = "Drought needle", drought_root = "Drought root")
tidy <- function(d) {
  d <- d[class != "none"]
  stopifnot(all(d$set %in% names(SETS)), all(d$context %in% names(CTX)))
  d[, .(Comparison = CTX[context], Group = SETS[set], `r threshold` = R, `Shift margin` = M, Pairs = n_pairs,
        Class = class, `Observed (%)` = round(100 * observed, 1), `Permutation mean (%)` = round(100 * expected, 1),
        `Permutation 2.5% (%)` = round(100 * null_lo, 1), `Permutation 97.5% (%)` = round(100 * null_hi, 1),
        `Difference (percentage points)` = diff_pp, `Observed / expected` = ratio,
        `Empirical P` = signif(p_upper, 3), `P (BH)` = if ("padj_BH" %in% names(d)) signif(padj_BH, 3) else NA_real_)]
}
main <- tidy(fread(file.path(I, "ap109_summary.tsv")))
sens <- tidy(fread(file.path(I, "ap109_sensitivity.tsv")))[, `P (BH)` := NULL]
legend <- data.frame(Column = c("Comparison", "Group", "r threshold", "Shift margin", "Pairs", "Class", "Observed (%)",
                                "Permutation mean (%)", "Permutation 2.5% (%) / 97.5% (%)", "Difference (percentage points)",
                                "Observed / expected", "Empirical P", "P (BH)"),
  Definition = c("Stress-organ comparison (matched sampling points of Norway spruce and Scots pine).",
                 "Strict 1:1 orthologue pairs grouped by where they are differentially expressed (padj < 0.01, |log2FC| >= 2).",
                 "Pearson r a trajectory class requires (same, shifted; opposite uses -r).",
                 "How much the one-point-shifted r must exceed the lag-0 r for the shifted class.",
                 "Number of pairs in the group.",
                 "concordant = same + shifted; same; shifted (one sampling point earlier or later); opposite.",
                 "Percentage of pairs in the class.",
                 "Mean over 1,000 permutations of Scots pine partners within the group.",
                 "2.5th and 97.5th percentiles over the permutations.",
                 "Observed minus permutation mean.", "Observed divided by permutation mean.",
                 "(1 + permutations >= observed) / 1,001, one-sided.",
                 "Benjamini-Hochberg adjusted over all tests of the main thresholds (sheet 1 only)."),
  check.names = FALSE)
caption <- paste0("Supplementary Table S4. Response trajectories of 1:1 orthologue pairs. For each stress-organ comparison ",
  "and group of pairs (differentially expressed in both species at the same sampling point, in both species but never at the ",
  "same point, in one species only, and in one species only split by whether the orthologue is significant but below ",
  "two-fold), the number of pairs, the observed percentage with the same or a one-point-shifted trajectory, the mean and 95% ",
  "range of 1,000 permutations of Scots pine partners within the same group, and the Benjamini\u2013Hochberg-adjusted ",
  "empirical P-value. A second sheet gives the same values for all nine combinations of the classification thresholds.")
write_xlsx(list(`Supplementary Table S4` = main, `Threshold sensitivity` = sens, Legend = legend,
                Caption = data.frame(Caption = caption, check.names = FALSE)), outfile)
invisible(system2("python3", c("manuscript/supplementary/strip_xlsx_drawings.py", outfile)))  # submission-clean xlsx
cat("Wrote", outfile, ":", nrow(main), "rows +", nrow(sens), "threshold rows\n")
