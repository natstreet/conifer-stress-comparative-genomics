#!/usr/bin/env Rscript
# table_s7_dnds_yn00.R — Supplementary Table S7: dN/dS across cross-species
# co-expression conservation categories.
#
# Reads the per-pair YN00 dN/dS values and joins the AUTHORITATIVE co-expression
# category from the current integration backbone (integration_backbone_1to1.tsv),
# exactly as pnps_confound_analysis.py and the Figure 5 script do. (cross_species_dnds_yn00.tsv carries
# no category column; categories are always taken from the backbone here, so they cannot fall out of
# step with the thresholded set.) dN/dS values are unaffected by category assignment. Summarises dN/dS per category
# with a two-sided Wilcoxon rank-sum test of each category against the not_coex
# reference (Benjamini-Hochberg corrected across the four contrasts).
#
# Inputs: results/integration/cross_species_dnds_yn00.tsv     (per-pair dN/dS)
#         results/integration/integration_backbone_1to1.tsv   (authoritative categories)
# Output: manuscript/supplementary/Supplementary_Table_S7_dNdS_YN00.xlsx
suppressPackageStartupMessages({ library(openxlsx) })

IN  <- "results/integration/cross_species_dnds_yn00.tsv"
BB  <- "results/integration/integration_backbone_1to1.tsv"
OUT <- "manuscript/supplementary/Supplementary_Table_S7_dNdS_YN00.xlsx"

kd <- read.table(IN, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                 quote = "")[, c("pa_gene", "ps_gene", "dN", "dS", "dNdS")]
bb <- read.table(BB, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                 quote = "")[, c("pa_gene", "ps_gene", "coex_category")]
# TESTABLE pairs only: both genes ComPlEx nodes in >= 1 comparison (results/integration/universes/
# testable_pairs_1to1.tsv, integration_analysis.R); untested pairs would be not_coex by construction.
tp <- read.table("results/integration/universes/testable_pairs_1to1.tsv", sep = "\t", header = TRUE, stringsAsFactors = FALSE)
bb <- merge(bb, tp[, c("pa_gene", "ps_gene")], by = c("pa_gene", "ps_gene"))
d <- merge(bb, kd, by = c("pa_gene", "ps_gene"))
n_total <- nrow(kd)                      # pairs with a YN00 dN/dS estimate
kd_ok <- !is.na(kd$dNdS) & kd$dS > 0 & kd$dS < 5 & kd$dNdS < 10
write.table(data.frame(set = c("all_1to1_pairs", "testable_1to1_pairs"),
                       n_pairs = c(n_total, nrow(d)),
                       n_usable = c(sum(kd_ok), sum(!is.na(d$dNdS) & d$dS > 0 & d$dS < 5 & d$dNdS < 10))),
            "results/integration/dnds_usable_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
n_testable_est <- nrow(d)                 # of which tested by ComPlEx in >= 1 comparison
# Analysis filter: dS in (0,5) and dN/dS < 10 (excludes saturated / unreliable estimates)
d <- d[!is.na(d$dNdS) & d$dS > 0 & d$dS < 5 & d$dNdS < 10, ]
n_kept <- nrow(d)

cats <- c(conserved = "Conserved", cold_specific = "Cold-specific",
          drought_specific = "Drought-specific", multi_tissue = "Multi-tissue",
          not_coex = "Not co-expressed")
ref <- d$dNdS[d$coex_category == "not_coex"]

# per-category summary + Wilcoxon vs not_coex
tab <- data.frame(); pvals <- c(); pkeys <- c()
for (k in names(cats)) {
  x <- d$dNdS[d$coex_category == k]
  W <- P <- NA_real_
  if (k != "not_coex") {
    w <- suppressWarnings(wilcox.test(x, ref, alternative = "two.sided", correct = TRUE))
    W <- unname(w$statistic); P <- w$p.value
    pvals <- c(pvals, P); pkeys <- c(pkeys, k)
  }
  tab <- rbind(tab, data.frame(
    category = cats[[k]], key = k, n = length(x), med_exact = median(x),
    med = round(median(x), 3), q1 = round(quantile(x, .25), 3), q3 = round(quantile(x, .75), 3),
    W = W, P = P, stringsAsFactors = FALSE))
}
padj <- setNames(p.adjust(pvals, method = "BH"), pkeys)
# unrounded medians and P values (for values cited at other precisions, e.g. Figure 7)
write.table(data.frame(coex_category = tab$key, n = tab$n, median_dNdS = tab$med_exact, P_vs_not_coex = tab$P),
            "results/integration/dnds_by_category_testable.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
tab$Padj <- padj[names(cats)]           # NA for not_coex

fmtp <- function(p) ifelse(is.na(p), "—", formatC(p, format = "e", digits = 1))
out <- data.frame(
  `Co-expression category`   = tab$category,
  `n (1:1 pairs)`            = tab$n,
  `Median dN/dS`             = tab$med,
  `IQR lower (Q1)`           = tab$q1,
  `IQR upper (Q3)`           = tab$q3,
  `Wilcoxon W (vs not_coex)` = ifelse(is.na(tab$W), "—", format(round(tab$W), scientific = FALSE)),
  `P (vs not_coex)`          = fmtp(tab$P),
  `P_adj (BH)`               = fmtp(tab$Padj),
  check.names = FALSE, stringsAsFactors = FALSE)

title <- paste0("Table S7. Non-synonymous to synonymous substitution rate (dN/dS, ",
  "Yang & Nielsen 2000) across cross-species co-expression conservation categories.")
footnote <- sprintf(paste0(
  "Footnote: dN/dS estimated for %s Picea abies–Pinus sylvestris 1:1 ortholog pairs with the ",
  "approximate method of Yang and Nielsen (2000), using the yn00 program of PAML v4.10.10 (icode = 0, weighting = 0, commonf3x4 = 0); ",
  "only pairs tested for co-expression in at least one comparison (both genes in that comparison's networks; %s pairs) ",
  "are included, and pairs with dS outside (0,5) or dN/dS>10 excluded (%s pairs retained). Categories assigned from ",
  "cross-species co-expressolog conservation across the four stress-organ comparisons. Two-sided ",
  "Wilcoxon rank-sum tests compare each category against the not co-expressed category; P-values ",
  "Benjamini–Hochberg corrected across the four contrasts."),
  format(n_total, big.mark = ","), format(n_testable_est, big.mark = ","), format(n_kept, big.mark = ","))

## second block: dN/dS vs conservation breadth on both species' axes, raw and controlling for expression and
## network degree, for all strict 1:1 pairs and for those also single-copy in the 27-species N10 HOGs
## (values from single_copy_dnds_breadth.py)
sc <- read.delim("results/integration/single_copy_dnds_breadth.tsv", check.names = FALSE)
sc <- sc[match(c("full_usable", "hog_1to1_sp_pi"), sc$definition), ]
stopifnot(!anyNA(sc$definition), sc$n[sc$definition == "full_usable"] == n_kept)
rob <- data.frame(
  `Pair set` = c("All usable strict 1:1 pairs tested for co-expression", "Also the only spruce and pine genes of their 27-species N10 orthogroup"),
  `n` = sc$n, `% of usable` = sc$pct_of_usable,
  `Spruce rho` = round(sc$spearman_rho, 3), `Spruce P` = fmtp(sc$spearman_p),
  `Pine rho` = round(sc$pine_spearman_rho, 3), `Pine P` = fmtp(sc$pine_spearman_p),
  `Spruce partial rho` = round(sc$spruce_partial_rho, 3), `Spruce partial P` = fmtp(sc$spruce_partial_p),
  `Pine partial rho` = round(sc$pine_partial_rho, 3), `Pine partial P` = fmtp(sc$pine_partial_p),
  check.names = FALSE, stringsAsFactors = FALSE)
title2 <- paste0("Spearman correlation of dN/dS with conservation breadth (0-4) on the Norway spruce and Scots pine ",
  "axes; partial rho controls for mean expression and network degree of the gene on that axis.")

wb <- createWorkbook(); addWorksheet(wb, "Table S7")
writeData(wb, "Table S7", title, startRow = 1, colNames = FALSE)      # row 1 title
writeData(wb, "Table S7", out, startRow = 3, colNames = TRUE)         # blank row 2, header row 3, data 4..8
writeData(wb, "Table S7", footnote, startRow = nrow(out) + 4, colNames = FALSE)  # footnote row 9
writeData(wb, "Table S7", title2, startRow = nrow(out) + 6, colNames = FALSE)
writeData(wb, "Table S7", rob, startRow = nrow(out) + 8, colNames = TRUE)
saveWorkbook(wb, OUT, overwrite = TRUE)
invisible(system2("python3", c("manuscript/supplementary/strip_xlsx_drawings.py", OUT)))  # submission-clean xlsx
cat("Wrote", OUT, "\n"); print(out, row.names = FALSE)
