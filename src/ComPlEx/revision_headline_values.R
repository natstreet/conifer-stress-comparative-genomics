#!/usr/bin/env Rscript
## revision_headline_values.R - the ranges quoted in the Results, Methods and response letter for the response-trajectory and duplicate-divergence analyses, as
## minimum and maximum over the reported contexts, on the scale the text uses (percent = 100 x share). One row per end
## point so that the number registry can point at each value.
## Inputs: results/integration/ap109/ap109_summary.tsv; sd_category_fisher.tsv; sd_class_observed_expected.tsv; results/integration/ap110/ap110_universe.tsv, ap110_tests.tsv,
## ap110_partition_vs_independence.tsv, ap110_shared_reads_by_ks.tsv, ap110_shared_reads_sensitivity.tsv.
## Output: results/integration/revision_headline_values.tsv (id, value, n_values, definition)
suppressPackageStartupMessages(library(data.table))
rows <- list()
rng <- function(id, x, def) { stopifnot(length(x) > 0, !anyNA(x))
  rows[[length(rows) + 1]] <<- data.table(id = paste0(id, c("_min", "_max")), value = c(min(x), max(x)), n_values = length(x),
                                           definition = def) }
## Response trajectories: concordant share (same + shifted), main thresholds, over the four stress-tissue comparisons
s <- fread("results/integration/ap109/ap109_summary.tsv")[class == "concordant"]
for (st in c("one_species", "one_species_partner_sig_below_2fold", "one_species_partner_not_significant", "both_shared_point")) {
  d <- s[set == st]; stopifnot(nrow(d) == 4)
  rng(paste0("ap109_", st, "_obs_pct"), 100 * d$observed, paste("observed concordant %,", st, "over 4 comparisons"))
  rng(paste0("ap109_", st, "_exp_pct"), 100 * d$expected, paste("permutation-mean concordant %,", st, "over 4 comparisons"))
}
## Duplicate divergence by age
u <- fread("results/integration/ap110/ap110_universe.tsv")[!is.na(share_below_median_1to1_dS)]
rng("ap110_pairs_below_1to1_dS_pct", 100 * u$share_below_median_1to1_dS, "% of pairs with Ks below the median 1:1 dS, species x class")
t <- fread("results/integration/ap110/ap110_tests.tsv")
rng("ap110_coexpr_family_rho", t[measure == "coexpression_r", family_spearman_rho], "family-level Spearman rho, copy co-expression vs Ks, 8 data sets")
rng("ap110_organ_family_rho", t[measure == "organ_bias_difference", family_spearman_rho], "family-level Spearman rho, organ-bias difference vs Ks, 4 sets")
p <- fread("results/integration/ap110/ap110_partition_vs_independence.tsv")
rng("ap110_only_one_DE_obs_pct", 100 * p$obs_only_one, "% of responding pairs with only one DE copy, data set x class")
rng("ap110_only_one_DE_exp_pct", 100 * p$exp_only_one, "% expected under independent responses, data set")
r <- fread("results/integration/ap110/ap110_shared_reads_by_ks.tsv")[ks_bin == "[0,0.05]"]
rng("ap110_shared_reads_young_median_pct", 100 * r$median_frac, "median shared-read fraction (%), Ks <= 0.05, 6 Salmon runs")
v <- fread("results/integration/ap110/ap110_shared_reads_sensitivity.tsv")
rng("ap110_coexpr_rho_frac_le_0.10", v[measure == "coexpression_r", rho_frac_le_0.10], "family rho, co-expression vs Ks, pairs with shared reads <= 10%")
rng("ap110_organ_rho_frac_le_0.10", v[measure == "organ_bias_difference", rho_frac_le_0.10], "family rho, organ-bias difference vs Ks, pairs with shared reads <= 10%")
## Duplicate classes (Results paragraph 43): category shares from the SD x category Fisher tests (all tested genes) and
## observed / chance-expected shares (sd_class_observed_expected.tsv), as percentages
one <- function(id, x, def) { stopifnot(length(x) == 1, !is.na(x))
  rows[[length(rows) + 1]] <<- data.table(id = id, value = x, n_values = 1L, definition = def) }
fs <- fread("results/integration/sd_category_fisher.tsv")
for (ct in c("conserved", "not_coex")) {
  r <- fs[sd_class == "shared_SD" & coex_category == ct]
  one(paste0("sd_spruce_shared_", ct, "_pct"), 100 * r$rate_sd, paste("% of Norway spruce shared SDs in", ct, "(tested genes)"))
  one(paste0("sd_spruce_nonSD_", ct, "_pct"), 100 * r$rate_nonsd, paste("% of Norway spruce non-duplicate genes in", ct))
}
oe <- fread("results/integration/sd_class_observed_expected.tsv")[category == "conserved"]
for (i in seq_len(nrow(oe))) {
  one(sprintf("oe_%s_%s_conserved_obs_pct", oe$species[i], oe$sd_class[i]), 100 * oe$observed[i],
      paste("observed % conserved,", oe$species[i], oe$sd_class[i], "(genes tested in all four comparisons)"))
  one(sprintf("oe_%s_%s_conserved_exp_pct", oe$species[i], oe$sd_class[i]), 100 * oe$expected[i],
      paste("chance-expected % conserved,", oe$species[i], oe$sd_class[i], "(family-preserving null)"))
}
cls <- fread("results/integration/sd_gene_classes.tsv")
for (sp in c("spruce", "pine")) one(paste0("sd_", sp, "_shared_block_genes"), cls[species == sp & sd_class == "shared_SD", .N],
                                     paste("shared segmental-duplicate genes (every gene of a duplicated block),", sp))
## Genome-wide PAV (Results 52) and the threshold-sensitivity range of the shared-SD not_coex OR (Table S11)
pc <- fread("results/integration/pav_genome_wide/pav_checks.tsv")
one("pav_trees", as.numeric(pc[check == "trees >= 5x (MQ10)", value]), "Norway spruce trees >= 5x (MQ10) in the PAV analysis")
ps <- fread("results/integration/pav_genome_wide/pav_set_counts.tsv")
one("pav_complete_n", ps[set == "PAV_complete", N], "complete-deletion PAV genes"); one("pav_partial_n", ps[set == "PAV_partial", N], "partial-deletion PAV genes")
pf <- fread("results/integration/pav_genome_wide/pav_category_fisher.tsv")
one("pav_complete_conserved_pct", pf[pav_set == "complete" & category == "conserved", pct_pav_in_cat], "% complete deletions among conserved genes")
one("pav_complete_other_pct", pf[pav_set == "complete" & category == "conserved", pct_pav_other], "% complete deletions among non-conserved genes")
rng("pav_partial_padj", pf[pav_set == "partial", padj], "BH-adjusted P of the five partial-deletion category tests")
ts <- fread("results/integration/threshold_sensitivity.tsv")
rng("threshold_sharedSD_OR_not_coex", ts$sharedSD_OR_not_coex, "shared-SD not_coex OR across the Table S11 cut-off settings")
## Methods (Brant test): the largest Brant P among the Model A/B terms for which proportional odds is rejected (degree,
## expression, both duplication classes) - the bound quoted for them
icm <- fread("results/integration/integrative_conservation_model.tsv")
one("brant_rejected_terms_max_p", icm[term %in% c("zdeg", "zexpr", "shared_SD", "spruce_SD"), max(brant_PO_p)],
    "largest Brant P over Model A/B degree, expression, shared and lineage-specific duplication terms")
## Dating of shared segmental duplications (sd_ks_dating.py, all pairs): shares of usable HOGs
kd <- fread("results/integration/sd_ks_dating_summary.tsv"); kv <- function(m) as.numeric(kd[metric == m, value])
one("ks_dating_pct_both_post_split", 100 * kv("both_below_split") / kv("hogs_usable"), "% of usable shared HOGs post-dating the split in both species")
one("ks_dating_pct_neither_post_split", 100 * kv("neither_below_split") / kv("hogs_usable"), "% of usable shared HOGs pre-dating the split in both species")
## Selection 1:1-pair test (stress_selection_enrichment.R): genes with both XP-EHH and iHS signals in the pair universe
se <- fread("results/integration/selection_category_enrichment.tsv")
one("selection_pair_test_both_n", se[grepl("both signals", signal), sum(n_sig)],
    "both-signal spruce genes in the 1:1-pair selection test (sum over the five categories)")
out <- rbindlist(rows)[, value := signif(value, 6)]
fwrite(out, "results/integration/revision_headline_values.tsv", sep = "\t")
print(out[, .(id, value = round(value, 3), n_values)])
