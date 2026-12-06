#!/usr/bin/env Rscript
## integrative_models_summary.R - one table of the integrative models of conservation breadth, both species:
## per term the proportional-odds (ordinal) odds ratio, the linear-model coefficient on numeric breadth beside it,
## and the Brant test of proportional odds for EVERY term.
## Inputs: results/integration/integrative_conservation_model.tsv (integrative_conservation_model.R; Norway spruce) and
## results/integration/pine_axis_models.tsv (pine_axis_replication.R; Scots pine).
## Output: results/integration/integrative_models_ordinal_linear.tsv
suppressPackageStartupMessages(library(data.table))
I <- "results/integration"
sp <- fread(file.path(I, "integrative_conservation_model.tsv"))
sp <- sp[, .(species = "spruce", model = fifelse(startsWith(model, "A"), "A (all tested genes)", "B (1:1 pairs, dN/dS)"), term,
             ordinal_OR = odds_ratio, ordinal_ci_lo = ci_lo, ordinal_ci_hi = ci_hi, ordinal_p = p_value,
             linear_beta = lm_std_beta, linear_ci_lo = lm_ci_lo, linear_ci_hi = lm_ci_hi, linear_p = lm_p, brant_PO_p)]
pi <- fread(file.path(I, "pine_axis_models.tsv"))[model != "range_restriction"]
pi <- pi[, .(species = "pine", model = fifelse(startsWith(model, "A"), "A (all tested genes)", "B (1:1 pairs, dN/dS)"), term,
             ordinal_OR = OR, ordinal_ci_lo = ci_lo, ordinal_ci_hi = ci_hi, ordinal_p = p,
             linear_beta = lm_beta, linear_ci_lo = lm_ci_lo, linear_ci_hi = lm_ci_hi, linear_p = lm_p, brant_PO_p)]
LAB <- c(zdeg = "network degree", zexpr = "expression level", zdnds = "dN/dS", zte = "promoter-TE similarity (Jaccard)",
         shared_SD = "shared duplication", spruce_SD = "lineage-specific duplication", pine_SD = "duplication (any duplicated-block gene)",
         pav = "presence-absence variation (genome-wide)", pav_not_scored = "PAV not scored (covariate)")
out <- rbind(sp, pi)
stopifnot(all(out$term %in% names(LAB)))
out[, feature := LAB[term]]
out[, proportional_odds := fifelse(is.na(brant_PO_p), NA_character_, fifelse(brant_PO_p < 0.05, "rejected (P < 0.05)", "not rejected"))]
setcolorder(out, c("species", "model", "term", "feature"))
fwrite(out, file.path(I, "integrative_models_ordinal_linear.tsv"), sep = "\t")
options(width = 200); print(out[, .(species, model, feature, ordinal_OR, linear_beta, brant_PO_p, proportional_odds)])
