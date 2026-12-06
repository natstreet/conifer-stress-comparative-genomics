#!/usr/bin/env Rscript
# integrative_conservation_model.R
#
# What independently predicts the breadth of cross-species co-expression conservation?
# Instead of the many separate univariate enrichment tests, model conservation breadth
# (the per-gene number of stress-tissue comparisons with a significant conserved
# co-expressolog, 0-4) jointly against the genomic and evolutionary features.
#
# Because sequence-constraint (dN/dS) is defined only for 1:1 orthologs while the
# genome-architecture features (segmental duplication, PAV) are defined on the
# duplicate genes that lack 1:1 orthologs, the two feature sets sit on essentially
# disjoint gene sets and are modelled separately (complementary, not competing):
#   Model A (all tested genes, breadth 0-4): degree, expression, SD status, PAV (198 genes).
#   Model B (1:1 ortholog subset, tested pairs): dN/dS, promoter-TE similarity (Jaccard), degree, expression.
#
# Primary model: proportional-odds ordinal regression (MASS::polr; odds ratios per
# standardised predictor), with the proportional-odds assumption tested (Brant).
# Robustness: standardised linear regression and random-forest permutation importance.
#
# Run from the AbioticStressConifers directory.
# Output: results/integration/integrative_conservation_model.tsv (+ _importance.tsv)

USERLIB <- file.path(Sys.getenv("HOME"), "Library/R/arm64/4.6/library")
if (dir.exists(USERLIB)) .libPaths(c(USERLIB, .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(MASS); library(ranger); library(brant) })

args <- commandArgs(trailingOnly = FALSE)
sp0  <- sub("--file=", "", args[grep("--file=", args)])
PROJ <- normalizePath(file.path(if (length(sp0) > 0) dirname(normalizePath(sp0)) else getwd(), "../.."))
I    <- file.path(PROJ, "results/integration")

# ── Assemble per-gene features ───────────────────────────────────────────────
# Universe: ALL tested genes (ComPlEx nodes in >= 1 comparison), including those with no
# co-expressolog (breadth 0); breadth = number of comparisons with >= 1 co-expressolog with any partner
# (gene_coexpression_spruce.tsv from build_gene_coexpression.R).
d <- fread(file.path(I, "gene_coexpression_spruce.tsv"))[, .(pa_gene = gene, breadth)]
deg <- fread(file.path(I, "network_degree.tsv")); setnames(deg, c("pa_gene", "degree"))
d <- merge(d, deg, by = "pa_gene", all.x = TRUE)
sc <- fread(file.path(PROJ, "data/expression/SC_expression.txt")); setnames(sc, 1, "pa_gene")
sd_ <- fread(file.path(PROJ, "data/expression/SD_expression.txt")); setnames(sd_, 1, "pa_gene")
ex <- merge(sc[, .(pa_gene, e1 = rowMeans(.SD)), .SDcols = setdiff(names(sc), "pa_gene")],
            sd_[, .(pa_gene, e2 = rowMeans(.SD)), .SDcols = setdiff(names(sd_), "pa_gene")], by = "pa_gene", all = TRUE)
ex[, expr := rowMeans(cbind(e1, e2), na.rm = TRUE)]
d <- merge(d, ex[, .(pa_gene, expr)], by = "pa_gene", all.x = TRUE)
# SD classes: every duplicated-block gene by its N10 HOG (sd_gene_classes.tsv); block genes in no HOG are
# "block_unclassed" (neither SD term).
sdg <- fread(file.path(I, "sd_gene_classes.tsv"))[species == "spruce",
  .(pa_gene = gene, sd_class = fifelse(sd_class == "lineage_SD", "spruce_only_SD", sd_class))]
d <- merge(d, sdg, by = "pa_gene", all.x = TRUE); d[is.na(sd_class), sd_class := "none"]
# PAV (genome-wide): pav = 1 for PAV genes (complete or partial) against genes present in all 365
# trees; genes the PAV analysis did not score (not chromosome-anchored, unmappable, absent in > 95%, depth-linked, 0-5%
# absent) are NOT counted as present: they get their own indicator pav_not_scored (a covariate, not interpreted).
pvs <- fread(file.path(I, "pav_genome_wide/pav_gene_calls.tsv"))[, .(pa_gene = gene, set)]
d <- merge(d, pvs, by = "pa_gene", all.x = TRUE)
d[, `:=`(pav = as.integer(set %in% c("PAV_complete", "PAV_partial")),
         pav_not_scored = as.integer(is.na(set) | !set %in% c("PAV_complete", "PAV_partial", "fixed_present")))][, set := NULL]
# dN/dS only for TESTED 1:1 pairs (testable_pairs_1to1.tsv; Methods): a tested spruce gene whose pine partner was not a network
# node in any comparison is not in Model B
tp <- fread(file.path(I, "universes/testable_pairs_1to1.tsv"))[, .(pa_gene, ps_gene)]
yn <- merge(fread(file.path(I, "cross_species_dnds_yn00.tsv"))[dS > 0 & dS < 5 & dNdS < 10, .(pa_gene, ps_gene, dNdS)], tp,
            by = c("pa_gene", "ps_gene"))
yn <- unique(yn[, .(pa_gene, dNdS)], by = "pa_gene")
te <- unique(fread(file.path(I, "cross_species_promoter_te_jaccard.tsv"))[, .(pa_gene, te_jaccard = cross_species_te_jaccard)], by = "pa_gene")
d <- merge(d, yn, by = "pa_gene", all.x = TRUE); d <- merge(d, te, by = "pa_gene", all.x = TRUE)
d <- d[!is.na(degree) & !is.na(expr)]
z <- function(x) as.numeric(scale(x))
d[, `:=`(zdeg = z(degree), zexpr = z(expr),
         shared_SD = as.integer(sd_class == "shared_SD"),
         spruce_SD = as.integer(sd_class == "spruce_only_SD"),
         bf = factor(breadth, levels = sort(unique(breadth)), ordered = TRUE))]   # outcome levels as observed

# ── Fit one model set (ordinal + linear + RF + PO test) ──────────────────────
fit_set <- function(dat, preds, label) {
  dat <- copy(dat)[, bf := droplevels(bf)]      # no empty outcome level in the subset either
  f <- reformulate(preds, "bf")
  po <- polr(f, data = dat, Hess = TRUE)
  ct <- coef(summary(po))
  co <- ct[seq_along(preds), 1]; se <- ct[seq_along(preds), 2]
  or <- data.table(model = label, term = rownames(ct)[seq_along(preds)],
                   odds_ratio = exp(co), ci_lo = exp(co - 1.96 * se), ci_hi = exp(co + 1.96 * se),
                   p_value = pnorm(abs(ct[seq_along(preds), 3]), lower.tail = FALSE) * 2)
  lm1  <- lm(reformulate(preds, "breadth"), data = dat)
  lsum <- summary(lm1)$coefficients
  lci  <- confint(lm1)
  or[, lm_std_beta := round(coef(lm1)[term], 4)]
  or[, lm_ci_lo   := round(lci[term, 1], 4)]
  or[, lm_ci_hi   := round(lci[term, 2], 4)]
  or[, lm_p       := signif(lsum[term, 4], 3)]
  brant_p <- tryCatch({ b <- brant(po); b[rownames(b) %in% preds, "probability"] }, error = function(e) NA)
  or[, brant_PO_p := signif(as.numeric(brant_p[term]), 3)]   # signif, so P < 1e-4 is not printed as 0
  or[, `:=`(odds_ratio = round(odds_ratio, 3), ci_lo = round(ci_lo, 3), ci_hi = round(ci_hi, 3),
            p_value = signif(p_value, 3))]
  # Random-forest permutation importance (regression on numeric breadth). A random forest is stochastic
  # (bootstrap resampling + random feature selection + the importance permutation), so a single fit gives
  # a noisy, seed-dependent importance. We therefore report the MEAN over 100 forests and quantify the
  # run-to-run (Monte Carlo) spread as the SD, plotted as error bars in Figure S6. Two deliberate choices:
  #   * num.trees = 1000 so each forest is closer to converged and the
  #     per-forest Monte Carlo noise is smaller.
  #   * a FIXED, enumerated seed set (1:100) rather than an unseeded/random draw. This is what makes the
  #     result DETERMINISTICALLY REPRODUCIBLE — anyone re-running gets byte-identical importances — while
  #     still exposing the across-run variation. It also means no single "favourable" seed is chosen: the
  #     figure shows the whole ensemble of 100 seeds, not one hand-picked run.
  rf_f <- reformulate(preds, "breadth")
  imp_mat <- vapply(1:100, function(s)
    ranger(rf_f, data = dat, importance = "permutation", num.trees = 1000, seed = s)$variable.importance[preds],
    numeric(length(preds)))
  imp <- data.table(model = label, term = preds,
                    rf_importance_mean = round(rowMeans(imp_mat), 5),
                    rf_importance_sd   = round(apply(imp_mat, 1, sd), 5))
  list(coef = or, imp = imp, n = nrow(dat), lm_r2 = round(summary(lm1)$adj.r.squared, 4))
}

# Model A leaves out block genes in no N10 HOG (block_unclassed): neither SD class nor non-duplicate, as in the Fisher
# tests. Model B has no duplication term and keeps them; z-scores stay over all tested genes.
A <- fit_set(d[sd_class != "block_unclassed"], c("zdeg", "zexpr", "shared_SD", "spruce_SD", "pav", "pav_not_scored"),
             "A: genome-wide (all genes)")
dB <- d[!is.na(dNdS) & !is.na(te_jaccard)]
dB[, `:=`(zdnds = z(dNdS), zte = z(te_jaccard))]
B <- fit_set(dB, c("zdnds", "zte", "zdeg", "zexpr"), "B: 1:1 sequence-constraint")

coefs <- rbind(A$coef, B$coef); imps <- rbind(A$imp, B$imp)
# Share of each SD class at each breadth level (where shared duplicates sit along the breadth axis)
bs <- d[, .N, by = .(breadth, sd_class)][, frac_of_class := round(N / sum(N), 4), by = sd_class][order(sd_class, breadth)]
fwrite(bs, file.path(I, "integrative_breadth_by_sd_class.tsv"), sep = "\t")
fwrite(coefs, file.path(I, "integrative_conservation_model.tsv"), sep = "\t")
fwrite(imps,  file.path(I, "integrative_conservation_model_importance.tsv"), sep = "\t")
cat(sprintf("Model A: n=%d, linear adj R2=%.3f\nModel B: n=%d, linear adj R2=%.3f\n",
            A$n, A$lm_r2, B$n, B$lm_r2))
cat("\n=== Ordinal odds ratios (primary), linear std-beta + Brant PO-test p ===\n")
print(coefs, row.names = FALSE)
cat("\n=== Random-forest permutation importance (mean +/- SD over 100 forests) ===\n")
print(imps[order(model, -rf_importance_mean)], row.names = FALSE)
