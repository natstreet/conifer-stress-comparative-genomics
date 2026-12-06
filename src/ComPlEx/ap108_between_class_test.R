#!/usr/bin/env Rscript
## ap108_between_class_test.R - do duplicate classes keep conserved co-expression (or avoid
## "not co-expressed") more often than non-duplicated genes, beyond the chance level each gene's own family size gives it?
## Analysis plan: chance rate of a co-expressolog call, version 3.
##
## Input: results/integration/ap108/family/ap108famsize_gene_chance.tsv (ap108_gene_chance.py: per gene observed
## category and k = draws of the size-only family null giving the category) and results/integration/sd_gene_classes.tsv
## Classes: shared_SD, lineage_SD; reference non-duplicated (no duplicated block); block_unclassed genes excluded.
## Testability: "conserved" needs all four comparisons, so its test uses genes tested in all four; "not co-expressed" uses all
## testable genes.
## Chance per gene = (k + 0.5) / (draws + 1). Primary: glm(observed == category ~ class, offset = logit(chance), binomial),
## per species and category; class coefficients = odds ratios beyond chance relative to non-duplicated genes.
## Uncertainty: 1,000 bootstrap resamples of 27-species orthogroups (genes of an orthogroup together); percentile 95% interval;
## two-sided bootstrap P = 2 x min(share of resamples with log OR <= 0, >= 0), floored at 1/1000; BH over the 8 tests
## (2 categories x 2 contrasts x 2 species). Wald P reported alongside (ignores clustering).
## Check: observed-minus-expected share per class, and its difference from non-duplicated genes, with the same bootstrap;
## and the signal scale (o - c) / (1 - c) (share of the genes not expected by chance that reach the category), class minus
## non-duplicated (the three scales side by side).
## Reading: an interval excluding 1 = the class differs from non-duplicated genes beyond chance; including 1 = this test cannot
## separate the classes (undetermined), not that they are equal.
## Output: results/integration/ap108/family/ap108_between_class_test.tsv
suppressPackageStartupMessages(library(data.table))
set.seed(108)
NB <- 1000; D <- "results/integration/ap108/family"
g <- fread(file.path(D, "ap108famsize_gene_chance.tsv"))
cls <- fread("results/integration/sd_gene_classes.tsv")[, .(species, gene, sd_class)]
g <- merge(g, cls, by = c("species", "gene"), all.x = TRUE)
g[is.na(sd_class), sd_class := "non_SD"]
cat("block_unclassed excluded:", g[sd_class == "block_unclassed", .N], "\n")
g <- g[sd_class != "block_unclassed"]
g[, sd_class := factor(sd_class, levels = c("non_SD", "shared_SD", "lineage_SD"))]

fit <- function(d) {   # returns log OR for shared and lineage, plus obs-exp differences
  m <- suppressWarnings(glm(y ~ sd_class, offset = qlogis(chance), family = binomial, data = d))
  oe <- d[, .(oe = mean(y) - mean(chance_raw), sg = (mean(y) - mean(chance_raw)) / (1 - mean(chance_raw))), by = sd_class]
  sg <- setNames(oe$sg, oe$sd_class); oe <- setNames(oe$oe, oe$sd_class)
  c(coef(m)[c("sd_classshared_SD", "sd_classlineage_SD")],
    oe_shared = oe[["shared_SD"]], oe_lineage = oe[["lineage_SD"]], oe_non = oe[["non_SD"]],
    sg_shared = sg[["shared_SD"]], sg_lineage = sg[["lineage_SD"]], sg_non = sg[["non_SD"]])
}
rows <- list()
for (sp in c("spruce", "pine")) for (ct in c("conserved", "not_coex")) {
  d <- g[species == sp]
  if (ct == "conserved") d <- d[n_tested == 4]
  k <- if (ct == "conserved") d$k_conserved else d$k_not_coex
  d[, `:=`(y = as.integer(observed == ct), chance = (k + 0.5) / (draws + 1), chance_raw = k / draws)]
  m <- glm(y ~ sd_class, offset = qlogis(chance), family = binomial, data = d)
  est <- fit(d)
  ogs <- unique(d$ortholog_group); idx <- split(seq_len(nrow(d)), d$ortholog_group)
  bs <- t(replicate(NB, fit(d[unlist(idx[sample(ogs, replace = TRUE)], use.names = FALSE)])))
  for (cl in c("shared_SD", "lineage_SD")) {
    b <- bs[, paste0("sd_class", cl)]; oe <- paste0("oe_", sub("_SD", "", cl))
    dif <- bs[, oe] - bs[, "oe_non"]; sgk <- sub("oe_", "sg_", oe); sdif <- bs[, sgk] - bs[, "sg_non"]
    rows[[length(rows) + 1]] <- data.table(
      species = sp, category = ct, class = cl, n_class = d[sd_class == cl, .N], n_non_SD = d[sd_class == "non_SD", .N],
      n_orthogroups = length(ogs),
      OR_beyond_chance = exp(est[[paste0("sd_class", cl)]]), OR_lo = exp(quantile(b, 0.025)), OR_hi = exp(quantile(b, 0.975)),
      P_boot = max(2 * min(mean(b <= 0), mean(b >= 0)), 1 / NB), P_wald = summary(m)$coefficients[paste0("sd_class", cl), 4],
      obs_minus_exp_class = est[[oe]], obs_minus_exp_non_SD = est[["oe_non"]],
      diff_vs_non_SD = est[[oe]] - est[["oe_non"]], diff_lo = quantile(dif, 0.025), diff_hi = quantile(dif, 0.975),
      signal_class = est[[sgk]], signal_non_SD = est[["sg_non"]], signal_diff = est[[sgk]] - est[["sg_non"]],
      signal_diff_lo = quantile(sdif, 0.025), signal_diff_hi = quantile(sdif, 0.975))
  }
}
out <- rbindlist(rows)[, P_BH := p.adjust(P_boot, "BH")]
out[, reading := fifelse(OR_lo > 1 | OR_hi < 1, "differs from non-duplicated genes beyond chance",
                         "this test cannot separate the class from non-duplicated genes")]
fwrite(out, file.path(D, "ap108_between_class_test.tsv"), sep = "\t")
options(width = 220)
print(out[, .(species, category, class, n_class, OR = round(OR_beyond_chance, 3), lo = round(OR_lo, 3), hi = round(OR_hi, 3),
              P_boot, P_BH = signif(P_BH, 2), P_wald = signif(P_wald, 2), oe_class = round(obs_minus_exp_class, 4),
              oe_non = round(obs_minus_exp_non_SD, 4), diff = round(diff_vs_non_SD, 4), dlo = round(diff_lo, 4), dhi = round(diff_hi, 4),
              sig = round(signal_class, 3), sig_non = round(signal_non_SD, 3), sdiff = round(signal_diff, 3),
              slo = round(signal_diff_lo, 3), shi = round(signal_diff_hi, 3))])
