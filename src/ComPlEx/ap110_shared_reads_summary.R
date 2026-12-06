#!/usr/bin/env Rscript
## ap110_shared_reads_summary.R - read-mapping check of the duplicate-divergence analysis, summary.
## Input: results/integration/ap110/shared_reads/ap110_shared_reads_<run>.tsv.gz (ap110_shared_reads.py on micro: per pair, reads
## summed over the run's samples in equivalence classes with a target of copy 1 / copy 2 / both), ap110_pairs.tsv,
## ap110_pair_measures.tsv. Per gene: shared fraction = shared / its own total; per pair: the larger of the two (the copy whose
## quantification is most exposed). Pairs with fewer than 100 reads on either copy are left out (fraction not estimable).
## Reports, per run and Ks bin: pairs, median and 90th percentile of the pair fraction, share of pairs above 0.10 and 0.50.
## Sensitivity: for each duplicate-divergence measure, family-level Spearman on Ks with all pairs vs without pairs whose fraction > 0.10 (the
## matching run per dataset: spruce runs by stress x organ; pine runs by stress, both organs; organ measures use the larger
## fraction over the runs involved). Shared reads make two copies look alike, so they can create or hide an age trend.
## Outputs: results/integration/ap110/ap110_shared_reads_by_ks.tsv, ap110_shared_reads_sensitivity.tsv
suppressPackageStartupMessages(library(data.table))
D <- "results/integration/ap110"
f <- list.files(file.path(D, "shared_reads"), pattern = "^ap110_shared_reads_.*\\.tsv\\.gz$", full.names = TRUE)
stopifnot(length(f) == 6)
sr <- rbindlist(lapply(f, function(x) fread(cmd = paste("gunzip -c", shQuote(x)))))
pairs <- fread(file.path(D, "ap110_pairs.tsv"))
sr <- merge(sr, pairs[, .(species, gene1, gene2, hog, sd_class, Ks, ks_usable)], by = c("species", "gene1", "gene2"))
sr <- sr[total1 >= 100 & total2 >= 100]
sr[, frac := pmax(shared / total1, shared / total2)]
KB <- c(0, 0.05, 0.1, 0.2, 0.4, 0.8, 2)
byks <- sr[ks_usable == TRUE, .(n_pairs = .N, median_frac = round(median(frac), 4), p90_frac = round(quantile(frac, 0.9), 4),
                                share_gt_0.10 = round(mean(frac > 0.10), 4), share_gt_0.50 = round(mean(frac > 0.50), 4)),
           by = .(run, species, ks_bin = cut(Ks, KB, include.lowest = TRUE))][order(run, ks_bin)]
RUN <- list(SCN = "spruce_cold_needle", SCR = "spruce_cold_root", SDN = "spruce_drought_needle", SDR = "spruce_drought_root",
            PCN = "pine_cold", PCR = "pine_cold", PDN = "pine_drought", PDR = "pine_drought",
            SC_organ = c("spruce_cold_needle", "spruce_cold_root"), SD_organ = c("spruce_drought_needle", "spruce_drought_root"),
            PC_organ = "pine_cold", PD_organ = "pine_drought")   # organ measures: the larger fraction over the runs used
pm <- fread(file.path(D, "ap110_pair_measures.tsv"))
MEAS <- list(coexpression_r = list(col = "coexpr", f = median), partition_only_one_DE = list(col = "only_one", f = mean),
             organ_bias_difference = list(col = "organ_diff", f = median))
sens <- rbindlist(lapply(names(MEAS), function(mn) rbindlist(lapply(names(RUN), function(ds) {
  y <- MEAS[[mn]]$col; d <- pm[dataset == ds & ks_usable == TRUE & !is.na(get(y))]
  if (nrow(d) == 0) return(NULL)
  fr <- sr[run %in% RUN[[ds]], .(frac = max(frac)), by = .(gene1, gene2)]
  d <- merge(d, fr, by = c("gene1", "gene2"), all.x = TRUE)
  fam <- function(x) { a <- x[, .(m = MEAS[[mn]]$f(as.numeric(get(y))), Ks = median(Ks)), by = hog]
    ct <- suppressWarnings(cor.test(a$m, a$Ks, method = "spearman", exact = FALSE)); c(nrow(x), nrow(a), ct$estimate, ct$p.value) }
  all <- fam(d); keep <- fam(d[!is.na(frac) & frac <= 0.10])
  data.table(measure = mn, dataset = ds, runs = paste(RUN[[ds]], collapse = "+"), n_pairs_all = all[1], n_families_all = all[2],
             rho_all = all[3], P_all = all[4], n_pairs_frac_le_0.10 = keep[1], n_families_frac_le_0.10 = keep[2],
             rho_frac_le_0.10 = keep[3], P_frac_le_0.10 = keep[4], n_pairs_no_fraction = d[is.na(frac), .N],
             max_Ks_kept = d[!is.na(frac) & frac <= 0.10, round(max(Ks), 3)], median_Ks_kept = d[!is.na(frac) & frac <= 0.10, round(median(Ks), 3)],
             median_Ks_all = round(median(d$Ks), 3))
}))))
fwrite(byks, file.path(D, "ap110_shared_reads_by_ks.tsv"), sep = "\t")
fwrite(sens, file.path(D, "ap110_shared_reads_sensitivity.tsv"), sep = "\t")
options(width = 200); print(byks); print(sens[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
