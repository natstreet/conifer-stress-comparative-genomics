#!/usr/bin/env Rscript
## ap110_duplicate_divergence.R - (Reviewer 1, comment 1): how does expression of duplicate copies diverge with age
## within a species? Analysis plan: duplicate divergence by age, version 1.
##
## Unit: within-species pair of genes that are both duplicated-block genes of that species (Orthogroups/<sp>_all_in_
## duplicated_blocks_PGset.tsv.gz) and in the same N10 HOG (all pairs, no representative pair). Class = family label
## (results/integration/sd_gene_classes.tsv: shared_SD / lineage_SD; a family-level label that does not by itself date a pair
## before the split). Universe per dataset: pairs where both copies are expressed (maximum condition-mean DESeq2-normalised
## count >= 5); a copy that is not expressed is never counted as "not DE".
## Age: Ks (NG86) per pair from data/duplication/hog_pairs_ks.tsv.gz (copy of spruce_pine_sd/sister_census/hog_pairs_ks.tsv,
## producer sister_census/s1_hog_pairs_ks.py, every within-species pair of the same N10 HOG); Ks missing or > 2 (saturated)
## left out of age analyses only. Cross-check with yn00 Ks (kaks_results.tsv, spruce representative pairs). Placement
## relative to the split: share of pairs with Ks below the median 1:1 spruce-pine dS (results/integration/cross_species_dnds_
## yn00.tsv, dS in (0, 5)); estimators differ (NG86 vs yn00), stated.
## Measures, per dataset (SCN SCR SDN SDR PCN PCR PDN PDR):
##   coexpr    Pearson r of the two copies across all samples (data/expression/<ds>_expression.txt);
##   partition among pairs with >= 1 DE copy (data/DEG_lists/DE_all_<ds>_01_2L2FC.RData), share where only one copy is DE,
##             against the independence expectation 2p(1 - p) / (1 - (1 - p)^2), p = DE share of expressed genes in pairs;
##   organ     per species x stress: |difference between copies in (mean needle - mean root) VST|, pairs expressed in both.
## Family level = median per HOG (share for the 0/1 partition measure; Ks median); family-block bootstrap (1,000 resamples of HOGs) for pair-level estimates.
## Tests: age relation - Spearman at family level, plus pair-level Spearman with bootstrap interval; shared vs lineage -
## Mann-Whitney at family level and lm(measure ~ class + Ks) at family level; BH within each test type across datasets.
## Outputs (results/integration/ap110/): ap110_pairs.tsv, ap110_pair_measures.tsv, ap110_tests.tsv, ap110_by_ks_bin.tsv,
## ap110_universe.tsv. The read-mapping check is a separate step (ap110_shared_reads.py on micro).
## Usage (repo root): Rscript src/ComPlEx/ap110_duplicate_divergence.R
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
set.seed(110)
OUT <- "results/integration/ap110"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PH <- c("No orthogroup", "NA", ""); NB <- 1000
DS <- c("SCN", "SCR", "SDN", "SDR", "PCN", "PCR", "PDN", "PDR")
SPOF <- function(ds) if (startsWith(ds, "S")) "spruce" else "pine"
base <- function(g) sub("\\.mRNA\\.[0-9]+$", "", gsub('"', "", trimws(g)))
gz <- function(f, ...) fread(cmd = paste("gunzip -c", shQuote(f)), ...)

## ── pairs ────────────────────────────────────────────────────────────────────────────────────────────────────────────
cls <- fread("results/integration/sd_gene_classes.tsv")
cat("placeholder census (sd_gene_classes gene / hog):", sum(cls$gene %in% PH | is.na(cls$gene)), sum(cls$hog %in% PH, na.rm = TRUE), "\n")
cls <- cls[sd_class %in% c("shared_SD", "lineage_SD")]
pairs <- cls[, if (.N >= 2) { cb <- combn(sort(gene), 2); .(gene1 = cb[1, ], gene2 = cb[2, ]) }, by = .(species, hog, sd_class)]
ks <- gz("data/duplication/hog_pairs_ks.tsv.gz")
cat("placeholder census (Ks table):", sum(ks$gene1 %in% PH | ks$gene2 %in% PH), "\n")
ks[, species := fifelse(species == "PA", "spruce", "pine")]
ks[, `:=`(g1 = pmin(gene1, gene2), g2 = pmax(gene1, gene2))]
pairs <- merge(pairs, ks[, .(species, gene1 = g1, gene2 = g2, hog_ks = hog, Ks)], by = c("species", "gene1", "gene2"), all.x = TRUE)
stopifnot(all(is.na(pairs$hog_ks) | pairs$hog_ks == pairs$hog))
pairs[, ks_usable := !is.na(Ks) & Ks <= 2]
yk <- fread("kaks_results.tsv")[, .(g1 = pmin(gene1, gene2), g2 = pmax(gene1, gene2), Ks_yn = as.numeric(Ks))]
xk <- merge(pairs[species == "spruce" & ks_usable], yk, by.x = c("gene1", "gene2"), by.y = c("g1", "g2"))
ks_check <- data.table(n_pairs = nrow(xk), spearman = cor(xk$Ks, xk$Ks_yn, method = "spearman", use = "complete.obs"),
                       median_ratio = median(xk$Ks / xk$Ks_yn, na.rm = TRUE))
cat("Ks NG86 vs yn00 (spruce representative pairs):\n"); print(ks_check)
dS <- fread("results/integration/cross_species_dnds_yn00.tsv")[dS > 0 & dS < 5, dS]
split_dS <- median(dS)
pairs[, after_split := ks_usable & Ks < split_dS]
uni <- pairs[, .(n_pairs = .N, n_hogs = uniqueN(hog), n_ks_usable = sum(ks_usable), n_ks_missing = sum(is.na(Ks)),
                 n_ks_saturated = sum(!is.na(Ks) & Ks > 2), share_below_median_1to1_dS = round(mean(after_split[ks_usable]), 4)),
             by = .(species, sd_class)]
uni[, median_1to1_dS := round(split_dS, 4)]
print(uni)

## ── per-dataset measures ─────────────────────────────────────────────────────────────────────────────────────────────
load_ds <- function(ds) {
  e <- new.env(); load(sprintf("data/dds/dds_%s.rda", ds), envir = e); dds <- get(paste0("dds_", ds), e)
  dds <- estimateSizeFactors(dds); v <- all.vars(design(dds)); cond <- colData(dds)[[v]]
  nc <- counts(dds, normalized = TRUE)
  cmax <- apply(sapply(levels(cond), function(l) rowMeans(nc[, cond == l, drop = FALSE])), 1, max)
  x <- fread(sprintf("data/expression/%s_expression.txt", ds)); vst <- as.matrix(x[, -1]); rownames(vst) <- x[[1]]
  e2 <- new.env(); load(sprintf("data/DEG_lists/DE_all_%s_01_2L2FC.RData", ds), envir = e2); de <- get(ls(e2)[1], e2)
  list(expressed = names(cmax)[cmax >= 5], vst = vst, de = unique(base(de)))
}
meas <- list(); dsinfo <- list()
for (ds in DS) {
  sp <- SPOF(ds); L <- load_ds(ds); dsinfo[[ds]] <- L
  p <- pairs[species == sp & gene1 %in% L$expressed & gene2 %in% L$expressed & gene1 %in% rownames(L$vst) & gene2 %in% rownames(L$vst)]
  v1 <- L$vst[p$gene1, , drop = FALSE]; v2 <- L$vst[p$gene2, , drop = FALSE]
  a <- v1 - rowMeans(v1); b <- v2 - rowMeans(v2); r <- rowSums(a * b) / sqrt(rowSums(a^2) * rowSums(b^2))
  d1 <- p$gene1 %in% L$de; d2 <- p$gene2 %in% L$de
  genes <- unique(c(p$gene1, p$gene2)); pde <- mean(genes %in% L$de)
  meas[[ds]] <- data.table(dataset = ds, p[, .(species, hog, sd_class, gene1, gene2, Ks, ks_usable)], coexpr = r,
                           n_de = d1 + d2, p_de_genes = pde)
}
M <- rbindlist(meas)
M[, only_one := fifelse(n_de >= 1, n_de == 1, NA)]
## organ bias: species x stress, pairs expressed in both organ datasets
organ <- rbindlist(lapply(list(c("SCN", "SCR"), c("SDN", "SDR"), c("PCN", "PCR"), c("PDN", "PDR")), function(dd) {
  N <- dsinfo[[dd[1]]]; R <- dsinfo[[dd[2]]]; sp <- SPOF(dd[1])
  nr <- function(g) rowMeans(N$vst[g, , drop = FALSE]) - rowMeans(R$vst[g, , drop = FALSE])
  ok <- function(g) g %in% N$expressed & g %in% R$expressed & g %in% rownames(N$vst) & g %in% rownames(R$vst)
  p <- pairs[species == sp & ok(gene1) & ok(gene2)]
  data.table(dataset = paste0(substr(dd[1], 1, 2), "_organ"), p[, .(species, hog, sd_class, gene1, gene2, Ks, ks_usable)],
             organ_diff = abs(nr(p$gene1) - nr(p$gene2)))
}))

## ── tests ────────────────────────────────────────────────────────────────────────────────────────────────────────────
fam_boot_spearman <- function(d, y) {   # pair-level Spearman with family-block bootstrap interval
  est <- cor(d[[y]], d$Ks, method = "spearman", use = "complete.obs")
  hogs <- unique(d$hog); idx <- split(seq_len(nrow(d)), d$hog)
  bs <- replicate(NB, { s <- unlist(idx[sample(hogs, replace = TRUE)], use.names = FALSE)
    suppressWarnings(cor(d[[y]][s], d$Ks[s], method = "spearman", use = "complete.obs")) })
  c(est, quantile(bs, c(0.025, 0.975), na.rm = TRUE))
}
run_tests <- function(D, y, measure, fsum = median) {   # fsum: family summary (share for a 0/1 measure)
  rbindlist(lapply(split(D, by = "dataset"), function(d) {
    d <- d[!is.na(get(y))]
    fam <- d[, .(m = fsum(get(y)), Ks = median(Ks[ks_usable]), n = .N), by = .(hog, sd_class)]
    fa <- fam[!is.na(Ks)]; da <- d[ks_usable == TRUE]
    st <- suppressWarnings(cor.test(fa$m, fa$Ks, method = "spearman", exact = FALSE))
    pb <- if (nrow(da) > 10) fam_boot_spearman(da, y) else rep(NA_real_, 3)
    sh <- fam[sd_class == "shared_SD", m]; li <- fam[sd_class == "lineage_SD", m]
    mw <- if (length(sh) > 1 && length(li) > 1) wilcox.test(sh, li, exact = FALSE)$p.value else NA_real_
    lmc <- if (length(unique(fa$sd_class)) == 2) summary(lm(m ~ sd_class + Ks, data = fa))$coefficients["sd_classshared_SD", c(1, 4)] else c(NA, NA)
    data.table(measure = measure, dataset = d$dataset[1], species = d$species[1], n_pairs = nrow(d), n_families = nrow(fam),
               n_pairs_ks = nrow(da), n_families_ks = nrow(fa),
               family_spearman_rho = unname(st$estimate), family_spearman_P = st$p.value,
               pair_spearman_rho = pb[1], pair_rho_boot_lo = pb[2], pair_rho_boot_hi = pb[3],
               median_shared_family = median(sh), median_lineage_family = median(li), mannwhitney_P = mw,
               lm_shared_minus_lineage_given_Ks = lmc[1], lm_class_P = lmc[2])
  }))
}
pr <- M[only_one == TRUE | only_one == FALSE]
pr[, only_one_num := as.numeric(only_one)]
tests <- rbind(run_tests(M, "coexpr", "coexpression_r"),
               run_tests(pr, "only_one_num", "partition_only_one_DE", fsum = mean),
               run_tests(organ, "organ_diff", "organ_bias_difference"))
tests[, `:=`(family_spearman_padj = p.adjust(family_spearman_P, "BH"), mannwhitney_padj = p.adjust(mannwhitney_P, "BH"),
             lm_class_padj = p.adjust(lm_class_P, "BH")), by = measure]
## partition against independence, per dataset and class
part <- pr[, .(n_pairs_with_DE = .N, obs_only_one = mean(only_one), p_de = p_de_genes[1]), by = .(dataset, species, sd_class)]
part[, exp_only_one := 2 * p_de * (1 - p_de) / (1 - (1 - p_de)^2)]
## by Ks bin (pair level, descriptive)
KB <- c(0, 0.05, 0.1, 0.2, 0.4, 0.8, 2)
bins <- rbind(M[ks_usable == TRUE, .(measure = "coexpression_r", n = .N, median = median(coexpr), n_families = uniqueN(hog)),
                by = .(dataset, sd_class, ks_bin = cut(Ks, KB, include.lowest = TRUE))],
              pr[ks_usable == TRUE, .(measure = "share_only_one_DE", n = .N, median = mean(only_one), n_families = uniqueN(hog)),
                 by = .(dataset, sd_class, ks_bin = cut(Ks, KB, include.lowest = TRUE))],
              organ[ks_usable == TRUE, .(measure = "organ_bias_difference", n = .N, median = median(organ_diff), n_families = uniqueN(hog)),
                    by = .(dataset, sd_class, ks_bin = cut(Ks, KB, include.lowest = TRUE))])
fwrite(pairs, file.path(OUT, "ap110_pairs.tsv"), sep = "\t")
fwrite(rbind(M[, .(dataset, species, hog, sd_class, gene1, gene2, Ks, ks_usable, coexpr, n_de, only_one)],
             organ[, .(dataset, species, hog, sd_class, gene1, gene2, Ks, ks_usable, organ_diff)], fill = TRUE),
       file.path(OUT, "ap110_pair_measures.tsv"), sep = "\t")
fwrite(tests, file.path(OUT, "ap110_tests.tsv"), sep = "\t")
fwrite(part, file.path(OUT, "ap110_partition_vs_independence.tsv"), sep = "\t")
fwrite(bins[order(measure, dataset, sd_class, ks_bin)], file.path(OUT, "ap110_by_ks_bin.tsv"), sep = "\t")
fwrite(rbind(uni, ks_check, fill = TRUE), file.path(OUT, "ap110_universe.tsv"), sep = "\t")
options(width = 240)
print(tests[, .(measure, dataset, n_pairs, n_families_ks, rho_fam = round(family_spearman_rho, 3), padj = signif(family_spearman_padj, 2),
                rho_pair = round(pair_spearman_rho, 3), lo = round(pair_rho_boot_lo, 3), hi = round(pair_rho_boot_hi, 3),
                sh = round(median_shared_family, 3), li = round(median_lineage_family, 3), mw_padj = signif(mannwhitney_padj, 2),
                lm = round(lm_shared_minus_lineage_given_Ks, 3), lm_padj = signif(lm_class_padj, 2))])
print(part[, .(dataset, sd_class, n_pairs_with_DE, obs = round(obs_only_one, 3), exp = round(exp_only_one, 3))])
