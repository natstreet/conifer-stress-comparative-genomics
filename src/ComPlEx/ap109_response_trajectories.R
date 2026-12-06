#!/usr/bin/env Rscript
## ap109_response_trajectories.R - (Reviewer 2, comment 3): do orthologues that look divergent still share a response
## trajectory? Analysis plan: response trajectories, version 1.
##
## Unit: one strict 1:1 pair (results/integration/universes/testable_pairs_1to1.tsv) in one stress x tissue context, tested for
## conserved co-expression in that context (backbone_1to1_testability.tsv flag = 1), both genes in both context expression
## matrices, a non-missing DESeq2 padj at >= 1 matched point in each species, non-constant condition-mean profiles. Excluded
## pairs are counted by reason (ap109_exclusions.tsv), never treated as non-responding.
## DE per point: DESeq2 on the deposited DESeqDataSet, results(dds, name = <level>_vs_<control>, filter = rowMedians of
## normalised counts), as table_s2_de_results.R / Fig. 1. DE = padj < 0.01 and |log2FC| >= 2. Matched points: the condition
## levels in design order (cold: 20C_0h, 5C 6h/24h/3d/10d, neg5C 6h/24h/3d/10d in both species; drought: spruce 80%..Rehydrate
## = pine FC80..Rehydrated, by position).
## Test set: pairs DE at >= 1 point in either species. Subsets: both_shared_point (DE in both at a shared point),
## both_never_same_point, one_species (DE in one species only; the partner must have a non-missing padj at every point where
## its partner is DE, else excluded as partner_padj_missing). One-species pairs are split by the partner's own result at those
## points: partner_sig_below_2fold (padj < 0.01, |log2FC| < 2 at >= 1 of them) vs partner_not_significant.
## Trajectory: condition-mean VST profile (data/expression/<ds>_expression.txt) over all matched points incl. the control.
## r0 = Pearson at lag 0; r+1 / r-1 = Pearson after shifting the pine profile one point later / earlier (n - 1 points; the
## shift runs along the design order, so in cold it crosses from 5C_10d to neg5C_6h - stated, not corrected).
## Classes: shifted = max(r+1, r-1) >= R and exceeds r0 by >= M; else same = r0 >= R; else opposite = r0 <= -R; else none.
## concordant = same + shifted. Main R = 0.6, M = 0.3; sensitivity grid R 0.5/0.6/0.7 x M 0.2/0.3/0.4.
## Null (plan v2): 1,000 permutations per context and set; pine profiles shuffled among the pairs of that set (all responding
## pairs for the test set; within the subset for each subset; one-species pairs within the same DE side AND partner
## significance stratum, also for the pooled one-species row), so the null partner has the same DE status. Empirical one-sided P = (1 + #null >= observed) / 1001; BH over all
## tests in ap109_summary.tsv. Effect = observed - expected (percentage points) and observed / expected.
## Outputs (results/integration/ap109/): de_per_point_<ds>.tsv.gz, ap109_pairs.tsv, ap109_summary.tsv,
## ap109_sensitivity.tsv, ap109_exclusions.tsv.
## Usage (repo root): Rscript src/ComPlEx/ap109_response_trajectories.R
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
set.seed(109)
OUT <- "results/integration/ap109"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
CTX <- list(cold_needle = c("SCN", "PCN"), cold_root = c("SCR", "PCR"), drought_needle = c("SDN", "PDN"), drought_root = c("SDR", "PDR"))
NPERM <- 1000; R0 <- 0.6; M0 <- 0.3; GRID <- CJ(R = c(0.5, 0.6, 0.7), M = c(0.2, 0.3, 0.4))
PH <- c("No orthogroup", "NA", "")

## ── pairs and placeholder census ─────────────────────────────────────────────────────────────────────────────────────
pairs <- fread("results/integration/universes/testable_pairs_1to1.tsv")
flags <- fread("results/integration/universes/backbone_1to1_testability.tsv")
cat("placeholder census (pairs):", sum(pairs$pa_gene %in% PH | is.na(pairs$pa_gene)), sum(pairs$ps_gene %in% PH | is.na(pairs$ps_gene)),
    "| (flags):", sum(flags$pa_gene %in% PH | is.na(flags$pa_gene)), sum(flags$ps_gene %in% PH | is.na(flags$ps_gene)), "\n")
stopifnot(!anyDuplicated(pairs$pa_gene), !anyDuplicated(pairs$ps_gene))   # strict 1:1
pairs <- merge(pairs[, .(pa_gene, ps_gene)], flags[, .(pa_gene, ps_gene, cold_needle, cold_root, drought_needle, drought_root)],
               by = c("pa_gene", "ps_gene"), all.x = TRUE)
stopifnot(!anyNA(pairs$cold_needle))
cat("strict 1:1 testable pairs:", nrow(pairs), "\n")

## ── DE per matched point ─────────────────────────────────────────────────────────────────────────────────────────────
de_points <- function(ds) {
  f <- file.path(OUT, sprintf("de_per_point_%s.tsv.gz", ds))
  e <- new.env(); load(sprintf("data/dds/dds_%s.rda", ds), envir = e); dds <- get(paste0("dds_", ds), e)
  v <- all.vars(design(dds)); lev <- levels(colData(dds)[[v]])
  if (!file.exists(f)) {
    dds <- DESeq(dds, quiet = TRUE); filt <- rowMedians(counts(dds, normalized = TRUE))
    rn <- setdiff(resultsNames(dds), "Intercept")
    stopifnot(length(rn) == length(lev) - 1)
    d <- rbindlist(lapply(seq_along(rn), function(i) { r <- results(dds, name = rn[i], filter = filt)
      data.table(gene = rownames(r), point = i + 1L, contrast = rn[i], log2FC = r$log2FoldChange, padj = r$padj) }))
    fwrite(d, f, sep = "\t")
  }
  list(de = fread(cmd = paste("gunzip -c", shQuote(f))), lev = lev, cond = as.character(colData(dds)[[v]]), samples = colnames(dds))
}
profiles <- function(ds, info) {
  x <- fread(sprintf("data/expression/%s_expression.txt", ds)); g <- x[[1]]; m <- as.matrix(x[, -1])
  cn <- colnames(m); idx <- match(cn, info$samples); if (anyNA(idx)) idx <- match(cn, paste0(ds, info$samples))
  stopifnot(!anyNA(idx))
  cond <- factor(info$cond[idx], levels = info$lev)
  p <- sapply(levels(cond), function(l) rowMeans(m[, cond == l, drop = FALSE])); rownames(p) <- g; p
}

## ── trajectory statistics (vectorised over rows) ─────────────────────────────────────────────────────────────────────
rowcor <- function(A, B) { A <- A - rowMeans(A); B <- B - rowMeans(B)
  rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2)) }
traj <- function(S, P) { n <- ncol(S)
  cbind(r0 = rowcor(S, P), rp1 = rowcor(S[, -n, drop = FALSE], P[, -1, drop = FALSE]), rm1 = rowcor(S[, -1, drop = FALSE], P[, -n, drop = FALSE])) }
classify <- function(r, R, M) { sh <- pmax(r[, "rp1"], r[, "rm1"])
  fifelse(sh >= R & sh - r[, "r0"] >= M, "shifted", fifelse(r[, "r0"] >= R, "same", fifelse(r[, "r0"] <= -R, "opposite", "none"))) }
shares <- function(cl) c(concordant = mean(cl %in% c("same", "shifted")), same = mean(cl == "same"), shifted = mean(cl == "shifted"),
                         opposite = mean(cl == "opposite"), none = mean(cl == "none"))

pair_rows <- list(); sum_rows <- list(); sens_rows <- list(); exc_rows <- list()
for (cx in names(CTX)) {
  sds <- CTX[[cx]][1]; pds <- CTX[[cx]][2]
  sinf <- de_points(sds); pinf <- de_points(pds)
  stopifnot(length(sinf$lev) == length(pinf$lev))
  cat(cx, ": matched points", paste(sinf$lev, pinf$lev, sep = "=", collapse = ", "), "\n")
  SP <- profiles(sds, sinf); PP <- profiles(pds, pinf)
  d <- pairs[get(cx) == 1, .(pa_gene, ps_gene)]
  exc <- c(tested_in_context = nrow(d))
  d <- d[pa_gene %in% rownames(SP) & ps_gene %in% rownames(PP)]; exc["in_both_matrices"] <- nrow(d)
  wide <- function(de, genes, sp) { w <- dcast(de[gene %in% genes], gene ~ point, value.var = c("padj", "log2FC"))
    setnames(w, "gene", sp); w }
  ws <- wide(sinf$de, d$pa_gene, "pa_gene"); wp <- wide(pinf$de, d$ps_gene, "ps_gene")
  pts <- 2:length(sinf$lev)
  pa_s <- as.matrix(ws[match(d$pa_gene, ws$pa_gene), paste0("padj_", pts), with = FALSE])
  lf_s <- as.matrix(ws[match(d$pa_gene, ws$pa_gene), paste0("log2FC_", pts), with = FALSE])
  pa_p <- as.matrix(wp[match(d$ps_gene, wp$ps_gene), paste0("padj_", pts), with = FALSE])
  lf_p <- as.matrix(wp[match(d$ps_gene, wp$ps_gene), paste0("log2FC_", pts), with = FALSE])
  ok <- rowSums(!is.na(pa_s)) > 0 & rowSums(!is.na(pa_p)) > 0
  S <- SP[d$pa_gene, , drop = FALSE]; P <- PP[d$ps_gene, , drop = FALSE]
  ok <- ok & apply(S, 1, sd) > 0 & apply(P, 1, sd) > 0
  exc["padj_and_nonconstant"] <- sum(ok)
  d <- d[ok]; pa_s <- pa_s[ok, , drop = FALSE]; lf_s <- lf_s[ok, , drop = FALSE]; pa_p <- pa_p[ok, , drop = FALSE]
  lf_p <- lf_p[ok, , drop = FALSE]; S <- S[ok, , drop = FALSE]; P <- P[ok, , drop = FALSE]
  des <- !is.na(pa_s) & pa_s < 0.01 & abs(lf_s) >= 2; dep <- !is.na(pa_p) & pa_p < 0.01 & abs(lf_p) >= 2
  ns <- rowSums(des); np <- rowSums(dep); shared <- rowSums(des & dep) > 0
  lab <- fifelse(ns > 0 & np > 0, fifelse(shared, "both_shared_point", "both_never_same_point"),
         fifelse(ns > 0, "one_species_spruce_DE", fifelse(np > 0, "one_species_pine_DE", "not_responding")))
  ## one-species: partner padj must exist at every point where the DE gene is DE; split by the partner's own result there
  exc["DE_in_either_species"] <- sum(lab != "not_responding")
  split <- rep(NA_character_, nrow(d))
  for (i in which(startsWith(lab, "one_species"))) {
    w <- if (lab[i] == "one_species_spruce_DE") des[i, ] else dep[i, ]
    pp <- if (lab[i] == "one_species_spruce_DE") pa_p[i, w] else pa_s[i, w]
    if (anyNA(pp)) { lab[i] <- "excluded_partner_padj_missing"; next }
    split[i] <- if (any(pp < 0.01)) "partner_sig_below_2fold" else "partner_not_significant"
  }
  exc["excluded_partner_padj_missing"] <- sum(lab == "excluded_partner_padj_missing")
  exc_rows[[cx]] <- data.table(context = cx, step = names(exc), n_pairs = unname(exc))
  r <- traj(S, P); cl <- classify(r, R0, M0)
  pair_rows[[cx]] <- data.table(context = cx, d, subset = lab, partner_split = split, n_DE_points_spruce = ns, n_DE_points_pine = np,
                                round(r, 4), class = cl)
  ## sets: (name, members, permutation strata)
  resp <- lab %in% c("both_shared_point", "both_never_same_point", "one_species_spruce_DE", "one_species_pine_DE")
  one <- startsWith(lab, "one_species")
  sets <- list(
    test_set = list(w = resp, strata = rep("all", nrow(d))),
    both_shared_point = list(w = lab == "both_shared_point", strata = rep("all", nrow(d))),
    both_never_same_point = list(w = lab == "both_never_same_point", strata = rep("all", nrow(d))),
    one_species = list(w = one, strata = paste(lab, split)),   # plan v2: DE side x partner significance
    one_species_partner_sig_below_2fold = list(w = one & split %in% "partner_sig_below_2fold", strata = lab),
    one_species_partner_not_significant = list(w = one & split %in% "partner_not_significant", strata = lab))
  for (sn in names(sets)) {
    w <- which(sets[[sn]]$w); if (length(w) < 2) next
    st <- sets[[sn]]$strata[w]; Sw <- S[w, , drop = FALSE]; Pw <- P[w, , drop = FALSE]
    obs_r <- traj(Sw, Pw)
    nullr <- vector("list", NPERM)
    for (b in seq_len(NPERM)) { perm <- seq_along(w)
      for (s in unique(st)) { ii <- which(st == s); perm[ii] <- ii[sample.int(length(ii))] }
      nullr[[b]] <- traj(Sw, Pw[perm, , drop = FALSE]) }
    for (g in seq_len(nrow(GRID))) {
      R <- GRID$R[g]; M <- GRID$M[g]
      o <- shares(classify(obs_r, R, M)); nm <- t(sapply(nullr, function(z) shares(classify(z, R, M))))
      res <- data.table(context = cx, set = sn, R = R, M = M, n_pairs = length(w), class = names(o), observed = unname(o),
                        expected = colMeans(nm), null_lo = apply(nm, 2, quantile, 0.025), null_hi = apply(nm, 2, quantile, 0.975),
                        p_upper = (1 + colSums(nm >= rep(o, each = NPERM))) / (NPERM + 1))
      if (R == R0 && M == M0) sum_rows[[length(sum_rows) + 1]] <- res else sens_rows[[length(sens_rows) + 1]] <- res
    }
  }
}
fin <- function(x) x[, `:=`(diff_pp = round(100 * (observed - expected), 2), ratio = round(observed / expected, 3))]
summ <- fin(rbindlist(sum_rows)); summ[class != "none", padj_BH := p.adjust(p_upper, "BH")]
sens <- fin(rbindlist(c(sens_rows, sum_rows)))[order(context, set, R, M, class)]
fwrite(rbindlist(pair_rows), file.path(OUT, "ap109_pairs.tsv"), sep = "\t")
fwrite(summ, file.path(OUT, "ap109_summary.tsv"), sep = "\t")
fwrite(sens, file.path(OUT, "ap109_sensitivity.tsv"), sep = "\t")
fwrite(rbindlist(exc_rows), file.path(OUT, "ap109_exclusions.tsv"), sep = "\t")
options(width = 220)
print(rbindlist(exc_rows))
print(summ[class %in% c("concordant", "same", "shifted", "opposite"),
           .(context, set, n_pairs, class, obs = round(observed, 3), exp = round(expected, 3), diff_pp, ratio, padj_BH = signif(padj_BH, 2))])
