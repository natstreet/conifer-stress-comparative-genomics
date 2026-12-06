#!/usr/bin/env Rscript
## deg_overlap_size_null.R — orthogroup-size-aware null for the cross-species DEG-orthogroup
## overlap tests (Figure 2c and Supplementary Table S3).
##
## The published tests are hypergeometric: an orthogroup (OG) is "hit" by a species if any of
## its genes is DE, and the shared count is compared with chance assuming every OG is equally
## likely to be hit. OGs with more genes are more likely to be hit by chance, in both species.
## Null here: within each species, the DE genes are reassigned at random among that species'
## testable genes in the same OG-size class (number of that species' genes in the gene's OG:
## 1, 2, 3-4, 5-8, 9-16, >16), preserving the number of DE genes in each class; hit OGs are then
## recomputed in both species and the shared count recorded. B permutations (seed fixed).
## Testable genes: genes mapped to a universe OG that have a test result (non-NA padj) in the
## relevant context(s) in per_point_de_calls.tsv.gz, plus the DE genes themselves.
## Universe and gene-OG map: doc/genes_ortholog_categories.tsv, OGs with >= 1 gene of each species
## (as Figure 2c / Table S3). DE sets: Figure 2c uses the deposited DE lists (DE_all_*), pooled per
## context and overall; Table S3 uses the per-point calls (padj < 0.01, |log2FC| >= 2).
## Output: results/integration/deg_overlap_size_null.tsv
## Env: B (default 1000). Run from AbioticStressConifers/.
suppressPackageStartupMessages(library(data.table))
B <- as.integer(Sys.getenv("B", "1000")); set.seed(20261017)

x  <- fread("doc/genes_ortholog_categories.tsv", quote = "")[Ortholog_Group != "No orthogroup"]   # placeholder, not an OG
sp <- x[species == "Picea_abies"]; pi <- x[species == "Pinus_sylvestris"]
uni <- intersect(unique(sp$Ortholog_Group), unique(pi$Ortholog_Group)); N <- length(uni)
mk <- function(d) {                                   # gene -> OG index, size class (within species)
  d <- d[Ortholog_Group %in% uni]
  d[, og := match(Ortholog_Group, uni)][, size := .N, by = og]
  d[, cls := cut(size, c(0, 1, 2, 4, 8, 16, Inf), labels = c("1", "2", "3-4", "5-8", "9-16", ">16"))]
  d[, .(gene, og, cls)]
}
M <- list(spruce = mk(sp), pine = mk(pi))

pp <- fread(cmd = "gzip -dc results/integration/joint_de/per_point_de_calls.tsv.gz")   # no R.utils needed
pp[, de := !is.na(padj) & padj < 0.01 & !is.na(log2FoldChange) & abs(log2FoldChange) >= 2]
ld <- function(tag) { e <- new.env(); load(sprintf("data/DEG_lists/DE_all_%s_01_2L2FC.RData", tag), envir = e)
                      get(ls(e)[grep("DE_all", ls(e))], envir = e) }

## one test: de/pool gene vectors per species -> observed, null distribution
run_test <- function(de_s, pool_s, de_p, pool_p) {
  prep <- function(de, pool, m) {
    g <- m[gene %in% union(pool, de)]
    list(og = g$og, cls = g$cls, isde = g$gene %in% de)
  }
  S <- prep(de_s, pool_s, M$spruce); P <- prep(de_p, pool_p, M$pine)
  hit <- function(og) { h <- logical(N); h[og] <- TRUE; h }
  obs_s <- hit(S$og[S$isde]); obs_p <- hit(P$og[P$isde])
  ss <- sum(obs_s); pps <- sum(obs_p); obs <- sum(obs_s & obs_p)
  perm_hit <- function(Z) {                           # reassign DE within size classes
    idx <- unlist(lapply(split(seq_along(Z$cls), Z$cls), function(ix) {
      k <- sum(Z$isde[ix]); if (k == 0) integer(0) else ix[sample.int(length(ix), k)] }))
    hit(Z$og[idx])
  }
  nul <- vapply(seq_len(B), function(b) sum(perm_hit(S) & perm_hit(P)), numeric(1))
  data.table(spruce_DEG_OGs = ss, pine_DEG_OGs = pps, shared = obs,
             hypergeom_P = phyper(obs - 1, pps, N - pps, ss, lower.tail = FALSE),
             null_expected = round(mean(nul), 2), null_sd = round(sd(nul), 2),
             obs_over_exp = round(obs / mean(nul), 3), hypergeom_expected = round(ss * pps / N, 2),
             empirical_P = (1 + sum(nul >= obs)) / (B + 1),
             null_mean_hit_spruce = NA_real_, B = B)
}

out <- list()
## Figure 2c: pooled per context and overall (DE_all lists)
groups <- list(cold_needle = c("CN"), cold_root = c("CR"), drought_needle = c("DN"), drought_root = c("DR"),
               overall = c("CN", "CR", "DN", "DR"))
ctx_of <- c(CN = "cold_needle", CR = "cold_root", DN = "drought_needle", DR = "drought_root")
for (g in names(groups)) {
  message(">> fig2c ", g)
  cx <- ctx_of[groups[[g]]]
  de_s <- unique(unlist(lapply(paste0("S", groups[[g]]), ld))); de_p <- unique(unlist(lapply(paste0("P", groups[[g]]), ld)))
  pool_s <- unique(pp[species == "spruce" & context %in% cx & !is.na(padj), gene])
  pool_p <- unique(pp[species == "pine"   & context %in% cx & !is.na(padj), gene])
  out[[length(out) + 1]] <- cbind(data.table(test = "fig2c", context = g, point = "pooled"),
                                  run_test(de_s, pool_s, de_p, pool_p))
}
## Supplementary Table S3: matched sampling points (per-point calls)
pts <- unique(pp[, .(context, point)])
for (i in seq_len(nrow(pts))) {
  cx <- pts$context[i]; pt <- pts$point[i]; message(">> S3 ", cx, " ", pt)
  a <- pp[context == cx & point == pt]
  out[[length(out) + 1]] <- cbind(data.table(test = "tableS3", context = cx, point = pt),
    run_test(a[species == "spruce" & de == TRUE, gene], a[species == "spruce" & !is.na(padj), gene],
             a[species == "pine" & de == TRUE, gene],   a[species == "pine" & !is.na(padj), gene]))
}
res <- rbindlist(out)[, null_mean_hit_spruce := NULL]
res[, hypergeom_P := signif(hypergeom_P, 3)]
f <- "results/integration/deg_overlap_size_null.tsv"
writeLines(c("# Size-aware null: DE genes reassigned within orthogroup-size classes (that species' genes per OG:",
             "# 1, 2, 3-4, 5-8, 9-16, >16) among testable genes; empirical_P = (1 + #null >= observed) / (B + 1)."), f)
fwrite(res, f, sep = "\t", append = TRUE, col.names = TRUE)
print(res[, .(test, context, point, shared, hypergeom_expected, null_expected, obs_over_exp, empirical_P)])
