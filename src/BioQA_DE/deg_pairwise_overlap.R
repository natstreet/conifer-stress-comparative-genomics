#!/usr/bin/env Rscript
# deg_pairwise_overlap.R
#
# Pairwise DEG overlap between the four stress-tissue datasets within each species, from the
# deposited DE lists (data/DEG_lists/DE_all_<cond>_01_2L2FC.RData; the same gene sets as
# build_deg_overlap_counts.R and Figure 2a/b). For every pair of datasets: the size of each
# set, the gene-level intersection, the intersection as a fraction of the smaller set, and the
# Jaccard index. Run from the AbioticStressConifers directory.
# Output: results/deg_pairwise_overlap.tsv

DEGL <- "data/DEG_lists"
ld <- function(cond) {
  e <- new.env(); load(file.path(DEGL, paste0("DE_all_", cond, "_01_2L2FC.RData")), envir = e)
  get(ls(e)[grep("DE_all", ls(e))], envir = e)
}
datasets <- c(cold_needle = "CN", cold_root = "CR", drought_needle = "DN", drought_root = "DR")
species  <- c(Picea_abies = "S", Pinus_sylvestris = "P")

rows <- list()
for (sp in names(species)) {
  sets <- lapply(datasets, function(d) unique(ld(paste0(species[[sp]], d))))
  for (pr in combn(names(datasets), 2, simplify = FALSE)) {
    a <- sets[[pr[1]]]; b <- sets[[pr[2]]]; ov <- length(intersect(a, b))
    rows[[length(rows) + 1]] <- data.frame(
      species = sp, set_a = pr[1], set_b = pr[2], n_a = length(a), n_b = length(b),
      overlap = ov, frac_of_smaller = round(ov / min(length(a), length(b)), 4),
      jaccard = round(ov / length(union(a, b)), 4), stringsAsFactors = FALSE)
  }
}
res <- do.call(rbind, rows)
dir.create("results", showWarnings = FALSE, recursive = TRUE)
write.table(res, "results/deg_pairwise_overlap.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote results/deg_pairwise_overlap.tsv\n"); print(res)
