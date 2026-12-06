#!/usr/bin/env Rscript
## build_gene_coexpression.R - per-gene cross-species co-expression category and conservation breadth.
## One row per TESTED gene (ComPlEx node in >= 1 comparison; universes/testable_genes_<sp>.tsv).
##
## Present set of a gene = the stress-tissue comparisons in which it has >= 1 co-expressolog (ComPlEx Max FDR < 0.05; the
## *_present flags of weighted_gene_pairs.tsv) with ANY partner. Score per comparison = the largest -log10 MaxpVal over the
## gene's co-expressologs in that comparison (0 if none); summed_score = sum over the four comparisons.
##   breadth          = number of comparisons in the present set (0-4)
##   category         = conserved (all four) | cold_specific (cold comparisons only) | drought_specific (drought only) |
##                      multi_tissue (both stresses, not all four) | not_coex (tested, empty present set)
##   category_csum10  = as category, but "conserved" also requires summed_score >= 10 (for comparison only;
##                      the run uses NO summed-score rule, i.e. column category)
##   n_partners_<c>   = other-species genes of the gene's orthogroup that are nodes of comparison c while the gene is a node
##                      (the pairs ComPlEx tested); n_partners_max / n_partners_mean (over comparisons with >= 1 partner);
##                      n_comparisons_tested (comparisons with >= 1 tested partner)
## Pair-level analyses on 1:1 pairs keep each pair's own category (integration_backbone_1to1.tsv) and are not changed here.
## Output: results/integration/gene_coexpression_spruce.tsv, gene_coexpression_pine.tsv
suppressPackageStartupMessages(library(data.table))

I <- "results/integration"
CMP <- c("cold_needle", "cold_root", "drought_needle", "drought_root")
base <- function(g) sub("\\.mRNA\\.[0-9]+$", "", gsub('"', "", trimws(g)))
wp <- fread("results/ComPlEx/RData/weighted_gene_pairs.tsv")
# Tested partners (partner-number check): per gene and comparison, the number of other-species genes of its
# 27-species orthogroup that are ComPlEx nodes of that comparison while the gene itself is a node (the pairs ComPlEx tested).
og <- fread("doc/genes_ortholog_categories.tsv", select = c("gene", "species", "Ortholog_Group"))[Ortholog_Group != "No orthogroup"]
og[, gene := base(gene)]
tg <- list(spruce = fread(file.path(I, "universes", "testable_genes_spruce.tsv")),
           pine   = fread(file.path(I, "universes", "testable_genes_pine.tsv")))
partners <- function(sp) {
  me <- if (sp == "spruce") "Picea_abies" else "Pinus_sylvestris"; other <- if (sp == "spruce") "pine" else "spruce"
  oth <- if (sp == "spruce") "Pinus_sylvestris" else "Picea_abies"
  mine <- merge(tg[[sp]], og[species == me, .(gene, og = Ortholog_Group)], by = "gene")
  theirs <- merge(tg[[other]], og[species == oth, .(gene, og = Ortholog_Group)], by = "gene")
  out <- mine[, .(gene)]
  for (c in CMP) {
    n_other <- theirs[get(c) == 1, .N, by = og]
    x <- merge(mine[, .(gene, og, node = get(c))], n_other, by = "og", all.x = TRUE)
    x[is.na(N) | node == 0, N := 0L]
    out <- merge(out, x[, .(gene, N)], by = "gene"); setnames(out, "N", paste0("n_partners_", c))
  }
  out
}

for (sp in c("spruce", "pine")) {
  col <- if (sp == "spruce") "Species1" else "Species2"
  long <- rbindlist(lapply(CMP, function(c) wp[get(paste0(c, "_present")) == 1,
                                                .(gene = base(get(col)), comparison = c, score = get(paste0(c, "_neglog10")))]))
  agg <- long[, .(score = max(score)), by = .(gene, comparison)]
  w <- dcast(agg, gene ~ comparison, value.var = "score", fill = 0)
  for (c in setdiff(CMP, names(w))) w[, (c) := 0]
  tested <- fread(file.path(I, "universes", sprintf("testable_genes_%s.tsv", sp)))[, .(gene)]
  stopifnot(all(w$gene %in% tested$gene))           # a co-expressolog gene is a node by construction
  d <- merge(tested, w, by = "gene", all.x = TRUE)
  for (c in CMP) d[is.na(get(c)), (c) := 0]
  setnames(d, CMP, paste0(CMP, "_score"))
  for (c in CMP) d[, paste0(c, "_present") := as.integer(get(paste0(c, "_score")) > 0 |
                                                            gene %in% agg[comparison == c, gene])]
  d[, breadth := cold_needle_present + cold_root_present + drought_needle_present + drought_root_present]
  d[, summed_score := cold_needle_score + cold_root_score + drought_needle_score + drought_root_score]
  d[, cold := cold_needle_present + cold_root_present > 0]
  d[, drought := drought_needle_present + drought_root_present > 0]
  d[, category := fifelse(breadth == 0, "not_coex",
                  fifelse(breadth == 4, "conserved",
                  fifelse(cold & !drought, "cold_specific",
                  fifelse(drought & !cold, "drought_specific", "multi_tissue"))))]
  d[, category_csum10 := fifelse(category == "conserved" & summed_score < 10, "multi_tissue", category)]
  d[, c("cold", "drought") := NULL]
  pt <- partners(sp)
  d <- merge(d, pt, by = "gene", all.x = TRUE)
  pc <- paste0("n_partners_", CMP)
  d[, n_partners_max := do.call(pmax, .SD), .SDcols = pc]
  d[, n_comparisons_tested := rowSums(.SD > 0), .SDcols = pc]
  d[, n_partners_mean := fifelse(n_comparisons_tested > 0, rowSums(.SD) / n_comparisons_tested, 0), .SDcols = pc]
  stopifnot(!anyNA(d$n_partners_max), all(d$n_comparisons_tested >= 1), all(d$breadth <= d$n_comparisons_tested))
  setcolorder(d, c("gene", "category", "category_csum10", "breadth", "summed_score"))
  stopifnot(!anyDuplicated(d$gene), all(d$breadth %in% 0:4))
  fwrite(d[order(gene)], file.path(I, sprintf("gene_coexpression_%s.tsv", sp)), sep = "\t")
  cat(sprintf("%s: %d tested genes | category: %s | with summed >= 10 rule: %s\n", sp, nrow(d),
              paste(sprintf("%s %d", names(table(d$category)), table(d$category)), collapse = ", "),
              paste(sprintf("%s %d", names(table(d$category_csum10)), table(d$category_csum10)), collapse = ", ")))
}
