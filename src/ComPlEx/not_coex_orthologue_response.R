#!/usr/bin/env Rscript
## not_coex_orthologue_response.R — what the other species' orthologue does, for stress-responsive
## genes in the not co-expressed (not_coex) category (Reviewer 2.3).
##
## Genes: the not_coex stress-DE sets of not_coex_de_analysis.R (Norway spruce, not_coex_de_genes.tsv)
## and not_coex_de_pine.R (Scots pine, not_coex_de_genes_PINE.tsv), split as in the paper:
##   one_to_one      : has a 1:1 orthologue (has_1to1_orth; counterpart = that orthologue)
##   expanded_family : no 1:1 orthologue but its OrthoFinder orthogroup contains other-species genes
##                     (no1to1_orphan_vs_expanded.R, 27-species run orthogroups; counterparts = those genes)
##   orphan          : no other-species gene in its orthogroup (no counterpart)
## For each gene and each stress x tissue context in which it is DE, with its counterparts in the
## same context:
##   cp_DE_any_point   : >= 1 counterpart DE at any sampling point of that context
##   cp_DE_matched     : >= 1 counterpart DE at a sampling point where the focal gene is DE
##   cp_same_direction : among matched DE counterparts, >= 1 with the same log2FC sign as the focal gene
##   profile_cor_best / profile_cor_median : Pearson correlation of the focal gene's and each
##       counterpart's median-expression trajectory across that stress's stages in that tissue
##       (the Figure 4b statistic, conserved_coexpression_dynamics.R); best and median over counterparts.
## DE per point: per_point_de_calls.tsv.gz (padj < 0.01 and |log2FC| >= 2, as Figure S2 / Table S3).
## Outputs: results/integration/not_coex_orthologue_response_by_gene.tsv
##          results/integration/not_coex_orthologue_response_summary.tsv
## Run from AbioticStressConifers/.
suppressPackageStartupMessages(library(data.table))
I <- "results/integration"
EXPR <- "data/expression/expr_median"
base <- function(g) sub("\\.mRNA\\.[0-9]+$", "", g)

STAGES <- list(
  drought = c("FC80", "FC60", "FC40", "FC30", "FC30d7", "Collapsed", "Collapsed2d", "Rehydrated"),
  cold    = c("20C_0h", "5C_6h", "5C_24h", "5C_3d", "5C_10d", "neg5C_6h", "neg5C_24h", "neg5C_3d", "neg5C_10d"))
CTX <- data.table(context = c("cold_needle", "cold_root", "drought_needle", "drought_root"),
                  stress = c("cold", "cold", "drought", "drought"), tissue = c("N", "R", "N", "R"),
                  spref = c("SC", "SC", "SD", "SD"), ppref = c("PC", "PC", "PD", "PD"))
read_med <- function(f) {
  m <- read.table(f, header = TRUE, row.names = NULL, sep = "\t", check.names = FALSE)
  rownames(m) <- m[["Genes"]]; m[, -1]
}
MED <- list(SC = read_med(file.path(EXPR, "SCmed_expression.txt")), SD = read_med(file.path(EXPR, "SDmed_expression.txt")),
            PC = read_med(file.path(EXPR, "PCmed_expression.txt")), PD = read_med(file.path(EXPR, "PDmed_expression.txt")))
traj <- function(pref, gene, stages, tissue) {
  mat <- MED[[pref]]; cols <- paste0(pref, "_", stages, "_", tissue)
  if (!gene %in% rownames(mat)) return(rep(NA_real_, length(stages)))
  suppressWarnings(as.numeric(mat[gene, cols]))
}
prof_cor <- function(s, p) {
  if (sum(!is.na(s)) < 4 || sum(!is.na(p)) < 4 || sd(s, na.rm = TRUE) == 0 || sd(p, na.rm = TRUE) == 0) return(NA_real_)
  suppressWarnings(cor(s, p, method = "pearson", use = "complete.obs"))
}

pp <- fread(cmd = "gzip -dc results/integration/joint_de/per_point_de_calls.tsv.gz")
pp[, de := !is.na(padj) & padj < 0.01 & !is.na(log2FoldChange) & abs(log2FoldChange) >= 2]
de_pts <- pp[de == TRUE, .(context, species, gene, point, lfc = log2FoldChange)]

# orthogroups of the 27-species OrthoFinder run (as ComPlEx and the orphan / expanded split)
og_long <- fread("doc/genes_ortholog_categories.tsv", sep = "\t", header = TRUE, quote = "")[
  species %in% c("Picea_abies", "Pinus_sylvestris") & Ortholog_Group != "No orthogroup",
  .(og = Ortholog_Group, gene = base(gene), sp = species)]
split_cls <- fread(file.path(I, "no1to1_orphan_expanded_by_gene.tsv"))

focal <- list(
  spruce = fread(file.path(I, "not_coex_de_genes.tsv"))[, .(gene = pa_gene, one2one = has_1to1_orth, orth = ps_gene_orth,
                  cold_needle_DE, cold_root_DE, drought_needle_DE, drought_root_DE)],
  pine   = fread(file.path(I, "not_coex_de_genes_PINE.tsv"))[, .(gene = ps_gene, one2one = has_1to1_orth, orth = pa_gene_orth,
                  cold_needle_DE, cold_root_DE, drought_needle_DE, drought_root_DE)])
other <- c(spruce = "pine", pine = "spruce"); spname <- c(spruce = "Picea_abies", pine = "Pinus_sylvestris")

rows <- list()
for (s in names(focal)) {
  f <- focal[[s]]
  f <- merge(f, split_cls[species == spname[[s]], .(gene, split = class)], by = "gene", all.x = TRUE)
  f[, class := fifelse(one2one, "one_to_one", fifelse(split == "expanded_family", "expanded_family", "orphan"))]
  stopifnot(!anyNA(f$class))
  mem <- og_long[sp == spname[[other[[s]]]]]
  gog <- og_long[sp == spname[[s]], .(gene, og)]
  for (i in seq_len(nrow(f))) {
    g <- f$gene[i]
    cps <- switch(f$class[i], one_to_one = f$orth[i], orphan = character(0),
                  expanded_family = mem[og %in% gog[gene == g, og], gene])
    for (cx in CTX$context) {
      if (!isTRUE(f[[paste0(cx, "_DE")]][i])) next
      ci <- CTX[context == cx]
      fpts <- de_pts[context == cx & species == s & gene == g]
      cpd  <- de_pts[context == cx & species == other[[s]] & gene %in% cps]
      m <- merge(fpts[, .(point, flfc = lfc)], cpd[, .(point, clfc = lfc)], by = "point")
      sp_pref <- if (s == "spruce") ci$spref else ci$ppref; op_pref <- if (s == "spruce") ci$ppref else ci$spref
      ft <- traj(sp_pref, g, STAGES[[ci$stress]], ci$tissue)
      cors <- vapply(cps, function(cg) prof_cor(ft, traj(op_pref, cg, STAGES[[ci$stress]], ci$tissue)), numeric(1))
      rows[[length(rows) + 1]] <- data.table(
        species = s, gene = g, context = cx, class = f$class[i], n_counterparts = length(cps),
        focal_DE_points = nrow(fpts), cp_DE_any_point = nrow(cpd) > 0, cp_DE_matched = nrow(m) > 0,
        cp_same_direction = nrow(m) > 0 && any(sign(m$flfc) == sign(m$clfc)),
        profile_cor_best = if (any(!is.na(cors))) round(max(cors, na.rm = TRUE), 4) else NA_real_,
        profile_cor_median = if (any(!is.na(cors))) round(median(cors, na.rm = TRUE), 4) else NA_real_)
    }
  }
}
by_gene <- rbindlist(rows)
fwrite(by_gene, file.path(I, "not_coex_orthologue_response_by_gene.tsv"), sep = "\t")
summ <- by_gene[, .(gene_context_rows = .N, genes = uniqueN(gene),
                    with_counterpart = sum(n_counterparts > 0),
                    cp_DE_any_point = sum(cp_DE_any_point), cp_DE_matched = sum(cp_DE_matched),
                    cp_same_direction = sum(cp_same_direction),
                    median_profile_cor_best = round(median(profile_cor_best, na.rm = TRUE), 4),
                    median_profile_cor_median = round(median(profile_cor_median, na.rm = TRUE), 4),
                    n_with_profile_cor = sum(!is.na(profile_cor_best))), by = .(species, class)][order(species, class)]
f <- file.path(I, "not_coex_orthologue_response_summary.tsv")
writeLines(c("# Counts are gene x context rows (a gene DE in two contexts counts twice); 'genes' = distinct genes.",
             "# DE: padj < 0.01 and |log2FC| >= 2 at a sampling point; profile correlation = Figure 4b statistic."), f)
fwrite(summ, f, sep = "\t", append = TRUE, col.names = TRUE)
print(summ)

## Reference for the same-direction share: strict 1:1 pairs whose PAIR category is conserved (integration_backbone_1to1.tsv),
## with the rule used above (DE at a sampling point = padj < 0.01 and |log2FC| >= 2; matched = both genes DE at the same
## point; same direction = >= 1 matched point with the same log2FC sign). Unit as above: pair x context with >= 1 matched
## point (symmetric for a 1:1 pair); the point-level count (pair x context x matched point) is given as well.
cons <- fread(file.path(I, "integration_backbone_1to1.tsv"))[coex_category == "conserved", .(pa_gene = base(pa_gene), ps_gene = base(ps_gene))]
ref <- rbindlist(lapply(CTX$context, function(cx) {
  m <- merge(merge(cons, de_pts[context == cx & species == "spruce", .(pa_gene = gene, point, slfc = lfc)], by = "pa_gene"),
             de_pts[context == cx & species == "pine", .(ps_gene = gene, point, plfc = lfc)], by = c("ps_gene", "point"))
  if (nrow(m) == 0) return(NULL)
  m[, .(context = cx, same = any(sign(slfc) == sign(plfc)), n_pts = .N, n_pts_same = sum(sign(slfc) == sign(plfc))), by = .(pa_gene, ps_gene)]
}))
tally <- function(x) x[, .(pair_context_matched = .N, same_direction = sum(same),
                            points_matched = sum(n_pts), points_same_sign = sum(n_pts_same))]
ref_summ <- rbind(ref[, tally(.SD), by = context], cbind(context = "all", tally(ref)))
ref_summ[, `:=`(pct_same_direction = round(100 * same_direction / pair_context_matched, 1),
                pct_points_same_sign = round(100 * points_same_sign / points_matched, 1))]
fwrite(ref_summ, file.path(I, "conserved_1to1_direction_reference.tsv"), sep = "\t")
print(ref_summ)
