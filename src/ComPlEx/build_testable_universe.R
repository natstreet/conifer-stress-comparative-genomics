#!/usr/bin/env Rscript
## build_testable_universe.R - genes that ComPlEx could test for a co-expressolog, per comparison and species.
##
## A gene can only receive a co-expression category (conserved / tissue- / stress-specific / not_coex) if it was a node of
## the ComPlEx network of that comparison. ComPlEx (complex_py.py) keeps a gene as a node when
##   (1) it passes the expression filter on its own matrix (>= 2 samples with VST >= 1, non-zero variance; load_expr), and
##   (2) its 27-species orthogroup contains a gene of the other species that passes the same filter on the other species'
##       matrix of the SAME comparison (build_ortho + "Filter expression to genes with orthologs").
## "No orthogroup" is a placeholder for unassigned genes, not an orthogroup; it is removed before any join.
## Every other gene lands in not_coex by construction, so tests over co-expression categories use only these genes
## ("report the corrected result").
##
## The node sets are derived here from the raw inputs and checked against the ComPlEx centrality tables, which list every
## node of each network; the script stops if they differ.
##
## Outputs (results/integration/universes/):
##   testable_genes_spruce.tsv, testable_genes_pine.tsv : gene, cold_needle, cold_root, drought_needle, drought_root (0/1),
##                                                        n_comparisons (1-4). A gene is listed if it is a node in >= 1.
## Run from the AbioticStressConifers/ directory, after the ComPlEx networks (centrality tables) exist.
suppressPackageStartupMessages(library(data.table))

EXPR_DIR <- "data/expression"
OUTDIR   <- "results/integration/universes"
COMP <- list(cold_needle = c("SCN", "PCN"), cold_root = c("SCR", "PCR"),
             drought_needle = c("SDN", "PDN"), drought_root = c("SDR", "PDR"))
base <- function(g) sub("\\.mRNA\\.[0-9]+$", "", gsub('"', "", trimws(g)))

expressed <- function(tag) {
  m <- fread(file.path(EXPR_DIR, paste0(tag, "_expression.txt")))
  x <- as.matrix(m[, -1]); keep <- rowSums(x >= 1) >= 2 & apply(x, 1, sd) > 0
  base(m[[1]][keep])
}

og <- fread("doc/genes_ortholog_categories.tsv", select = c("gene", "species", "Ortholog_Group"))
cat(sprintf("placeholder rows removed: spruce %d, pine %d\n",
            og[species == "Picea_abies" & Ortholog_Group == "No orthogroup", .N],
            og[species == "Pinus_sylvestris" & Ortholog_Group == "No orthogroup", .N]))
og <- og[Ortholog_Group != "No orthogroup" & !is.na(Ortholog_Group) & Ortholog_Group != ""]
og[, gene := base(gene)]
sp_og <- og[species == "Picea_abies"]; ps_og <- og[species == "Pinus_sylvestris"]

nodes <- list(spruce = list(), pine = list())
for (cmp in names(COMP)) {
  s_expr <- expressed(COMP[[cmp]][1]); p_expr <- expressed(COMP[[cmp]][2])
  og_s <- unique(sp_og[gene %in% s_expr, Ortholog_Group]); og_p <- unique(ps_og[gene %in% p_expr, Ortholog_Group])
  nodes$spruce[[cmp]] <- unique(sp_og[gene %in% s_expr & Ortholog_Group %in% og_p, gene])
  nodes$pine[[cmp]]   <- unique(ps_og[gene %in% p_expr & Ortholog_Group %in% og_s, gene])
  for (sp in c("spruce", "pine")) {
    tab <- base(fread(sprintf("results/integration/centrality/centrality_%s_%s.tsv", sp, cmp))[[1]])
    d1 <- setdiff(nodes[[sp]][[cmp]], tab); d2 <- setdiff(tab, nodes[[sp]][[cmp]])
    cat(sprintf("%-15s %-6s nodes %6d | centrality table %6d | differ %d\n", cmp, sp, length(nodes[[sp]][[cmp]]),
                length(tab), length(d1) + length(d2)))
    if (length(d1) + length(d2) > 0) stop("derived ComPlEx node set differs from the centrality table: ", sp, " ", cmp)
  }
}

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
for (sp in c("spruce", "pine")) {
  g <- sort(unique(unlist(nodes[[sp]])))
  dt <- data.table(gene = g)
  for (cmp in names(COMP)) dt[, (cmp) := as.integer(gene %in% nodes[[sp]][[cmp]])]
  dt[, n_comparisons := cold_needle + cold_root + drought_needle + drought_root]
  stopifnot(all(dt$n_comparisons >= 1), !anyDuplicated(dt$gene))
  fwrite(dt, file.path(OUTDIR, sprintf("testable_genes_%s.tsv", sp)), sep = "\t")
  cat(sprintf("%s: %d testable genes (nodes in 1/2/3/4 comparisons: %s)\n", sp, nrow(dt),
              paste(tabulate(dt$n_comparisons, 4), collapse = "/")))
}
