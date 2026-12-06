#!/usr/bin/env Rscript
## no1to1_orphan_vs_expanded.R
## Split the not_coex "no_1to1_ortholog" stress-DE set into true ORPHANS vs EXPANDED_FAMILY, per species,
## using the orthogroups of the 27-species OrthoFinder run (doc/genes_ortholog_categories.tsv, as ComPlEx; a DIFFERENT method from the strict 1:1 backbone (integration_backbone_1to1.tsv) that set the
## no_1to1 flag — so this is an orthogroup-level view, not a re-derivation of the 1:1 flag).
##   ORPHAN          = gene's orthogroup contains ZERO genes of the OTHER species, OR the gene is in no
##                     orthogroup at all (OrthoFinder-unassigned singleton).
##   EXPANDED_FAMILY = orthogroup contains >=1 gene of the other species (an orthologue exists) but the
##                     relationship is non-1:1 (these genes are, by construction, all outside the 1:1 backbone).
suppressPackageStartupMessages(library(data.table))
I       <- Sys.getenv("INTEG_DIR", "results/integration")
OG_FILE <- Sys.getenv("ORTHOGROUPS_TSV", "doc/genes_ortholog_categories.tsv")   # 27-species run orthogroups
strip_tx <- function(x) sub("\\.mRNA\\.[0-9]+$", "", x)   # PA_..._G....mRNA.1 -> PA_..._G....

## ---- OrthoFinder membership (27-species run, as used by ComPlEx): OG -> bare gene, per species ----
og <- fread(OG_FILE, sep = "\t", header = TRUE, quote = "")
og <- og[Ortholog_Group != "No orthogroup", .(Orthogroup = Ortholog_Group, gene = strip_tx(gene), species)]
sp_long <- unique(og[species == "Picea_abies",      .(Orthogroup, gene)], by = c("Orthogroup", "gene"))
pi_long <- unique(og[species == "Pinus_sylvestris", .(Orthogroup, gene)], by = c("Orthogroup", "gene"))
og_has_pine   <- unique(pi_long$Orthogroup)   # orthogroups containing >=1 Pinus gene
og_has_spruce <- unique(sp_long$Orthogroup)   # orthogroups containing >=1 Picea gene
g2og_sp <- unique(sp_long, by = "gene")       # spruce gene -> its OG
g2og_pi <- unique(pi_long, by = "gene")       # pine   gene -> its OG

## ---- classify each species' no_1to1 not_coex set ------------------------------------------------
classify <- function(genes, g2og, og_has_other) {
  d <- merge(data.table(gene = genes), g2og[, .(gene, Orthogroup)], by = "gene", all.x = TRUE)
  d[, class := fifelse(is.na(Orthogroup), "orphan",
                fifelse(Orthogroup %in% og_has_other, "expanded_family", "orphan"))]
  d[]
}
sp_nc <- fread(file.path(I, "not_coex_de_genes.tsv"))[mechanism == "no_1to1_ortholog", pa_gene]
pi_nc <- fread(file.path(I, "not_coex_de_genes_PINE.tsv"))[mechanism == "no_1to1_ortholog", ps_gene]
bb_1to1 <- fread(file.path(I, "integration_backbone_1to1.tsv"))   # consistency gate (no hard-coded counts)
stopifnot(!anyDuplicated(sp_nc), !anyDuplicated(pi_nc), !any(sp_nc %in% bb_1to1$pa_gene), !any(pi_nc %in% bb_1to1$ps_gene))

sp_cls <- classify(sp_nc, g2og_sp, og_has_pine)[,   `:=`(species = "Picea_abies")]
pi_cls <- classify(pi_nc, g2og_pi, og_has_spruce)[, `:=`(species = "Pinus_sylvestris")]

## ---- per-gene output (registrable) --------------------------------------------------------------
by_gene <- rbind(sp_cls[, .(species, gene, orthogroup = fcoalesce(Orthogroup, ""), class)],
                 pi_cls[, .(species, gene, orthogroup = fcoalesce(Orthogroup, ""), class)])
fwrite(by_gene, file.path(I, "no1to1_orphan_expanded_by_gene.tsv"), sep = "\t")

## ---- per-species summary (counts + pct) ---------------------------------------------------------
summ <- by_gene[, .(n = .N), by = .(species, class)]
summ[, total := sum(n), by = species]
summ[, pct := round(100 * n / total, 1)]
setorder(summ, species, -n)
fwrite(summ, file.path(I, "no1to1_orphan_expanded.tsv"), sep = "\t")

cat("no1to1 orphan-vs-expanded split (orthogroup method):\n"); print(summ)
cat(sprintf("\nmatched to an orthogroup: spruce %d/%d, pine %d/%d (unmatched -> orphan/no-OG)\n",
            sum(!is.na(sp_cls$Orthogroup)), nrow(sp_cls),
            sum(!is.na(pi_cls$Orthogroup)), nrow(pi_cls)))
