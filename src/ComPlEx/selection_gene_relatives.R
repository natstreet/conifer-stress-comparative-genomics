#!/usr/bin/env Rscript
# PLAN: AP-112 v1
# Counts, for Norway spruce genes with both selection signals (XP-EHH and iHS) and for background genes with neither, the
# Scots pine genes of their orthogroup that could be co-expressolog partners (tested pine genes) and their conserved
# co-expressolog partners, to show whether few partners go with few testable relatives.
# Universe: tested Norway spruce genes (network_degree.tsv). Genes with only one selection signal are in neither group.
# Run from the AbioticStressConifers directory. Output: results/integration/selection_gene_relatives.tsv
suppressPackageStartupMessages(library(data.table))
I <- "results/integration"

U   <- data.table(gene = unique(fread(file.path(I, "network_degree.tsv"))[[1]]))
sel <- fread("data/popgen/selection_xpehh_ihs_genes.tsv", header = FALSE, col.names = c("gene", "sig"))
og  <- fread("doc/genes_ortholog_categories.tsv", select = c("gene", "species", "Ortholog_Group"))
tpi <- fread(file.path(I, "universes/testable_genes_pine.tsv"))[[1]]
wp  <- fread(file.path(I, "../ComPlEx/RData/weighted_gene_pairs.tsv"), select = c("Species1", "Species2"))

# Placeholder census (plan): gene ID columns hold IDs only; Ortholog_Group placeholders are not orthogroups.
stopifnot(all(grepl("^PA_", U$gene)), all(grepl("^PA_", sel$gene)), !anyDuplicated(sel$gene),
          all(grepl("^PS_", tpi)), all(grepl("^PA_", wp$Species1)))
ph <- og[is.na(Ortholog_Group) | Ortholog_Group %in% c("", "No orthogroup", "-", "NA", "unassigned"), .N, by = Ortholog_Group]
cat("Ortholog_Group placeholders (genes get 0 relatives, not joined):\n"); print(ph)
og <- og[!(is.na(Ortholog_Group) | Ortholog_Group %in% c("", "No orthogroup", "-", "NA", "unassigned"))]
stopifnot(all(grepl("^OG[0-9]+$", og$Ortholog_Group)), !anyDuplicated(og[species == "Picea_abies", gene]))
cat(sprintf("selection sig values: %s\n", paste(names(table(sel$sig)), table(sel$sig), sep = "=", collapse = ", ")))

U[, group := fifelse(gene %in% sel[sig == "xpehh,ihs", gene], "both_signals",
              fifelse(gene %in% sel$gene, "one_signal", "background"))]
U <- U[group != "one_signal"]

rel <- og[species == "Pinus_sylvestris" & gene %in% tpi, .(n_relatives = uniqueN(gene)), by = Ortholog_Group]
U <- merge(U, og[species == "Picea_abies", .(gene, Ortholog_Group)], by = "gene", all.x = TRUE)
U <- merge(U, rel, by = "Ortholog_Group", all.x = TRUE)
U[is.na(n_relatives), n_relatives := 0L]
U <- merge(U, wp[, .(n_partners = .N), by = .(gene = Species1)], by = "gene", all.x = TRUE)
U[is.na(n_partners), n_partners := 0L]
stopifnot(!anyDuplicated(U$gene))

out <- U[, .(n = .N, median_relatives = median(n_relatives), pct_single_relative = 100 * mean(n_relatives == 1),
             pct_no_relative = 100 * mean(n_relatives == 0), median_partners = median(n_partners)), keyby = group]
fwrite(out, file.path(I, "selection_gene_relatives.tsv"), sep = "\t")
print(out)
