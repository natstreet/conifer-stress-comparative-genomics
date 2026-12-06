#!/usr/bin/env Rscript
## build_sd_gene_classes.R - segmental-duplicate (SD) gene classes for both species.
##
## Every gene on a species' duplicated-block list (Ahlgren Kalman et al. 2025; Orthogroups/<sp>_all_in_duplicated_blocks_
## PGset.tsv.gz) is classed by its N10 hierarchical orthogroup (HOG):
##   shared_SD  - the HOG has duplicated-block genes in BOTH Norway spruce and Scots pine
##   lineage_SD - the HOG has duplicated-block genes only in this species
## Block genes in no N10 HOG are "block_unclassed": not in a test class and not in the comparison set. The comparison set
## of the SD tests is tested genes in NO duplicated block ("non_SD"). This replaces the earlier classes, which held only the
## two genes of one representative pair per HOG (kaks_results.tsv / pine_sd_gene_class.tsv); those pairs are still used for
## Ks dating and the pair-level analyses.
## Output: results/integration/sd_gene_classes.tsv (species, gene, hog, sd_class) - block genes only.
suppressPackageStartupMessages(library(data.table))

base <- function(g) sub("\\.mRNA\\.[0-9]+$", "", gsub('"', "", trimws(g)))
block <- lapply(c(spruce = "spruce", pine = "pine"), function(sp)
  unique(base(fread(cmd = sprintf("gunzip -c Orthogroups/%s_all_in_duplicated_blocks_PGset.tsv.gz", sp), header = TRUE)[[1]])))
hog <- fread(cmd = "gunzip -c Orthogroups/Phylogenetic_Hierarchical_Orthogroups_N10.tsv.gz",
             select = c("HOG", "Picea_abies", "Pinus_sylvestris"))
long <- rbind(hog[, .(gene = base(unlist(strsplit(Picea_abies, ",")))), by = HOG][, species := "spruce"],
              hog[, .(gene = base(unlist(strsplit(Pinus_sylvestris, ",")))), by = HOG][, species := "pine"])
long <- long[gene != "" & !is.na(gene)]
long[, in_block := (species == "spruce" & gene %in% block$spruce) | (species == "pine" & gene %in% block$pine)]
hs <- long[in_block == TRUE, .(spruce_block = any(species == "spruce"), pine_block = any(species == "pine")), by = HOG]
out <- rbindlist(lapply(c("spruce", "pine"), function(sp) {
  g <- data.table(species = sp, gene = block[[sp]])
  g <- merge(g, unique(long[species == sp, .(gene, hog = HOG)]), by = "gene", all.x = TRUE)
  g <- merge(g, hs, by.x = "hog", by.y = "HOG", all.x = TRUE)
  g[, sd_class := fifelse(is.na(hog), "block_unclassed",
                  fifelse(spruce_block & pine_block, "shared_SD", "lineage_SD"))]
  g[, .(species, gene, hog, sd_class)]
}))
stopifnot(!anyDuplicated(out[, .(species, gene)]))
fwrite(out[order(species, gene)], "results/integration/sd_gene_classes.tsv", sep = "\t")
print(out[, .N, by = .(species, sd_class)][order(species, sd_class)])
