#!/usr/bin/env Rscript
## sd_breadth_by_class.R - share of genes at each co-expression conservation breadth (0-4) per duplicate class, both species
## (duplication is reported from the category tests plus this table).
## Inputs: results/integration/gene_coexpression_<species>.tsv (build_gene_coexpression.R: breadth),
## results/integration/sd_gene_classes.tsv. Universe = tested genes; classes shared_SD, lineage_SD, non_SD (no
## duplicated block); block_unclassed genes are left out.
## Output: results/integration/sd_breadth_by_class.tsv (species, sd_class, breadth, N, frac_of_class)
suppressPackageStartupMessages(library(data.table))
I <- "results/integration"
cls <- fread(file.path(I, "sd_gene_classes.tsv"))
out <- rbindlist(lapply(c("spruce", "pine"), function(sp) {
  g <- fread(file.path(I, sprintf("gene_coexpression_%s.tsv", sp)))[, .(gene, breadth)]
  g <- merge(g, cls[species == sp, .(gene, sd_class)], by = "gene", all.x = TRUE)
  g[is.na(sd_class), sd_class := "non_SD"]
  g <- g[sd_class != "block_unclassed"]
  b <- g[, .N, by = .(sd_class, breadth)][, frac_of_class := round(N / sum(N), 4), by = sd_class]
  b[, species := sp][order(sd_class, breadth)]
}))
setcolorder(out, c("species", "sd_class", "breadth", "N", "frac_of_class"))
fwrite(out, file.path(I, "sd_breadth_by_class.tsv"), sep = "\t")
print(dcast(out, species + sd_class ~ breadth, value.var = "frac_of_class"))
