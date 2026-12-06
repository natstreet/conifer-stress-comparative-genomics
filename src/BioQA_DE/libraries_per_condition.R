#!/usr/bin/env Rscript
## libraries_per_condition.R — number of sequencing libraries (DESeq2 samples) per condition in each of the eight
## datasets, read from the colData of the deposited DESeqDataSets (the design variable = condition).
## Output: results/libraries_per_condition.tsv (dataset, species, stress, tissue, condition, n_libraries).
## Run from AbioticStressConifers/.
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
tags <- c("SCN", "SCR", "SDN", "SDR", "PCN", "PCR", "PDN", "PDR")
out <- rbindlist(lapply(tags, function(t) {
  e <- new.env(); load(sprintf("data/dds/dds_%s.rda", t), e); dds <- get(ls(e)[1], e)
  fac <- all.vars(design(dds)); fac <- fac[length(fac)]
  x <- as.data.table(table(condition = as.character(colData(dds)[[fac]])))
  x[, `:=`(dataset = t, species = ifelse(substr(t, 1, 1) == "S", "Picea abies", "Pinus sylvestris"),
           stress = ifelse(substr(t, 2, 2) == "C", "cold", "drought"),
           tissue = ifelse(substr(t, 3, 3) == "N", "needle", "root"))]
  x[, .(dataset, species, stress, tissue, condition, n_libraries = N)]
}))
fwrite(out, "results/libraries_per_condition.tsv", sep = "\t")
print(out[, .(conditions = .N, min_n = min(n_libraries), max_n = max(n_libraries), libraries = sum(n_libraries)), by = dataset])
