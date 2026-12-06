#!/usr/bin/env Rscript
## per_point_de_calls.R — per-species, per-sampling-point differential expression for every gene.
## The per-species DESeq2 fits behind Figure S2 / Supplementary Table S3 (de_by_timepoint() in
## figureS2_timing_deg_fraction.R): each deposited dds with its own design (~ sampling point,
## control as reference), results(filter = row median of normalised counts) per non-reference
## point. Scots pine drought points are given the Norway spruce labels (FC60 -> 60%, ...), so the
## two species share point names. Reused by joint_de_1to1.R, joint_de_summed_og.R and
## not_coex_orthologue_response.R so the per-species calls are computed once.
## Output: results/integration/joint_de/per_point_de_calls.tsv.gz
##         (context, species, gene, point, log2FoldChange, padj)
## Run from AbioticStressConifers/.
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(matrixStats) })
DDS <- "data/dds"; OUT <- "results/integration/joint_de"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
pine_drought <- c(FC80 = "80%", FC60 = "60%", FC40 = "40%", FC30 = "30%", FC30d7 = "30%7d",
                  Collapsed = "Collapse", Collapsed2d = "C2d", Rehydrated = "Rehydrate")
runs <- data.table(context = rep(c("cold_needle", "cold_root", "drought_needle", "drought_root"), each = 2),
                   species = rep(c("spruce", "pine"), 4),
                   tag = c("SCN", "PCN", "SCR", "PCR", "SDN", "PDN", "SDR", "PDR"))
res <- rbindlist(lapply(seq_len(nrow(runs)), function(i) {
  r <- runs[i]; message(">> ", r$tag)
  e <- new.env(); load(file.path(DDS, sprintf("dds_%s.rda", r$tag)), e); dds <- get(ls(e)[1], e)
  dds <- DESeq(dds, quiet = TRUE)
  fac <- all.vars(design(dds)); fac <- fac[length(fac)]
  labels <- levels(colData(dds)[[fac]])[-1]
  if (r$species == "pine" && grepl("^drought", r$context)) labels <- unname(pine_drought[labels])
  coefs <- setdiff(resultsNames(dds), "Intercept")
  stopifnot(length(coefs) == length(labels), !anyNA(labels))
  filt <- rowMedians(counts(dds, normalized = TRUE))
  rbindlist(lapply(seq_along(coefs), function(j) {
    x <- results(dds, name = coefs[j], filter = filt)
    data.table(context = r$context, species = r$species, gene = rownames(x), point = labels[j],
               log2FoldChange = x$log2FoldChange, padj = x$padj)
  }))
}))
fwrite(res, file.path(OUT, "per_point_de_calls.tsv.gz"), sep = "\t")
message("wrote ", file.path(OUT, "per_point_de_calls.tsv.gz"), " (", nrow(res), " rows)")
