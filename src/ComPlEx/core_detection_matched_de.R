#!/usr/bin/env Rscript
# PLAN: AP-113 v1
# Share of the conserved co-expression core (orthogroups with co-expressologs in all four stress-tissue comparisons)
# that a per-timepoint differential-expression comparison detects: a DEG of both species in the orthogroup, in the
# same stress and organ, at the same matched sampling point. Also the looser share with DEGs of both species at any point.
# DEG = padj < 0.01 and |log2FC| >= 2 (as Table S3 and deg_overlap_size_null.R); per-point calls from per_point_de_calls.R.
# Run from the AbioticStressConifers directory. Output: results/integration/core_detection_matched_de.tsv
suppressPackageStartupMessages(library(data.table))
I <- "results/integration"

load("results/ComPlEx/RData/orthogroup_coexpressolog_presence.RData")
pres <- as.data.frame(orthogroup_coexpressolog_presence)
stopifnot(identical(sort(colnames(pres)), sort(c("cold_needle", "cold_root", "drought_needle", "drought_root"))))
core <- rownames(pres)[rowSums(pres) == 4]
stopifnot(all(grepl("^OG[0-9]+$", core)), !anyDuplicated(core))

pp <- fread(cmd = sprintf("gzip -dc %s", file.path(I, "joint_de/per_point_de_calls.tsv.gz")))
og <- fread("doc/genes_ortholog_categories.tsv", select = c("gene", "species", "Ortholog_Group"))
# Placeholder census (plan): Ortholog_Group placeholders are not orthogroups; DEGs without one cannot detect a core OG.
ph <- og[is.na(Ortholog_Group) | Ortholog_Group %in% c("", "No orthogroup", "-", "NA", "unassigned"), .N, by = Ortholog_Group]
cat("Ortholog_Group placeholders (dropped before the join):\n"); print(ph)
og <- og[!(is.na(Ortholog_Group) | Ortholog_Group %in% c("", "No orthogroup", "-", "NA", "unassigned"))]
stopifnot(all(grepl("^OG[0-9]+$", og$Ortholog_Group)), !anyDuplicated(og$gene),
          all(grepl("^P[AS]_", pp$gene)), setequal(unique(pp$species), c("spruce", "pine")))

pp[, de := !is.na(padj) & padj < 0.01 & !is.na(log2FoldChange) & abs(log2FoldChange) >= 2]
# matched points: the same point label in both species within a context (checked here, not assumed)
pts <- unique(pp[, .(context, species, point)])
stopifnot(all(pts[, uniqueN(species), by = .(context, point)]$V1 == 2))
deg <- merge(pp[de == TRUE, .(context, species, gene, point)], og[, .(gene, og = Ortholog_Group)], by = "gene")
cat(sprintf("DEG calls: %d; with an orthogroup: %d\n", pp[de == TRUE, .N], nrow(deg)))

same_point <- deg[, .(n_sp = uniqueN(species)), by = .(og, context, point)][n_sp == 2, unique(og)]
any_point  <- deg[, .(n_sp = uniqueN(species)), by = og][n_sp == 2, og]
out <- data.table(n_core = length(core),
                  n_detected_same_point = sum(core %in% same_point),
                  pct_detected_same_point = 100 * mean(core %in% same_point),
                  n_de_both_any = sum(core %in% any_point),
                  pct_de_both_any = 100 * mean(core %in% any_point))
out[, `:=`(n_not_detected_same_point = n_core - n_detected_same_point, pct_not_detected_same_point = 100 - pct_detected_same_point)]
fwrite(out, file.path(I, "core_detection_matched_de.tsv"), sep = "\t")
print(out)
