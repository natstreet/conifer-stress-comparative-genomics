#!/usr/bin/env Rscript
## joint_de_1to1.R — joint species x condition differential-expression model on the 1:1
## orthologue backbone (the 13,523 Norway spruce–Scots pine pairs used for dN/dS).
##
## For each stress x tissue context, DESeq2 is fitted to one dataset whose rows are 1:1 pairs
## and whose columns are the Norway spruce and Scots pine samples, each column carrying that
## species' own counts and tximport average transcript lengths (so normalisation factors
## account for library size and transcript length per sample). Design:
##     ~ species + condition + species:condition
## with condition = sampling point, the control as reference, and points matched by name
## across species. One dispersion is estimated per pair across both species.
##
## Per pair and matched point, four Wald tests are reported:
##   spruce  : condition effect in Norway spruce (reference species)
##   pine    : condition effect in Scots pine (condition + interaction)
##   shared  : species-averaged condition effect (condition + 0.5 x interaction)
##   interaction : species x condition interaction (difference between the two species' effects)
## Joint-model class (per pair x point): "interaction" if the interaction is significant;
## otherwise "shared" if the averaged effect is significant; otherwise "neither".
## Separate-model class: the per-species DESeq2 fits used for Fig S2 / Table S3 (full gene set,
## design ~ sampling point; read from per_point_de_calls.tsv.gz, written by per_point_de_calls.R),
## giving "both", "spruce_only", "pine_only" or "neither".
## Significance, as in the paper's per-point calls: results(filter = row median of normalised
## counts); "strict" = padj < 0.01 and |log2FC| >= 2; "padj_only" = padj < 0.01.
##
## Outputs (results/integration/joint_de/):
##   joint_de_design.tsv          samples per species x point; pairs tested
##   joint_de_pair_calls.tsv.gz   per context x point x pair: log2FC, padj, joint and separate classes
##   joint_de_counts_by_point.tsv per context x point: counts per class and threshold
##   joint_vs_separate.tsv        per context x point x threshold: joint class x separate class
##   joint_vs_separate_summary.tsv per context x threshold: joint 'shared' vs separate 'both', summed over points
##   joint_vs_coex_category.tsv   per context x threshold: any-point joint class x co-expression category
##   joint_timing_shift.tsv       per context: co-expressologs with an interaction whose peak point differs
## Run from AbioticStressConifers/.
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(matrixStats) })

DDS  <- "data/dds"
OUT  <- "results/integration/joint_de"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PADJ <- 0.01; LFC <- 2

bb <- fread("results/integration/integration_backbone_1to1.tsv")
wp <- fread("results/ComPlEx/RData/weighted_gene_pairs.tsv",
            select = c("Species1", "Species2", "cold_needle_present", "cold_root_present",
                       "drought_needle_present", "drought_root_present"))

## sampling points: shared labels (Norway spruce names); Scots pine drought names mapped to them
pine_drought <- c(FC80 = "80%", FC60 = "60%", FC40 = "40%", FC30 = "30%", FC30d7 = "30%7d",
                  Collapsed = "Collapse", Collapsed2d = "C2d", Rehydrated = "Rehydrate")
cold_pts    <- c("20C_0h", "5C_6h", "5C_24h", "5C_3d", "5C_10d",
                 "neg5C_6h", "neg5C_24h", "neg5C_3d", "neg5C_10d")
drought_pts <- c("80%", "60%", "40%", "30%", "30%7d", "Collapse", "C2d", "Rehydrate")
contexts <- list(
  cold_needle    = list(s = "SCN", p = "PCN", pts = cold_pts,    pmap = NULL),
  cold_root      = list(s = "SCR", p = "PCR", pts = cold_pts,    pmap = NULL),
  drought_needle = list(s = "SDN", p = "PDN", pts = drought_pts, pmap = pine_drought),
  drought_root   = list(s = "SDR", p = "PDR", pts = drought_pts, pmap = pine_drought))

load_dds <- function(tag) { e <- new.env(); load(file.path(DDS, sprintf("dds_%s.rda", tag)), e); get(ls(e)[1], e) }
point_of <- function(dds, pmap) {               # the design factor, mapped to shared point labels
  fac <- all.vars(design(dds)); fac <- fac[length(fac)]
  x <- as.character(colData(dds)[[fac]]); if (!is.null(pmap)) x <- unname(pmap[x]); x
}
sig_strict <- function(lfc, padj) !is.na(padj) & padj < PADJ & !is.na(lfc) & abs(lfc) >= LFC
sig_padj   <- function(padj)      !is.na(padj) & padj < PADJ

## separate-model calls: per-species, per-point calls for every gene (per_point_de_calls.R)
pp <- fread(cmd = "gzip -dc results/integration/joint_de/per_point_de_calls.tsv.gz")   # no R.utils needed

design_rows <- list(); calls <- list()
for (cx in names(contexts)) {
  ctx <- contexts[[cx]]; message(">> ", cx)
  S <- load_dds(ctx$s); P <- load_dds(ctx$p)
  keep <- bb[pa_gene %in% rownames(S) & ps_gene %in% rownames(P)]
  rn <- paste(keep$pa_gene, keep$ps_gene, sep = "|")
  cnt <- cbind(assay(S, "counts")[keep$pa_gene, ], assay(P, "counts")[keep$ps_gene, ])
  len <- cbind(assay(S, "avgTxLength")[keep$pa_gene, ], assay(P, "avgTxLength")[keep$ps_gene, ])
  colnames(cnt) <- colnames(len) <- c(paste0("S_", colnames(S)), paste0("P_", colnames(P)))
  rownames(cnt) <- rownames(len) <- rn
  pt_lab <- c(point_of(S, NULL), point_of(P, ctx$pmap))
  stopifnot(!anyNA(pt_lab), all(pt_lab %in% ctx$pts))
  code <- setNames(paste0("t", seq_along(ctx$pts) - 1), ctx$pts)       # syntactic level names
  cd <- data.frame(species = factor(c(rep("spruce", ncol(S)), rep("pine", ncol(P))), c("spruce", "pine")),
                   condition = factor(code[pt_lab], levels = code), row.names = colnames(cnt))
  dds <- DESeqDataSetFromMatrix(round(cnt), cd, ~ species + condition + species:condition)
  assay(dds, "avgTxLength") <- len
  dds <- DESeq(dds, quiet = TRUE)
  filt <- rowMedians(counts(dds, normalized = TRUE))
  rnm  <- resultsNames(dds)

  design_rows[[cx]] <- data.table(context = cx, species = as.character(cd$species), point = pt_lab)[
    , .(n_samples = .N), by = .(context, species, point)][, `:=`(
      pairs_in_backbone = nrow(bb), pairs_tested = nrow(keep))]

  sep_s <- pp[context == cx & species == "spruce", .(pa_gene = gene, point, sep_s_lfc = log2FoldChange, sep_s_padj = padj)]
  sep_p <- pp[context == cx & species == "pine",   .(ps_gene = gene, point, sep_p_lfc = log2FoldChange, sep_p_padj = padj)]

  for (i in seq_along(ctx$pts)[-1]) {
    tl <- code[i]; main <- sprintf("condition_%s_vs_t0", tl); int <- sprintf("speciespine.condition%s", tl)
    stopifnot(main %in% rnm, int %in% rnm)
    w_avg <- setNames(numeric(length(rnm)), rnm); w_avg[main] <- 1; w_avg[int] <- 0.5
    rs <- results(dds, name = main, filter = filt)
    rp <- results(dds, contrast = list(c(main, int)), filter = filt)
    ra <- results(dds, contrast = w_avg, filter = filt)
    ri <- results(dds, name = int, filter = filt)
    calls[[length(calls) + 1]] <- data.table(
      context = cx, point = ctx$pts[i], pa_gene = keep$pa_gene, ps_gene = keep$ps_gene,
      coex_category = keep$coex_category,
      spruce_lfc = rs$log2FoldChange, spruce_padj = rs$padj,
      pine_lfc = rp$log2FoldChange,   pine_padj = rp$padj,
      shared_lfc = ra$log2FoldChange, shared_padj = ra$padj,
      int_lfc = ri$log2FoldChange,    int_padj = ri$padj)
  }
  cc <- rbindlist(calls[vapply(calls, function(x) x$context[1] == cx, logical(1))])
  cc <- merge(cc, sep_s, by = c("pa_gene", "point"), all.x = TRUE)
  cc <- merge(cc, sep_p, by = c("ps_gene", "point"), all.x = TRUE)
  calls <- c(calls[vapply(calls, function(x) x$context[1] != cx, logical(1))], list(cc))
  rm(dds, S, P); gc(verbose = FALSE)
}
calls <- rbindlist(calls, use.names = TRUE)

## co-expressolog in the same context (the pair is a conserved cross-species co-expressolog there)
wp <- wp[paste(Species1, Species2) %in% paste(bb$pa_gene, bb$ps_gene)]
pres <- melt(wp, id.vars = c("Species1", "Species2"), variable.name = "context", value.name = "present")
pres[, context := sub("_present$", "", context)]
calls <- merge(calls, pres[, .(pa_gene = Species1, ps_gene = Species2, context, coexpressolog_in_context = present == 1)],
               by = c("pa_gene", "ps_gene", "context"), all.x = TRUE)
calls[is.na(coexpressolog_in_context), coexpressolog_in_context := FALSE]

joint_class <- function(int_sig, avg_sig) fifelse(int_sig, "interaction", fifelse(avg_sig, "shared", "neither"))
sep_class   <- function(s, p) fifelse(s & p, "both", fifelse(s, "spruce_only", fifelse(p, "pine_only", "neither")))
calls[, `:=`(
  joint_strict    = joint_class(sig_strict(int_lfc, int_padj), sig_strict(shared_lfc, shared_padj)),
  joint_padj_only = joint_class(sig_padj(int_padj), sig_padj(shared_padj)),
  sep_strict      = sep_class(sig_strict(sep_s_lfc, sep_s_padj), sig_strict(sep_p_lfc, sep_p_padj)),
  sep_padj_only   = sep_class(sig_padj(sep_s_padj), sig_padj(sep_p_padj)))]
setcolorder(calls, c("context", "point", "pa_gene", "ps_gene", "coex_category", "coexpressolog_in_context"))
setorder(calls, context, point, pa_gene)
fwrite(calls, file.path(OUT, "joint_de_pair_calls.tsv.gz"), sep = "\t")
fwrite(rbindlist(design_rows), file.path(OUT, "joint_de_design.tsv"), sep = "\t")

## per context x point: counts per class and threshold
long <- rbind(calls[, .(context, point, pair = paste(pa_gene, ps_gene), coex_category, coexpressolog_in_context,
                        threshold = "strict",    joint = joint_strict,    separate = sep_strict)],
              calls[, .(context, point, pair = paste(pa_gene, ps_gene), coex_category, coexpressolog_in_context,
                        threshold = "padj_only", joint = joint_padj_only, separate = sep_padj_only)])
byp <- dcast(long[, .N, by = .(context, point, threshold, joint)], context + point + threshold ~ joint,
             value.var = "N", fill = 0)
fwrite(byp, file.path(OUT, "joint_de_counts_by_point.tsv"), sep = "\t")
fwrite(long[, .N, by = .(context, point, threshold, joint, separate)][order(context, point, threshold, joint, separate)],
       file.path(OUT, "joint_vs_separate.tsv"), sep = "\t")
## per context and threshold, summed over matched points: pair x point calls that the joint model calls
## "shared" vs those DE in both species by the separate models, and their ratio
jvs <- long[, .N, by = .(context, point, threshold, joint, separate)][
  , .(joint_shared = sum(N[joint == "shared"]), separate_both = sum(N[separate == "both"])), by = .(context, threshold)]
jvs[, ratio_joint_shared_to_separate_both := round(joint_shared / separate_both, 2)]
fwrite(jvs[order(threshold, context)], file.path(OUT, "joint_vs_separate_summary.tsv"), sep = "\t")

## per context x threshold: any-point joint class (interaction > shared > neither) x co-expression category
anyp <- long[, .(joint_any = if (any(joint == "interaction")) "interaction_any_point"
                             else if (any(joint == "shared")) "shared_only" else "neither"),
             by = .(context, threshold, pair, coex_category)]
fwrite(anyp[, .N, by = .(context, threshold, coex_category, joint_any)][order(context, threshold, coex_category, joint_any)],
       file.path(OUT, "joint_vs_coex_category.tsv"), sep = "\t")

## timing shift among co-expressologs with an interaction (padj_only) at any point in the context
peak <- function(lfc, padj, pt) { ok <- !is.na(padj) & padj < PADJ & !is.na(lfc); if (!any(ok)) NA_character_ else pt[ok][which.max(abs(lfc[ok]))] }
ts <- calls[coexpressolog_in_context == TRUE, .(
  any_interaction = any(sig_padj(int_padj)),
  spruce_peak = peak(spruce_lfc, spruce_padj, point),
  pine_peak   = peak(pine_lfc, pine_padj, point)), by = .(context, pa_gene, ps_gene)]
ts_sum <- ts[any_interaction == TRUE, .(
  coexpressologs_with_interaction = .N,
  both_species_respond = sum(!is.na(spruce_peak) & !is.na(pine_peak)),
  timing_shift = sum(!is.na(spruce_peak) & !is.na(pine_peak) & spruce_peak != pine_peak),
  same_peak = sum(!is.na(spruce_peak) & !is.na(pine_peak) & spruce_peak == pine_peak)), by = context]
ts_sum[, pct_timing_shift := round(100 * timing_shift / both_species_respond, 1)]
hdr <- c("# Timing shift: among 1:1 pairs that are co-expressologs in this context and have a significant",
         "# species x condition interaction (padj < 0.01) at >= 1 matched point, the number whose peak response",
         "# point differs between species. Peak = matched point with the largest |log2FC| of that species'",
         "# own condition effect among points where that effect has padj < 0.01; pairs where either species",
         "# has no such point are excluded from the last three columns.")
f <- file.path(OUT, "joint_timing_shift.tsv")
writeLines(hdr, f); fwrite(ts_sum, f, sep = "\t", append = TRUE, col.names = TRUE)
message("wrote ", OUT)
