#!/usr/bin/env Rscript
## joint_de_summed_og.R — the summed-orthogroup alternative to the 1:1 joint model (as in
## Flanagan et al. 2025): counts of all members of a species are summed per orthogroup (OG) and
## the joint model ~ species + condition + species:condition is fitted to the summed counts.
##
## OGs: doc/genes_ortholog_categories.tsv (the namespace of Figure 2c / Table S3), restricted to
## OGs with >= 1 gene of each species in the count tables and more than one member in at least one
## species ("multi-member"). Summed counts have no single transcript length, so the summed model uses
## counts with DESeq2 median-of-ratios size factors (no tximport length offsets); one dispersion per OG.
## Model tests per OG and matched point, as in joint_de_1to1.R: spruce, pine, shared (averaged) and
## interaction; summed-model classes "interaction" / "shared" / "neither".
## Member-level calls: per_point_de_calls.tsv.gz (padj < 0.01, |log2FC| >= 2). Per OG, species,
## context and point, members are counted as up, down or tested-not-DE (non-NA padj).
## Reported per context (summary):
##   (i)  OGs with members DE in opposite directions in the same species at the same point
##   (ii) OGs with both DE and tested-not-DE members in the same species at the same point
##   (iii) summed-model species effect for those OG x species x point cases versus the member pattern
## Outputs (results/integration/joint_de/):
##   summed_og_calls.tsv.gz    per OG x context x point: summed-model log2FC/padj + member counts
##   summed_og_summary.tsv     per context: (i), (ii) and the (iii) cross-tab
## Run from AbioticStressConifers/.
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(matrixStats) })
DDS <- "data/dds"; OUT <- "results/integration/joint_de"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
PADJ <- 0.01; LFC <- 2
pine_drought <- c(FC80 = "80%", FC60 = "60%", FC40 = "40%", FC30 = "30%", FC30d7 = "30%7d",
                  Collapsed = "Collapse", Collapsed2d = "C2d", Rehydrated = "Rehydrate")
cold_pts <- c("20C_0h", "5C_6h", "5C_24h", "5C_3d", "5C_10d", "neg5C_6h", "neg5C_24h", "neg5C_3d", "neg5C_10d")
drought_pts <- c("80%", "60%", "40%", "30%", "30%7d", "Collapse", "C2d", "Rehydrate")
contexts <- list(cold_needle = list(s = "SCN", p = "PCN", pts = cold_pts, pmap = NULL),
                 cold_root = list(s = "SCR", p = "PCR", pts = cold_pts, pmap = NULL),
                 drought_needle = list(s = "SDN", p = "PDN", pts = drought_pts, pmap = pine_drought),
                 drought_root = list(s = "SDR", p = "PDR", pts = drought_pts, pmap = pine_drought))
load_dds <- function(tag) { e <- new.env(); load(file.path(DDS, sprintf("dds_%s.rda", tag)), e); get(ls(e)[1], e) }
point_of <- function(dds, pmap) { fac <- all.vars(design(dds)); fac <- fac[length(fac)]
  x <- as.character(colData(dds)[[fac]]); if (!is.null(pmap)) x <- unname(pmap[x]); x }
sig_strict <- function(lfc, padj) !is.na(padj) & padj < PADJ & !is.na(lfc) & abs(lfc) >= LFC

x  <- fread("doc/genes_ortholog_categories.tsv", quote = "")[Ortholog_Group != "No orthogroup"]   # placeholder, not an OG
gm <- x[species %in% c("Picea_abies", "Pinus_sylvestris"), .(gene, og = Ortholog_Group,
        species = fifelse(species == "Picea_abies", "spruce", "pine"))]
pp <- fread(cmd = "gzip -dc results/integration/joint_de/per_point_de_calls.tsv.gz")
pp[, call := fifelse(sig_strict(log2FoldChange, padj), fifelse(log2FoldChange > 0, "up", "down"),
                     fifelse(!is.na(padj), "notDE", NA_character_))]

all_calls <- list()
for (cx in names(contexts)) {
  ctx <- contexts[[cx]]; message(">> ", cx)
  S <- load_dds(ctx$s); P <- load_dds(ctx$p)
  m <- gm[(species == "spruce" & gene %in% rownames(S)) | (species == "pine" & gene %in% rownames(P))]
  keep_og <- m[, .(ns = sum(species == "spruce"), np = sum(species == "pine")), by = og][ns >= 1 & np >= 1 & (ns > 1 | np > 1), og]
  m <- m[og %in% keep_og]
  sumc <- function(dds, genes, ogs) { cm <- assay(dds, "counts")[genes, , drop = FALSE]; rowsum(cm, ogs) }
  cs <- sumc(S, m[species == "spruce", gene], m[species == "spruce", og])
  cp <- sumc(P, m[species == "pine", gene],   m[species == "pine", og])
  ogs <- intersect(rownames(cs), rownames(cp)); cnt <- cbind(cs[ogs, ], cp[ogs, ])
  colnames(cnt) <- c(paste0("S_", colnames(S)), paste0("P_", colnames(P)))
  pt_lab <- c(point_of(S, NULL), point_of(P, ctx$pmap)); stopifnot(all(pt_lab %in% ctx$pts))
  code <- setNames(paste0("t", seq_along(ctx$pts) - 1), ctx$pts)
  cd <- data.frame(species = factor(c(rep("spruce", ncol(S)), rep("pine", ncol(P))), c("spruce", "pine")),
                   condition = factor(code[pt_lab], levels = code), row.names = colnames(cnt))
  dds <- DESeq(DESeqDataSetFromMatrix(round(cnt), cd, ~ species + condition + species:condition), quiet = TRUE)
  filt <- rowMedians(counts(dds, normalized = TRUE)); rnm <- resultsNames(dds)
  mem <- merge(m[, .(gene, og, species)], pp[context == cx, .(gene, species, point, call)], by = c("gene", "species"))
  memc <- dcast(mem[!is.na(call), .N, by = .(og, species, point, call)], og + point ~ species + call, value.var = "N", fill = 0)
  for (i in seq_along(ctx$pts)[-1]) {
    tl <- code[i]; main <- sprintf("condition_%s_vs_t0", tl); int <- sprintf("speciespine.condition%s", tl)
    w <- setNames(numeric(length(rnm)), rnm); w[main] <- 1; w[int] <- 0.5
    rs <- results(dds, name = main, filter = filt); rp <- results(dds, contrast = list(c(main, int)), filter = filt)
    ra <- results(dds, contrast = w, filter = filt); ri <- results(dds, name = int, filter = filt)
    all_calls[[length(all_calls) + 1]] <- data.table(context = cx, point = ctx$pts[i], og = rownames(dds),
      spruce_lfc = rs$log2FoldChange, spruce_padj = rs$padj, pine_lfc = rp$log2FoldChange, pine_padj = rp$padj,
      shared_lfc = ra$log2FoldChange, shared_padj = ra$padj, int_lfc = ri$log2FoldChange, int_padj = ri$padj)
  }
  idx <- vapply(all_calls, function(d) d$context[1] == cx, logical(1))
  cc <- merge(rbindlist(all_calls[idx]), memc, by = c("og", "point"), all.x = TRUE)
  all_calls <- c(all_calls[!idx], list(cc)); rm(dds, S, P); gc(verbose = FALSE)
}
calls <- rbindlist(all_calls, use.names = TRUE, fill = TRUE)
for (k in grep("^(spruce|pine)_(up|down|notDE)$", names(calls), value = TRUE)) set(calls, which(is.na(calls[[k]])), k, 0L)
calls[, summed_class := fifelse(sig_strict(int_lfc, int_padj), "interaction",
                        fifelse(sig_strict(shared_lfc, shared_padj), "shared", "neither"))]
fwrite(calls, file.path(OUT, "summed_og_calls.tsv.gz"), sep = "\t")

## member pattern vs summed species effect, per species
long <- rbindlist(lapply(c("spruce", "pine"), function(sp) calls[, .(context, point, og, species = sp,
  up = get(paste0(sp, "_up")), down = get(paste0(sp, "_down")), notDE = get(paste0(sp, "_notDE")),
  summed = fifelse(sig_strict(get(paste0(sp, "_lfc")), get(paste0(sp, "_padj"))),
                   fifelse(get(paste0(sp, "_lfc")) > 0, "up", "down"), "ns"))]))
long[, pattern := fifelse(up > 0 & down > 0, "opposite_directions",
                  fifelse((up + down) > 0 & notDE > 0, "DE_and_notDE",
                  fifelse((up + down) > 0, "all_DE_same_direction", "none_DE")))]
og_level <- long[, .(opposite = any(pattern == "opposite_directions"), mixed = any(pattern == "DE_and_notDE")),
                 by = .(context, og)]
summ <- rbind(
  og_level[, .(metric = "multi_member_OGs_tested", value = .N), by = context],
  og_level[, .(metric = "i_OGs_opposite_direction_members", value = sum(opposite)), by = context],
  og_level[, .(metric = "ii_OGs_DE_and_notDE_members", value = sum(mixed)), by = context],
  long[pattern != "none_DE", .(value = .N), by = .(context, pattern, summed)][
    , .(context, metric = paste0("iii_", pattern, "__summed_", summed), value)])
setorder(summ, context, metric)
f <- file.path(OUT, "summed_og_summary.tsv")
writeLines(c("# (i)/(ii): OGs with >= 1 species x matched point showing that member pattern (members: padj < 0.01, |log2FC| >= 2).",
             "# (iii): OG x species x point cases by member pattern, against the summed-model effect of that species (up/down/ns)."), f)
fwrite(summ, f, sep = "\t", append = TRUE, col.names = TRUE)
print(summ)
