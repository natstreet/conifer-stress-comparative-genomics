#!/usr/bin/env Rscript
## pav_genome_wide.R - genome-wide presence-absence variation (PAV) across the co-expression
## categories, Norway spruce. Analysis plan: genome-wide PAV, version 5. Second, independent
## implementation, written from the plan alone.
##
## Inputs (PAV_DIR, default ../pav_AP107; read-only copies from Dardel, perun/conifer):
##   pav_inputs/samplesets/samples-P.abies.keep.txt     Norway spruce trees (header "SM")
##   pav_inputs/mosdepth/<tree>.mosdepth.summary.txt     mean depth at MQ >= 10 ("total" row)
##   pav_inputs/CDS/<tree>.sum.tsv, diploid.sum.tsv      per CDS piece: bases with >= 4 reads, width (genome-paper coverage files)
##   results/coverage_by_depth/cds_covered_ge1.tsv.gz    per gene x tree: CDS bases with >= 1 read (first implementation, step 1, from the
##                                                       per-base files on Dardel; not re-derivable here - stated)
##   results/coverage_by_depth/cds_covered_ge2.tsv.gz    the same at >= 2 reads (mappability sensitivity)
## The >= 4-read gene x tree matrix is rebuilt here from the 366 sum.tsv files and checked against coverage_by_depth/ge4.
## Universe restricted to chromosome-anchored genes (genome paper rule), checked to equal the 39,508 genes of
## the coverage_by_depth matrices; tested genes outside it are counted.
## Categories: results/integration/gene_coexpression_spruce.tsv (column category); universe
## results/integration/universes/testable_genes_spruce.tsv. Placeholder census before joins.
## Steps (plan v5):
##  1. trees: keep list with mean depth >= 5x (MQ10) -> 365; compared with pav_inputs/trees_ge5x.txt.
##  2. calls per tree: rule (a) complete = no read on any CDS base (ge1 == 0); rule (b) genome paper = <= 20% of CDS bases
##     with >= 4 reads.
##  3. depth link, per rule, for genes absent in 5-95% of trees under that rule: Mann-Whitney on log mean depth, absent vs
##     present trees; BH over the genes tested under that rule; depth-linked = BH < 0.05 and lower median depth in absent
##     trees.
##  4. PAV gene = qualifies under either rule (5-95% absent and not depth-linked under that rule); 'complete' if it
##     qualifies under rule (a), otherwise 'partial'. Fixed-present = present in all 365 trees under both rules.
##  5. universe = tested genes with a coverage row, minus unmappable (reference tree's own reads: <= 20% of CDS bases at the
##     mappability depth MAP_DEPTH; default 1 read, as the first implementation - the plan text says >= 3x, which the files
##     do not hold; 2 and 4 as sensitivity), minus genes absent in > 95% of trees under either rule unless they qualify as
##     PAV under the other rule (HI_RULE default either_notpav, as the first implementation; either | a | b | both).
##     Depth-link BH runs over all coverage-table genes absent in 5-95% of trees under that rule (plan does not specify).
##  6. Fisher per category (in category vs other universe genes; PAV vs fixed-present) for all / complete / partial PAV,
##     BH over the 5 categories within each set; check: glm(PAV ~ in category + log CDS length) (expression NOT a covariate,
##     plan v5).
## Outputs (results/integration/pav_genome_wide/): pav_gene_calls.tsv, pav_set_counts.tsv, pav_category_fisher.tsv,
## pav_checks.tsv. Usage (repo root): Rscript src/ComPlEx/pav_genome_wide.R   [MAP_DEPTH=4|2]
## Deposit mode (PAV_DIR holds no pav_inputs/CDS folder, e.g. PAV_DIR=data/pav_genome_wide from pav_coverage_tables.tar.gz):
##   samples-P.abies.keep.txt, trees_ge5x.txt, pabies_mean_depth_MQ10.tsv (tree, mosdepth 'total' mean at MQ >= 10),
##   diploid.sum.tsv.gz (reference tree, per CDS piece) and cds_covered_ge{1,2,4}.tsv.gz in one folder. The >= 4-read matrix
##   is then read from cds_covered_ge4.tsv.gz instead of being rebuilt from the 365 per-tree sum.tsv files (not deposited);
##   the rebuild check is reported as not run.
suppressPackageStartupMessages(library(data.table))
PAV  <- Sys.getenv("PAV_DIR", "../pav_AP107"); MAPD <- as.integer(Sys.getenv("MAP_DEPTH", "1"))
OUT  <- "results/integration/pav_genome_wide"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
TAG  <- paste0(if (MAPD == 1) "" else paste0("_map", MAPD), if (Sys.getenv("HI_RULE", "either_notpav") == "either_notpav") "" else paste0("_hi", Sys.getenv("HI_RULE")))
PH   <- c("No orthogroup", "NA", "")
gz   <- function(f) fread(cmd = paste("gunzip -c", shQuote(f)))
DEPOSIT <- !dir.exists(file.path(PAV, "pav_inputs/CDS"))   # deposit layout: one flat folder, see header
pp <- function(full, flat) file.path(PAV, if (DEPOSIT) flat else full)
cat(sprintf("PAV inputs: %s (%s layout)\n", PAV, if (DEPOSIT) "deposit" else "full"))
checks <- list(); chk <- function(k, v) { checks[[k]] <<- as.character(v); cat(sprintf("  %-46s %s\n", k, v)) }

## 1. trees ----------------------------------------------------------------------------------------------------------
keep <- setdiff(readLines(pp("pav_inputs/samplesets/samples-P.abies.keep.txt", "samples-P.abies.keep.txt")), c("SM", ""))
if (DEPOSIT) {   # the same 'total' means, one row per keep-list tree (equal to the mosdepth summaries, checked when built)
  dt <- fread(file.path(PAV, "pabies_mean_depth_MQ10.tsv"), header = FALSE, col.names = c("tree", "depth"))
  dep <- data.table(tree = keep, depth = dt$depth[match(keep, dt$tree)])
} else dep <- rbindlist(lapply(keep, function(t) {
  f <- file.path(PAV, "pav_inputs/mosdepth", paste0(t, ".mosdepth.summary.txt"))
  if (!file.exists(f)) return(data.table(tree = t, depth = NA_real_))
  x <- fread(f); data.table(tree = t, depth = x[chrom == "total", mean]) }))
chk("keep-list trees / with depth summary", sprintf("%d / %d", nrow(dep), dep[!is.na(depth), .N]))
trees <- dep[!is.na(depth) & depth >= 5, tree]
ref_trees <- readLines(pp("pav_inputs/trees_ge5x.txt", "trees_ge5x.txt"))
chk("trees >= 5x (MQ10)", length(trees))
chk("tree set identical to trees_ge5x.txt", setequal(trees, ref_trees))

## 2. coverage matrices -------------------------------------------------------------------------------------------------
sumfile <- function(t) {
  f <- if (DEPOSIT && t == "diploid") file.path(PAV, "diploid.sum.tsv.gz") else file.path(PAV, "pav_inputs/CDS", paste0(t, ".sum.tsv"))
  x <- (if (grepl("[.]gz$", f)) gz(f) else fread(f, header = FALSE))
  setnames(x, c("feature", "cov4", "width"))
  x[, gene := sub("\\|.*$", "", feature)][, .(cov4 = sum(cov4), width = sum(width)), by = gene] }
s0 <- sumfile("diploid"); genes <- s0$gene; width <- setNames(s0$width, genes)
mat <- function(f) { x <- gz(f); m <- as.matrix(x[, -(1:2)]); rownames(m) <- x$gene; list(m = m, width = setNames(x$width, x$gene)) }
cbd <- function(k) pp(file.path("results/coverage_by_depth", k), k)
g4s <- mat(cbd("cds_covered_ge4.tsv.gz"))
if (DEPOSIT) {   # >= 4-read matrix as deposited (rows: chromosome-anchored genes); reference column checked against diploid.sum
  G4 <- g4s$m[, c(trees, "diploid")]
  stopifnot(all(G4[, "diploid"] == s0$cov4[match(rownames(G4), s0$gene)]))
} else {
G4 <- matrix(NA_real_, length(genes), length(trees) + 1, dimnames = list(genes, c(trees, "diploid")))
G4[, "diploid"] <- s0$cov4
for (t in trees) { s <- sumfile(t); stopifnot(setequal(s$gene, genes)); G4[s$gene, t] <- s$cov4
  stopifnot(all(width[s$gene] == s$width)) }
}
## Chromosome-anchored genes only (the genome paper's rule, load_coverage_data chrom_regex PA_chr\d+_P?G)
anchored <- genes[grepl("^PA_chr[0-9]+_P?G", genes)]
chk("chromosome-anchored genes (PA_chrNN_G / _PG) in the coverage files", length(anchored))
chk("anchored set == genes of the coverage_by_depth matrices", setequal(anchored, rownames(g4s$m)))
common <- intersect(anchored, rownames(g4s$m))
chk("genes in the sum.tsv files / in coverage_by_depth matrices / common", sprintf("%d / %d / %d", length(genes), nrow(g4s$m), length(common)))
if (DEPOSIT) chk("ge4 rebuilt == first-implementation ge4 on common genes (all trees, all cells)",
                 "not run (per-tree sum.tsv files not deposited; ge4 read as deposited)") else
chk("ge4 rebuilt == first-implementation ge4 on common genes (all trees, all cells)",
    all(c(trees, "diploid") %in% colnames(g4s$m)) &&
    isTRUE(all.equal(G4[common, ], g4s$m[common, c(trees, "diploid")], check.attributes = FALSE)) &&
    all(g4s$width[common] == width[common]))
missing_ge1 <- setdiff(genes, common)    # not chromosome-anchored: outside the PAV universe by the genome paper's rule
g1 <- mat(cbd("cds_covered_ge1.tsv.gz"))
g2 <- mat(cbd("cds_covered_ge2.tsv.gz"))
stopifnot(setequal(rownames(g1$m), common), setequal(rownames(g2$m), common), all(g1$width[common] == width[common]))
genes <- common; G4 <- G4[genes, ]; width <- width[genes]
G1 <- g1$m[genes, c(trees, "diploid")]; G2 <- g2$m[genes, c(trees, "diploid")]
chk("ge1 <= ge2 <= ge4 ordering holds (all cells)", all(G1 >= G2) && all(G2 >= G4))   # more reads needed -> fewer bases

## 3. calls ---------------------------------------------------------------------------------------------------------------
Aa <- G1[, trees] == 0                                   # rule (a): no read on any CDS base
Ab <- (G4[, trees] / width) <= 0.20                      # rule (b): <= 20% of CDS bases with >= 4 reads
fa <- rowMeans(Aa); fb <- rowMeans(Ab); nT <- length(trees)
ld <- log(dep[match(trees, tree), depth])
depth_link <- function(A, f) {
  idx <- which(f >= 0.05 & f <= 0.95)
  r <- t(vapply(idx, function(i) { a <- A[i, ]
    c(wilcox.test(ld[a], ld[!a], exact = FALSE)$p.value, median(ld[a]) - median(ld[!a])) }, numeric(2)))
  d <- data.table(gene = rownames(A)[idx], p = r[, 1], dmed = r[, 2])[, padj := p.adjust(p, "BH")]
  d[, linked := padj < 0.05 & dmed < 0] }
dla <- depth_link(Aa, fa); dlb <- depth_link(Ab, fb)

## 4-5. universe, sets ----------------------------------------------------------------------------------------------------
tg <- fread("results/integration/universes/testable_genes_spruce.tsv")
cat_ <- fread("results/integration/gene_coexpression_spruce.tsv")[, .(gene, category)]
chk("placeholder census (testable genes / categories / coverage genes)",
    sprintf("%d / %d / %d", sum(tg$gene %in% PH | is.na(tg$gene)), sum(cat_$gene %in% PH | is.na(cat_$gene)),
            sum(genes %in% PH)))
u <- data.table(gene = tg$gene)
chk("tested genes", nrow(u))
chk("tested genes not chromosome-anchored (outside the PAV universe)", sum(u$gene %in% missing_ge1))
u <- u[gene %in% genes]; chk("tested genes with both coverage tables", nrow(u))
mapcov <- switch(as.character(MAPD), "4" = G4[, "diploid"], "2" = G2[, "diploid"], "1" = G1[, "diploid"])
unmap <- u$gene[(mapcov[u$gene] / width[u$gene]) <= 0.20]
chk(sprintf("unmappable in the reference (<= 20%% CDS at >= %dx)", MAPD), length(unmap))
u <- u[!gene %in% unmap]
HI <- Sys.getenv("HI_RULE", "either_notpav")   # which rule's absence frequency defines "absent in > 95% of trees": either | a | b | both
qual <- function(g) { a <- fa[g] >= 0.05 & fa[g] <= 0.95 & !g %in% dla[linked == TRUE, gene]
  b <- fb[g] >= 0.05 & fb[g] <= 0.95 & !g %in% dlb[linked == TRUE, gene]; a | b }   # qualifies as PAV under either rule
hi <- u$gene[switch(HI, either = fa[u$gene] > 0.95 | fb[u$gene] > 0.95, a = fa[u$gene] > 0.95, b = fb[u$gene] > 0.95,
                    both = fa[u$gene] > 0.95 & fb[u$gene] > 0.95,
                    either_notpav = (fa[u$gene] > 0.95 | fb[u$gene] > 0.95) & !qual(u$gene))]
chk(sprintf("absent in > 95%% of trees (rule: %s), removed", HI), length(hi))
u <- u[!gene %in% hi]
u[, `:=`(freq_a = fa[gene], freq_b = fb[gene], width = width[gene])]
u[, qa := freq_a >= 0.05 & freq_a <= 0.95 & !gene %in% dla[linked == TRUE, gene]]
u[, qb := freq_b >= 0.05 & freq_b <= 0.95 & !gene %in% dlb[linked == TRUE, gene]]
u[, depth_linked := (gene %in% dla[linked == TRUE, gene] | gene %in% dlb[linked == TRUE, gene]) & !(qa | qb)]
u[, set := fifelse(qa, "PAV_complete", fifelse(qb, "PAV_partial",
           fifelse(freq_a == 0 & freq_b == 0, "fixed_present", fifelse(depth_linked, "depth_linked", "neither"))))]
u <- merge(u, cat_, by = "gene", all.x = TRUE)
stopifnot(!anyNA(u$category))
counts <- u[, .N, by = set][order(set)]
print(counts)

## 6. tests ----------------------------------------------------------------------------------------------------------------
CATS <- c("conserved", "cold_specific", "drought_specific", "multi_tissue", "not_coex")
SETS <- list(all = c("PAV_complete", "PAV_partial"), complete = "PAV_complete", partial = "PAV_partial")
rows <- list()
for (sn in names(SETS)) {
  d <- u[set %in% c(SETS[[sn]], "fixed_present")][, pav := as.integer(set != "fixed_present")]
  for (ct in CATS) {
    d[, incat := as.integer(category == ct)]
    ft <- fisher.test(table(factor(d$incat, 1:0), factor(d$pav, 1:0)))
    m <- glm(pav ~ incat + log(width), data = d, family = binomial)
    rows[[length(rows) + 1]] <- data.table(pav_set = sn, category = ct, n_pav = sum(d$pav), n_fixed = sum(1 - d$pav),
      n_pav_in_cat = d[pav == 1 & incat == 1, .N], n_fixed_in_cat = d[pav == 0 & incat == 1, .N],
      pct_pav_in_cat = 100 * d[incat == 1, mean(pav)], pct_pav_other = 100 * d[incat == 0, mean(pav)],
      OR = signif(unname(ft$estimate), 6), OR_ci_lo = signif(ft$conf.int[1], 6), OR_ci_hi = signif(ft$conf.int[2], 6), P = ft$p.value,
      OR_length_adjusted = signif(exp(coef(m)[["incat"]]), 6), P_length_adjusted = summary(m)$coefficients["incat", 4])
  }
}
res <- rbindlist(rows)[, `:=`(padj = p.adjust(P, "BH"), padj_length_adjusted = p.adjust(P_length_adjusted, "BH")), by = pav_set]
fwrite(u, file.path(OUT, paste0("pav_gene_calls", TAG, ".tsv")), sep = "\t")
fwrite(counts, file.path(OUT, paste0("pav_set_counts", TAG, ".tsv")), sep = "\t")
fwrite(res, file.path(OUT, paste0("pav_category_fisher", TAG, ".tsv")), sep = "\t")
fwrite(data.table(check = names(checks), value = unlist(checks)), file.path(OUT, paste0("pav_checks", TAG, ".tsv")), sep = "\t")
chk("depth-tested genes rule a / b (5-95%, whole coverage table)", sprintf("%d / %d", nrow(dla), nrow(dlb)))
chk("depth-linked genes rule a / b", sprintf("%d / %d", dla[linked == TRUE, .N], dlb[linked == TRUE, .N]))
options(width = 200)
print(res[, .(pav_set, category, n_pav, n_pav_in_cat, OR = round(OR, 3), padj = signif(padj, 2),
              OR_len = round(OR_length_adjusted, 3), padj_len = signif(padj_length_adjusted, 2))])
