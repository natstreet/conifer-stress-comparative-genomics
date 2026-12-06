#!/usr/bin/env Rscript
# figure2ab_deg_overlap.R — Figure 2a/b: within-species DEG overlap (2-panel patchwork)
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(patchwork); library(ComplexUpset)
})
source("src/lib/fig_palette.R")
DEGL <- "data/DEG_lists"
FIGS <- "results"

load_deg <- function(cond) {
  f <- file.path(DEGL, paste0("DE_all_", cond, "_01_2L2FC.RData"))
  if (!file.exists(f)) return(character(0))
  load(f); get(ls()[grep("DE_all", ls())])
}
make_binary_matrix <- function(gene_lists) {
  gene_lists <- gene_lists[sapply(gene_lists, length) > 0]
  all_genes  <- unique(unlist(gene_lists))
  as.data.frame(lapply(gene_lists, function(g) as.logical(all_genes %in% g)),
                row.names=all_genes, check.names=FALSE)
}
make_upset <- function(mat, title, barfill) {
  set_names <- names(mat)
  upset(mat, set_names,
    name = NULL,                                      # no x title (the ComplexUpset default is "group")
    base_annotations=list(
      "Intersection size"=intersection_size(text=list(size=2.8), fill=barfill) +
        scale_y_continuous(expand=expansion(mult=c(0,0.22)),
                           labels=scales::comma)
    ),
    set_sizes=(upset_set_size(geom=geom_bar(fill=barfill, width=0.6)) +
      scale_y_continuous(labels=scales::comma)),
    stripes="white",                                  # house style: white matrix background
    themes=upset_modify_themes(list(
      "intersections_matrix"=theme(text=element_text(size=8.5),
                                   panel.background=element_rect(fill="white", colour=NA)),
      "overall_sizes"=theme(text=element_text(size=8.5),
                            panel.background=element_rect(fill="white", colour=NA))
    )),
    sort_sets=FALSE, width_ratio=0.25
  )
}

sp_mat <- make_binary_matrix(list(
  "Cold\nneedle"=load_deg("SCN"), "Cold\nroot"=load_deg("SCR"),
  "Drought\nneedle"=load_deg("SDN"), "Drought\nroot"=load_deg("SDR")
))
pi_mat <- make_binary_matrix(list(
  "Cold\nneedle"=load_deg("PCN"), "Cold\nroot"=load_deg("PCR"),
  "Drought\nneedle"=load_deg("PDN"), "Drought\nroot"=load_deg("PDR")
))

# Bar heights of the UpSet plots as a table: ComplexUpset's default ("distinct") intersections, i.e.
# genes DE in exactly that combination of stress-tissue sets, from the same matrices as the figure.
upset_table <- function(mat, species) {
  key <- gsub("\n", "_", tolower(names(mat)))
  combo <- apply(as.matrix(mat), 1, function(r) paste(key[r], collapse = "+"))
  tab <- as.data.frame(table(intersection = combo), stringsAsFactors = FALSE)
  names(tab)[2] <- "exclusive_count"
  sizes <- setNames(colSums(mat), paste0("set_size_", key))
  cbind(species = species, n_sets = lengths(strsplit(tab$intersection, "+", fixed = TRUE)),
        tab, as.data.frame(as.list(sizes)))
}
ut <- rbind(upset_table(sp_mat, "Picea_abies"), upset_table(pi_mat, "Pinus_sylvestris"))
ut <- ut[order(ut$species, ut$n_sets, -ut$exclusive_count), ]
stopifnot(all(tapply(ut$exclusive_count, ut$species, sum) == c(nrow(sp_mat), nrow(pi_mat))))
write.table(ut, file.path(FIGS, "deg_upset_intersections.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

p_sp <- make_upset(sp_mat, "Spruce (P. abies)", PAL$spruce)
p_pi <- make_upset(pi_mat, "Pine (P. sylvestris)", PAL$pine)

# One panel tag per UpSet plot (a = spruce, b = pine) to match the caption "(a) P. abies and
# (b) P. sylvestris"; wrap_elements makes each UpSet a single taggable unit so the three internal
# UpSet components are NOT tagged.
p_combined <- wrap_elements(full = p_sp) / wrap_elements(full = p_pi) +
  plot_annotation(tag_levels = list(c("a", "b"))) &
  theme(plot.tag = element_text(size=12, face="bold"))

ggsave(file.path(FIGS,"fig_deg_overlap.pdf"), p_combined,
       width=16, height=18, units="cm", device="pdf")
ggsave(file.path(FIGS,"fig_deg_overlap.png"), p_combined,
       width=16, height=18, units="cm", dpi=300)
message("Saved fig_deg_overlap.pdf/.png (2-panel, no clipping)")
