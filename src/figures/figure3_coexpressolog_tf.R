suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(patchwork)
  library(ComplexUpset); library(ggplotify)
})

WDIR <- getwd()  # Run from AbioticStressConifers/ project root
RDAT <- "results/ComPlEx/RData"
OUT  <- file.path(WDIR,"results/final_figures")
load(file.path(RDAT,"co_expressologs.RData"))
load(file.path(RDAT,"orthogroup_coexpressolog_presence.RData"))
load(file.path(RDAT,"weighted_gene_pairs.RData"))

ld<-function(c){f<-file.path(WDIR,paste0("data/DEG_lists/DE_all_",c,"_01_2L2FC.RData"));if(!file.exists(f))return(character(0));load(f);get(ls()[grep("DE_all",ls())])}

# ── PANEL a: UpSet ─────────────────────────────────────────────────────────────
oz <- as.data.frame(orthogroup_coexpressolog_presence)
SET_NAMES <- c("Cold\nNeedle","Cold\nRoot","Drought\nNeedle","Drought\nRoot")
names(oz) <- SET_NAMES
oz[] <- lapply(oz, as.logical)

# Keep only intersections with >= 1 member to reduce clutter
oz_nz <- oz[rowSums(oz) > 0, ]

raw_upset <- upset(
  oz_nz, SET_NAMES,
  name = NULL,                       # no x title (the ComplexUpset default is "group")
  stripes = "white",                 # house style: white matrix background
  # Intersection bar: rotate counts to avoid overlap
  base_annotations = list(
    "Intersection\nsize" = (
      intersection_size(
        text = list(size=2.3, angle=90, vjust=0.5, hjust=-0.1),
        bar_number_threshold=1
      ) +
      scale_y_continuous(expand=expansion(mult=c(0,0.35)),
                         labels=scales::comma) +
      theme(
        panel.grid    = element_blank(),
        axis.line.y   = element_line(colour="grey40"),
        axis.ticks.y  = element_line(colour="grey40"),
        axis.line.x   = element_blank(),
        axis.ticks.x  = element_blank()
      )
    )
  ),
  # Matrix dots: keep UpSet built-in contrast (dark = member, light grey = non-member).
  matrix = intersection_matrix(
    geom = geom_point(size=2.6)
  ) + theme(panel.grid=element_blank()),
  # Set size bars: no coord_flip so names stay on y-axis (no overlap)
  set_sizes = (
    upset_set_size(
      geom=geom_bar(fill="#555555", width=0.65)
    ) +
    scale_y_continuous(
      labels=scales::comma,
      expand=expansion(mult=c(0.05,0.2))
    ) +
    labs(y="Set size") +
    theme(
      panel.grid   = element_blank(),
      axis.line    = element_line(colour="grey40"),
      axis.ticks   = element_line(colour="grey40"),
      axis.text.y  = element_blank(),   # set names are on the matrix rows; the 1-4 set index is not shown
      axis.text.x  = element_text(size=5.5, angle=45, hjust=1)
    )
  ),
  themes = upset_modify_themes(list(
    "intersections_matrix" = theme(
      text        = element_text(size=8.5),
      panel.grid  = element_blank(),
      axis.line.x = element_line(colour="grey40"),
      axis.ticks.x = element_line(colour="grey40")
    ),
    "overall_sizes" = theme(
      text        = element_text(size=8.5),
      panel.grid  = element_blank()
    )
  )),
  sort_sets        = FALSE,
  sort_intersections_by = "cardinality",
  height_ratio     = 0.35,
  width_ratio      = 0.20,
  min_size         = 10
)

p3a <- wrap_elements(full = raw_upset)
cat("Panel a built\n")

# ── PANEL b: TF families in all-condition conserved set ───────────────────────
c_og <- rownames(as.data.frame(orthogroup_coexpressolog_presence))[rowSums(as.data.frame(orthogroup_coexpressolog_presence))==4]
tf_pa <- read.table(
  "data/annotation/Picab02_230926_at01_longest_no_TE_aa_TF_predictions.tsv",
  sep="\t", header=TRUE, quote="", fill=TRUE
) |> mutate(gene_id=sub("\\.mRNA.*$","",Gene_ID)) |> select(gene_id,Family)

# Count per family the all-4 orthogroups with >= 1 spruce co-expressolog gene of that TF family
# (previously only the spruce gene of the single best pair was counted). An orthogroup with TF genes of two
# families counts once under each.
cons_tf <- co_expressologs |>
  filter(OrthoGroup %in% c_og,
         suppressWarnings(as.numeric(MaxpVal)) < 0.01) |>
  distinct(OrthoGroup, Species1) |>
  inner_join(tf_pa, by=c("Species1"="gene_id")) |>
  distinct(OrthoGroup, Family)

fam_top <- c("WRKY","NAC","MYB","ERF","bHLH","bZIP","MYB_related",
             "MIKC_MADS","C2H2","Trihelix","G2-like","LBD","HSF","SBP","TCP")
fam_pal <- c(WRKY="#0072B2",NAC="#009E73",MYB="#E69F00",ERF="#D55E00",
             bHLH="#CC79A7",bZIP="#56B4E9",MYB_related="#F0E442",
             MIKC_MADS="#7B2D8B",C2H2="#999999",Trihelix="#E97DBD",
             "G2-like"="#A6611A",LBD="#543005",HSF="#BF812D",
             SBP="#80CDC1",TCP="#DFC27D",Other="#CCCCCC")

fam_cnt <- cons_tf |>
  mutate(Fam2=ifelse(Family %in% fam_top, Family, "Other")) |>
  count(Fam2) |> arrange(desc(n)) |>
  mutate(Fam2=factor(Fam2, rev(unique(Fam2))))

p3b <- ggplot(fam_cnt, aes(Fam2, n, fill=Fam2)) +
  geom_col(width=0.72, alpha=0.9) +
  geom_text(aes(label=n), hjust=-0.15, size=2.8) +
  scale_fill_manual(values=fam_pal, guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0,0.28))) +
  coord_flip() +
  labs(x=NULL, y="Orthogroups (conserved\nacross all 4 comparisons)") +
  theme_classic(base_size=9) +
  theme(panel.grid=element_blank(),
        axis.text.y=element_text(size=8.5),
        axis.text.x=element_text(size=7.5))
cat("Panel b built\n")

# ── PANEL c: TF up/down — fixed scale, legend, labels ────────────────────────
pa_d<-unique(c(ld("SDN"),ld("SDR"))); ps_d<-unique(c(ld("PDN"),ld("PDR")))
pa_c<-unique(c(ld("SCN"),ld("SCR"))); ps_c<-unique(c(ld("PCN"),ld("PCR")))
# Panel c = the STRESS-SPECIFIC subset (category flag drought_specific / cold_specific, as the Results describe it), with
# DroughtSum >= 60 / ColdSum >= 40 and DE in both species. Figure 4 / Tables 1, S5 use the same sum thresholds WITHOUT the
# category flag (all conserved co-expressologs DE in both species; conserved_coexpression_dynamics.R). Two sets by design.
drought_rep <- weighted_gene_pairs|>filter(drought_specific==TRUE,Species1%in%pa_d,Species2%in%ps_d)|>group_by(OrthoGroup)|>slice_max(DroughtSum,n=1,with_ties=FALSE)|>ungroup()|>filter(DroughtSum>=60)
cold_rep    <- weighted_gene_pairs|>filter(cold_specific==TRUE,Species1%in%pa_c,Species2%in%ps_c)|>group_by(OrthoGroup)|>slice_max(ColdSum,n=1,with_ties=FALSE)|>ungroup()|>filter(ColdSum>=40)
drought_og <- drought_rep$OrthoGroup; cold_og <- cold_rep$OrthoGroup

# Representative pair = the stress-specific pair that puts the orthogroup in the set (best by DroughtSum / ColdSum among the
# flagged pairs DE in both species). Its Norway spruce gene gives the TF family and the response
# direction, by the Figure 4 rule (conserved_coexpression_dynamics.R): sign of (mean late-stress stages - baseline) of the median
# expression, averaged over needle and root. Known-answer check: the same function must reproduce the committed Figure 4
# direction for every Figure 4 gene of that stress.
DIRCFG <- list(drought = list(pref = "SD", base = "FC80", late = c("Collapsed","Collapsed2d")),
               cold    = list(pref = "SC", base = "20C_0h", late = c("neg5C_3d","neg5C_10d")))
read_med <- function(f) { m <- read.table(f, header = TRUE, row.names = NULL, sep = "\t", check.names = FALSE); rownames(m) <- m[["Genes"]]; m[, -1] }
dir_of <- function(genes, st) {
  cf <- DIRCFG[[st]]; M <- read_med(file.path(WDIR, "data/expression/expr_median", paste0(cf$pref, "med_expression.txt")))
  v <- sapply(genes, function(g) { if (!g %in% rownames(M)) return(NA_real_)
         mean(sapply(c("N","R"), function(t) mean(as.numeric(M[g, paste0(cf$pref, "_", cf$late, "_", t)]), na.rm = TRUE) -
                                               as.numeric(M[g, paste0(cf$pref, "_", cf$base, "_", t)])), na.rm = TRUE) })
  ifelse(is.na(v), NA, ifelse(v > 0, "Up", "Down"))
}
f4 <- read.delim(file.path(WDIR,"results/integration/fig4/conserved_coexpressolog_sets.tsv"), stringsAsFactors=FALSE)
for (st in names(DIRCFG)) { k <- f4[f4$stress == st, ]
  stopifnot(identical(unname(dir_of(k$pa_gene, st)), ifelse(k$direction == "up", "Up", "Down"))) }
get_tf<-function(rep,st,label){
  d <- rep |> transmute(OrthoGroup, Species1, Species2) |> mutate(direction = dir_of(Species1, st)) |>
    inner_join(tf_pa, by=c("Species1"="gene_id")) |> mutate(stress=label)
  stopifnot(!anyDuplicated(d$OrthoGroup))
  d
}
d_tf<-get_tf(drought_rep,"drought","Drought")|>filter(!is.na(direction))|>mutate(Fam2=ifelse(Family%in%fam_top,Family,"Other"))
c_tf<-get_tf(cold_rep,"cold","Cold")|>filter(!is.na(direction))|>mutate(Fam2=ifelse(Family%in%fam_top,Family,"Other"))
cat("Fig3 panel c: orthogroups by stress x direction:\n"); print(table(bind_rows(d_tf,c_tf)[,c("stress","direction")]))
# Panel b and c counts for the text and legend (registry source): one row per stress x direction x TF family, plus totals
p3c_tab <- bind_rows(d_tf, c_tf) |> count(stress, direction, Family, name = "n_orthogroups")
p3c_tab <- bind_rows(p3c_tab,
                     bind_rows(d_tf, c_tf) |> count(stress, direction, name = "n_orthogroups") |> mutate(Family = "ALL"),
                     bind_rows(d_tf, c_tf) |> count(stress, name = "n_orthogroups") |> mutate(direction = "ALL", Family = "ALL"))
dir.create(file.path(WDIR, "results/integration/figures"), showWarnings = FALSE, recursive = TRUE)
write.table(p3c_tab, file.path(WDIR, "results/integration/figures/fig3c_tf_orthogroup_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
all_tf <- bind_rows(d_tf,c_tf)|>mutate(stress=factor(stress,c("Cold","Drought")))
cat("TF totals: Cold =",sum(all_tf$stress=="Cold"),"Drought =",sum(all_tf$stress=="Drought"),"\n")

# Only include TF families actually present in the data
pres_fams <- unique(all_tf$Fam2)
fam_pal_sub <- fam_pal[names(fam_pal) %in% pres_fams]
fam_sum <- all_tf|>count(stress,direction,Fam2)|>
  mutate(n_sign=ifelse(direction=="Down",-n,n),
         Fam2=factor(Fam2, names(fam_pal_sub)))

# Axis limits based on TOTAL stacked height per stress×direction
tot_h <- all_tf|>count(stress,direction)
max_up   <- max(tot_h$n[tot_h$direction=="Up"])
max_down <- max(tot_h$n[tot_h$direction=="Down"])
y_max <- max_up   * 1.25
y_min <- -max_down * 1.25
cat(sprintf("Scale: [%.0f, %.0f]\n", y_min, y_max))

p3c <- ggplot(fam_sum, aes(stress, n_sign, fill=Fam2)) +
  geom_col(position="stack", width=0.68,
           colour="white", linewidth=0.2) +
  geom_hline(yintercept=0, colour="grey25", linewidth=0.6) +
  # Up / Down axis side labels — placed on y-axis as annotations outside clip
  scale_fill_manual(values=fam_pal_sub, name="TF family",
                    guide=guide_legend(ncol=1, reverse=FALSE)) +
  scale_y_continuous(
    labels=abs,
    name="Orthogroups\nDown (left)  |  Up (right)",   # ASCII: the pdf() device drops arrow glyphs
    limits=c(y_min, y_max),
    breaks=pretty(c(-max_down, max_up))   # includes 0
  ) +
  # Secondary axis to label Up / Down
  scale_x_discrete(name=NULL) +

  coord_flip(clip="off") +
  theme_classic(base_size=9) +
  theme(
    panel.grid   = element_blank(),
    axis.line.x  = element_line(colour="grey40"),
    axis.ticks.x = element_line(colour="grey40"),
    axis.line.y  = element_line(colour="grey40"),
    legend.key.size = unit(0.28,"cm"),
    legend.text  = element_text(size=7.5),
    legend.title = element_text(size=8, face="bold"),
    plot.margin  = margin(5, 5, 5, 8)
  )
cat("Panel c built\n")

# ── PANEL a (built last, placed first): schematic of the co-expression definitions (no data) ─────────────
# Left: a Norway spruce and a Scots pine gene with their network neighbourhoods; neighbours linked by orthology
# (dashed) overlap more than expected, tested from both sides -> co-expressologs. Right: example genes for the five
# categories, filled dot = co-expressolog in that comparison, and the conservation breadth (0-4). Content as in
# the Figure 3 legend.
{
  hub <- data.frame(x = c(2, 8), y = c(3, 3))
  nb  <- data.frame(x = c(2, 2, 0.6, 0.6, 3.4, 3.4, 8, 8, 6.6, 6.6, 9.4, 9.4),
                    y = c(4.8, 1.2, 3.9, 2.1, 3.9, 2.1, 4.8, 1.2, 3.9, 2.1, 3.9, 2.1),
                    hx = rep(c(2, 8), each = 6), hy = 3)
  orth <- data.frame(x = c(2, 3.4, 3.4, 2), xend = c(8, 6.6, 6.6, 8), y = c(4.8, 3.9, 2.1, 1.2))
  cats <- c("Conserved", "Multi-tissue", "Cold-specific", "Drought-specific", "Not co-expressed")
  cmp  <- c("Cold\nneedle", "Cold\nroot", "Drought\nneedle", "Drought\nroot")
  on   <- list(1:4, c(1, 3), 1:2, 3, integer(0))           # comparisons with a co-expressolog, per example gene
  mx   <- 13 + (0:3) * 1.7; my <- 5.2 - (0:4) * 1.15
  dots <- do.call(rbind, lapply(1:5, function(i) data.frame(x = mx, y = my[i], filled = seq_along(mx) %in% on[[i]])))
  segs <- do.call(rbind, lapply(1:5, function(i) if (length(on[[i]]) > 1)
    data.frame(x = mx[min(on[[i]])], xend = mx[max(on[[i]])], y = my[i]) else NULL))
  p3d <- ggplot() +
    geom_segment(data = nb, aes(x = hx, y = hy, xend = x, yend = y), colour = "grey55", linewidth = 0.4) +
    geom_segment(data = orth, aes(x = x, xend = xend, y = y, yend = y), linetype = "dashed", colour = "grey30", linewidth = 0.35) +
    geom_segment(aes(x = 2, xend = 8, y = 3, yend = 3), colour = "black", linewidth = 0.9) +
    geom_point(data = nb, aes(x, y), colour = "grey55", size = 1.6) +
    geom_point(data = hub, aes(x, y), colour = "black", size = 3.6) +
    annotate("text", x = 5, y = 3.4, label = "co-expressolog", size = 2.6, fontface = "bold") +
    annotate("text", x = 2, y = 5.6, label = "Norway spruce gene", size = 2.6) +
    annotate("text", x = 8, y = 5.6, label = "Scots pine gene", size = 2.6) +
    annotate("text", x = 5, y = 0.2, size = 2.3, lineheight = 0.9,
             label = "Neighbours linked by orthology (dashed) overlap more than\nexpected by chance, tested from both species' sides") +
    annotate("text", x = mx, y = 6.25, label = cmp, size = 2.3, lineheight = 0.85) +
    annotate("text", x = 19.6, y = 6.25, label = "Breadth", size = 2.4) +
    annotate("text", x = 12.2, y = my, label = cats, hjust = 1, size = 2.5) +
    geom_segment(data = segs, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.6) +
    geom_point(data = dots, aes(x, y, colour = filled), size = 2.2, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey82")) +
    annotate("text", x = 19.6, y = my, label = sapply(on, length), size = 2.5) +
    annotate("text", x = 16.0, y = -0.05, size = 2.2, label = "Example genes; filled = co-expressolog in that comparison") +
    coord_cartesian(xlim = c(-0.5, 20.3), ylim = c(-0.4, 6.8), expand = FALSE) +
    theme_void() + theme(plot.margin = margin(8, 5, 5, 8))
}
cat("Panel d built\n")

# ── ASSEMBLE with panel tags ─────────────────────────────────────────────────
right_col <- p3b / p3c + plot_layout(heights=c(1,1))

# Panel order: schematic first (a), then UpSet (b), TF families (c), TF directions (d).
fig3 <- p3d / ((p3a | right_col) + plot_layout(widths=c(1.5, 1))) +
  plot_layout(heights=c(1, 2.1)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(plot.tag=element_text(size=11, face="bold"))
  )

# Key numbers, printed for traceability (top UpSet intersection + panel-b families)
{
  ozc <- oz_nz; combo <- apply(ozc, 1, function(r) paste(names(ozc)[r], collapse="+"))
  cat("Fig3 panel a: top UpSet intersections:\n"); print(head(sort(table(combo), decreasing=TRUE), 6))
  cat("Fig3 panel b: conserved (all-4) TF-family counts:\n"); print(fam_cnt)
  write.table(cons_tf |> count(Family, name = "n_orthogroups"), file.path(WDIR, "results/integration/figures/fig3b_tf_family_counts.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

pdf(file.path(OUT,"Figure3.pdf"), width=22/2.54, height=20/2.54)   # taller: panel d row (21 Nov 2026)
print(fig3)
dev.off()
cat("Figure3.pdf saved\n")
# Also write a matching PNG from the same figure object so the two never drift.
ggsave(file.path(OUT,"Figure3.png"), fig3, width=22/2.54, height=20/2.54, dpi=300)
cat("Figure3.png saved\n")
