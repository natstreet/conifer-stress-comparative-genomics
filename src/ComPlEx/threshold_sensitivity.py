#!/usr/bin/env python3
"""Threshold sensitivity analysis for the cross-species co-expression categories.

Re-derives the five co-expression conservation categories from the weighted
co-expressolog gene pairs across a range of evidence thresholds (C_SUM for the
conserved category; C_SUM_STRESS for the stress-specific and multi-tissue
categories), and reports — for each configuration — the category sizes, the
median dN/dS (YN00) per category, the conserved-vs-not_coex Wilcoxon test, and
the shared segmental-duplicate enrichment in the drought-specific and not_coex
categories.

Gene categories (sizes, SD tests) come from ALL of a gene's co-expressologs (gene_coexpression_spruce.tsv):
conserved = all four comparisons with summed score >= C_SUM; cold-/drought-specific = that stress only with its summed
score >= C_SUM_STRESS; multi-tissue = both stresses with summed score >= C_SUM_STRESS. Pair categories (dN/dS) use the
pair's own co-expressolog row with the same cut-offs. Genes or pairs that have co-expressologs but meet no category at a
setting are EXCLUDED (n_excluded_below_cutoff), not relabelled not_coex. Universe = tested genes / tested
1:1 pairs; SD classes = every duplicated-block gene by its N10 HOG; BH within class over the five categories.
Baseline = no cut-offs.

Output: results/integration/threshold_sensitivity.tsv
Run from the AbioticStressConifers directory.
"""
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, fisher_exact

WP   = "results/ComPlEx/RData/weighted_gene_pairs.tsv"
SC   = "data/expression/SC_expression.txt"
SD   = "data/expression/SD_expression.txt"
YN   = "results/integration/cross_species_dnds_yn00.tsv"
KAKS = "kaks_results.tsv"                       # in the project root (../ from here)
OUT  = "results/integration/threshold_sensitivity.tsv"

import os
from statsmodels.stats.multitest import multipletests
KAKS_PATH = KAKS if os.path.exists(KAKS) else os.path.join("..", KAKS)

wp = pd.read_csv(WP, sep="\t").rename(columns={"Species1": "pa_gene", "Species2": "ps_gene"})
universe = set(pd.read_csv(SC, sep="\t", usecols=[0]).iloc[:, 0]) | \
           set(pd.read_csv(SD, sep="\t", usecols=[0]).iloc[:, 0])
yn = pd.read_csv(YN, sep="\t")
yf = yn[(yn.dS > 0) & (yn.dS < 5) & (yn.dNdS < 10)].dropna(subset=["dNdS"])  # manuscript filter (Fig 5a: dS in (0,5), dNdS<10)
dnds = dict(zip(zip(yf.pa_gene, yf.ps_gene), yf.dNdS))   # one value per 1:1 pair
# SD classes: every duplicated-block gene by its N10 HOG (sd_gene_classes.tsv); comparison set = tested genes in
# no duplicated block. Universe = TESTABLE genes (ComPlEx nodes in >= 1 comparison; testable_genes_spruce.tsv).
sdc = pd.read_csv("results/integration/sd_gene_classes.tsv", sep="\t").query("species == 'spruce'")
block = set(sdc.gene); shared_sd = set(sdc[sdc.sd_class == "shared_SD"].gene); lineage_sd = set(sdc[sdc.sd_class == "lineage_SD"].gene)
sd_universe = universe & set(pd.read_csv("results/integration/universes/testable_genes_spruce.tsv", sep="\t").gene)
sd_cls = {g: ("shared_SD" if g in shared_sd else "spruce_only_SD" if g in lineage_sd else "block_unclassed" if g in block else "non_SD")
          for g in sd_universe}
# dN/dS medians and the conserved vs not_coex test use TESTABLE 1:1 pairs (testable_pairs_1to1.tsv) and each pair's OWN category
_tp = pd.read_csv("results/integration/universes/testable_pairs_1to1.tsv", sep="\t")
_tp = set(zip(_tp.pa_gene, _tp.ps_gene))
dnds = {k: v for k, v in dnds.items() if k in _tp}
# per-gene co-expression from ALL of the gene's co-expressologs (build_gene_coexpression.R)
gx = pd.read_csv("results/integration/gene_coexpression_spruce.tsv", sep="\t").set_index("gene")
gx["cold_sum"] = gx.cold_needle_score + gx.cold_root_score
gx["drought_sum"] = gx.drought_needle_score + gx.drought_root_score


def classify(c_sum=0.0, c_sum_stress=0.0):
    """Gene categories (from all co-expressologs) and pair categories (the pair's own co-expressolog row) at a threshold
    setting. A gene / pair that has co-expressologs but meets no category at this setting is EXCLUDED (category "none"),
    not relabelled not_coex; not_coex = no co-expressolog at all (unaffected by the thresholds)."""
    g = gx
    cold = (g.cold_needle_present + g.cold_root_present) > 0; dro = (g.drought_needle_present + g.drought_root_present) > 0
    gcat = np.where(g.breadth == 0, "not_coex",
           np.where((g.breadth == 4) & (g.summed_score >= c_sum), "conserved",
           np.where(cold & ~dro & (g.cold_sum >= c_sum_stress), "cold_specific",
           np.where(dro & ~cold & (g.drought_sum >= c_sum_stress), "drought_specific",
           np.where(cold & dro & (g.summed_score >= c_sum_stress), "multi_tissue", "none")))))
    w = wp.copy()
    cons  = w.conserved        & (w.NegLog10CliqueSum >= c_sum)
    coldp = w.cold_specific    & (w.ColdSum            >= c_sum_stress)
    drop  = w.drought_specific & (w.DroughtSum         >= c_sum_stress)
    multi = (w.NegLog10CliqueSum >= c_sum_stress)
    pcat = np.where(cons, "conserved", np.where(coldp, "cold_specific", np.where(drop, "drought_specific", np.where(multi, "multi_tissue", "none"))))
    pr = w.assign(cat=pcat).sort_values("best_pval", kind="stable").drop_duplicates(["pa_gene", "ps_gene"])
    return dict(zip(g.index, gcat)), dict(zip(zip(pr.pa_gene, pr.ps_gene), pr.cat))


def summarise(cats_gp, label):
    # dN/dS (measured on 1:1 pairs) uses the PAIR's own category; sizes and SD odds ratios (measured on genes) use the
    # GENE's category from all of its co-expressologs. "none" (co-expressed but below the cut-offs) is excluded.
    g2c, p2c = cats_gp
    catof = lambda g: g2c.get(g, "not_coex")
    pcat = lambda k: p2c.get(k, "not_coex")
    cats = ["conserved", "multi_tissue", "cold_specific", "drought_specific", "not_coex"]
    med = {c: float(np.median([v for k, v in dnds.items() if pcat(k) == c])) for c in cats}
    vC = [v for k, v in dnds.items() if pcat(k) == "conserved"]
    vN = [v for k, v in dnds.items() if pcat(k) == "not_coex"]
    W, p = mannwhitneyu(vC, vN, alternative="two-sided")
    from collections import Counter
    sz = Counter(catof(g) for g in sd_universe)
    U = [g for g in sd_universe if catof(g) != "none"]
    tests = {}
    for sdc_ in ("shared_SD", "spruce_only_SD"):
        mem = [g for g in U if sd_cls[g] == sdc_]; bg = [g for g in U if sd_cls[g] == "non_SD"]
        for tc in cats:
            a = sum(1 for g in mem if catof(g) == tc); c = sum(1 for g in bg if catof(g) == tc)
            tests[(sdc_, tc)] = fisher_exact([[a, len(mem) - a], [c, len(bg) - c]])
    padj = {}
    for sdc_ in ("shared_SD", "spruce_only_SD"):   # BH within class over the 5 categories
        ks = [k for k in tests if k[0] == sdc_]
        padj.update(dict(zip(ks, multipletests([tests[k][1] for k in ks], method="fdr_bh")[1])))
    def sd(tc):
        o, p_ = tests[("shared_SD", tc)]; return [round(o, 2), f"{p_:.1e}", f"{padj[('shared_SD', tc)]:.1e}"]

    ends = med["conserved"] == min(med.values()) and med["not_coex"] == max(med.values())
    return [label, sz["conserved"], sz["cold_specific"], sz["drought_specific"], sz["multi_tissue"],
            sz["not_coex"], sz["none"], round(med["conserved"], 3), round(med["multi_tissue"], 3),
            round(med["cold_specific"], 3), round(med["drought_specific"], 3), round(med["not_coex"], 3),
            ends, int(W), f"{p:.1e}"] + sd("drought_specific") + sd("not_coex")


rows = [summarise(classify(0, 0), "Baseline (no evidence cut-off; categories as used in the text)")]
for cs, css in [(10, 5), (15, 8), (20, 10), (30, 15)]:
    rows.append(summarise(classify(cs, css), f"C_SUM={cs}, C_SUM_STRESS={css}"))

cols = ["config", "n_conserved", "n_cold", "n_drought", "n_multi", "n_not_coex", "n_excluded_below_cutoff",
        "med_conserved", "med_multi", "med_cold", "med_drought", "med_not_coex",
        "conserved_lowest_and_not_coex_highest", "W_cons_vs_not_coex", "p_cons_vs_not_coex",
        "sharedSD_OR_drought_specific", "sharedSD_P_drought_specific", "sharedSD_padj_drought_specific",
        "sharedSD_OR_not_coex", "sharedSD_P_not_coex", "sharedSD_padj_not_coex"]
df = pd.DataFrame(rows, columns=cols)
df.to_csv(OUT, sep="\t", index=False)
print(df.to_string(index=False))
