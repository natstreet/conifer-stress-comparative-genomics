#!/usr/bin/env python3
"""ap108_summarise.py - summary of the chance-rate analysis from the four ap108_<comparison>.npz files (ap108_partner_chance.py).

Per species, comparison and tested-partner bin (k = 1, 2, 3, 4-5, 6-10, 11-20, 21-50, >50): observed share of genes with
>= 1 co-expressolog, chance share (mean over draws, 2.5 and 97.5 percentiles over draws) and excess (observed - chance mean).
Then, per draw, a chance present set per gene over its tested comparisons and the five categories built from it (gene categories
rule: conserved = all four, cold-/drought-specific = only that stress, multi-tissue = both stresses not all four, not_coex =
none), giving observed vs chance category shares by partner bin (bin of the gene's maximum k over comparisons) and for
shared / lineage-specific duplicates and genes in no duplicated block (sd_gene_classes.tsv).
Outputs (results/integration/ap108/): <prefix>_hit_by_partners.tsv, <prefix>_category_by_partners.tsv,
<prefix>_category_by_sd_class.tsv; prefix ap108 (gene null) or ap108fam (family null, ap108_partner_chance.py --null family).
Usage (repo root): python3 src/ComPlEx/ap108_summarise.py [--dir results/integration/ap108] [--prefix ap108|ap108fam]
"""
import argparse, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--dir", default="results/integration/ap108")
ap.add_argument("--prefix", default="ap108", choices=["ap108", "ap108fam", "ap108famsize"]); a = ap.parse_args()   # ap108fam* = family null
CMP = ["cold_needle", "cold_root", "drought_needle", "drought_root"]
BINS = [0, 1, 2, 3, 5, 10, 20, 50, np.inf]; LAB = ["1", "2", "3", "4-5", "6-10", "11-20", "21-50", ">50"]
binof = lambda k: pd.cut(k, BINS, labels=LAB)
z = {c: np.load(os.path.join(a.dir, f"{a.prefix}_{c}.npz"), allow_pickle=True) for c in CMP}
sdc = pd.read_csv("results/integration/sd_gene_classes.tsv", sep="\t")

hit_rows, cat_rows, sd_rows = [], [], []
for sp in ("spruce", "pine"):
    # per-comparison hit shares by partner bin
    per = {}
    for c in CMP:
        g = z[c][f"{sp}_genes"]; k = z[c][f"{sp}_k"]; obs = z[c][f"{sp}_observed"].astype(bool); ch = z[c][f"{sp}_chance"].astype(bool)
        per[c] = pd.DataFrame({"gene": g, "k": k, "obs": obs}).set_index("gene"); per[c + "_chance"] = pd.DataFrame(ch, index=g)
        b = binof(k)
        for lab in LAB:
            w = np.asarray(b == lab)
            if w.sum() == 0: continue
            s = ch[w].mean(axis=0)                       # chance share per draw
            hit_rows.append(dict(species=sp, comparison=c, partner_bin=lab, n_genes=int(w.sum()), observed=obs[w].mean(),
                                 chance_mean=s.mean(), chance_lo=np.percentile(s, 2.5), chance_hi=np.percentile(s, 97.5),
                                 excess=obs[w].mean() - s.mean()))
    # categories: observed and per draw
    genes = sorted(set().union(*[set(per[c].index) for c in CMP]))
    G = pd.DataFrame(index=genes)
    for c in CMP:
        G[c + "_tested"] = G.index.isin(per[c].index)
        G[c + "_obs"] = per[c]["obs"].reindex(G.index).fillna(False).astype(bool)
        G[c + "_k"] = per[c]["k"].reindex(G.index).fillna(0).astype(int)
    G["kmax"] = G[[c + "_k" for c in CMP]].max(axis=1); G["bin"] = binof(G.kmax)
    D = z[CMP[0]][f"{sp}_chance"].shape[1]
    def cats(P):   # P: genes x 4 boolean present matrix
        cold = P[:, 0] | P[:, 1]; dro = P[:, 2] | P[:, 3]; n = P.sum(axis=1)
        return np.where(n == 0, "not_coex", np.where(n == 4, "conserved", np.where(cold & ~dro, "cold_specific",
               np.where(dro & ~cold, "drought_specific", "multi_tissue"))))
    obs_cat = cats(G[[c + "_obs" for c in CMP]].to_numpy())
    ch_cat = np.empty((len(G), D), dtype=object)
    for d in range(D):
        P = np.column_stack([per[c + "_chance"][d].reindex(G.index).fillna(False).astype(bool).to_numpy() for c in CMP])
        ch_cat[:, d] = cats(P)
    cls = sdc[sdc.species == sp].set_index("gene").sd_class.reindex(G.index).fillna("non_SD").to_numpy()
    for cat in ["conserved", "cold_specific", "drought_specific", "multi_tissue", "not_coex"]:
        oc = obs_cat == cat; cc = ch_cat == cat
        for lab in LAB:
            w = np.asarray(G.bin == lab)
            if w.sum() == 0: continue
            s = cc[w].mean(axis=0)
            cat_rows.append(dict(species=sp, category=cat, partner_bin=lab, n_genes=int(w.sum()), observed=oc[w].mean(),
                                 chance_mean=s.mean(), chance_lo=np.percentile(s, 2.5), chance_hi=np.percentile(s, 97.5)))
        for k in ("shared_SD", "lineage_SD", "non_SD"):
            w = cls == k
            s = cc[w].mean(axis=0)
            sd_rows.append(dict(species=sp, sd_class=k, category=cat, n_genes=int(w.sum()), median_kmax=float(G.kmax[w].median()),
                                observed=oc[w].mean(), chance_mean=s.mean(), chance_lo=np.percentile(s, 2.5),
                                chance_hi=np.percentile(s, 97.5), excess=oc[w].mean() - s.mean()))
for name, rows in (("hit_by_partners", hit_rows), ("category_by_partners", cat_rows), ("category_by_sd_class", sd_rows)):
    pd.DataFrame(rows).to_csv(os.path.join(a.dir, f"{a.prefix}_{name}.tsv"), sep="\t", index=False)
pd.set_option("display.width", 220)
h = pd.DataFrame(hit_rows); print(h.groupby(["species", "partner_bin"], sort=False)[["n_genes", "observed", "chance_mean", "chance_hi", "excess"]].mean().round(4).to_string())
print(pd.DataFrame(sd_rows).round(4).to_string(index=False))
