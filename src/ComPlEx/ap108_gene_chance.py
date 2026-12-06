#!/usr/bin/env python3
"""ap108_gene_chance.py - per-gene observed category and chance level under the family null.
Analysis plan: chance rate of a co-expressolog call, version 3.

From the four <prefix>_<comparison>.npz files (ap108_partner_chance.py --null family; merged chunks): per gene and draw, the
present set over the comparisons the gene is tested in and the gene co-expression category (conserved = all four, cold-/drought-specific
= only that stress, multi-tissue = both stresses not all four, not_coex = none), exactly as ap108_summarise.py. Per gene:
observed category, number of comparisons tested, and k = number of the draws giving conserved / not_coex.
Orthogroup = 27-species Ortholog_Group (doc/genes_ortholog_categories.tsv), the family unit of the null and of the bootstrap.
Output: <dir>/<prefix>_gene_chance.tsv (species, gene, ortholog_group, n_tested, observed, k_conserved, k_not_coex, draws)
Usage (repo root): python3 src/ComPlEx/ap108_gene_chance.py [--dir results/integration/ap108/family] [--prefix ap108famsize]
"""
import argparse, os
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--dir", default="results/integration/ap108/family")
ap.add_argument("--prefix", default="ap108famsize"); a = ap.parse_args()
CMP = ["cold_needle", "cold_root", "drought_needle", "drought_root"]
PH = {"No orthogroup", "NA", ""}
z = {c: np.load(os.path.join(a.dir, f"{a.prefix}_{c}.npz"), allow_pickle=True) for c in CMP}
og = pd.read_csv("doc/genes_ortholog_categories.tsv", sep="\t", usecols=["gene", "Ortholog_Group"])
print("placeholder census (Ortholog_Group):", int(og.Ortholog_Group.isin(PH).sum()), "of", len(og))

def cats(P):   # P: genes x 4 boolean present matrix (comparison order as CMP)
    cold = P[:, 0] | P[:, 1]; dro = P[:, 2] | P[:, 3]; n = P.sum(axis=1)
    return np.where(n == 0, "not_coex", np.where(n == 4, "conserved", np.where(cold & ~dro, "cold_specific",
           np.where(dro & ~cold, "drought_specific", "multi_tissue"))))

out = []
for sp in ("spruce", "pine"):
    genes = sorted(set().union(*[set(z[c][f"{sp}_genes"]) for c in CMP]))
    idx = {g: i for i, g in enumerate(genes)}; N = len(genes)
    D = z[CMP[0]][f"{sp}_chance"].shape[1]
    assert all(z[c][f"{sp}_chance"].shape[1] == D for c in CMP), "comparisons differ in number of draws"
    tested = np.zeros((N, 4), bool); obs = np.zeros((N, 4), bool); ch = np.zeros((N, 4, D), bool)
    for j, c in enumerate(CMP):
        r = np.array([idx[g] for g in z[c][f"{sp}_genes"]])
        tested[r, j] = True; obs[r, j] = z[c][f"{sp}_observed"].astype(bool); ch[r, j, :] = z[c][f"{sp}_chance"].astype(bool)
    oc = cats(obs)
    dc = np.stack([cats(ch[:, :, d]) for d in range(D)], axis=1)
    d = pd.DataFrame(dict(species=sp, gene=genes, n_tested=tested.sum(axis=1), observed=oc,
                          k_conserved=(dc == "conserved").sum(axis=1), k_not_coex=(dc == "not_coex").sum(axis=1), draws=D))
    d = d.merge(og.rename(columns={"Ortholog_Group": "ortholog_group"}), on="gene", how="left")
    assert d.ortholog_group.notna().all() and not d.ortholog_group.isin(PH).any(), "testable gene without a real orthogroup"
    out.append(d)
    print(f"{sp}: {N:,} genes; tested in all 4: {(d.n_tested == 4).sum():,}; observed conserved {(oc == 'conserved').sum():,}, "
          f"not_coex {(oc == 'not_coex').sum():,}; draws {D}")
res = pd.concat(out)[["species", "gene", "ortholog_group", "n_tested", "observed", "k_conserved", "k_not_coex", "draws"]]
res.to_csv(os.path.join(a.dir, f"{a.prefix}_gene_chance.tsv"), sep="\t", index=False)
print("wrote", os.path.join(a.dir, f"{a.prefix}_gene_chance.tsv"))
