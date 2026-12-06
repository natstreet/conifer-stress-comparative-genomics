#!/usr/bin/env python3
"""single_copy_dnds_breadth.py — single-copy dN/dS-vs-conservation-breadth robustness check.

Tests whether the negative dN/dS vs conservation-breadth relationship holds when the analysis is
restricted to single-copy orthologues, under several explicit single-copy definitions, so the
choice of definition is transparent and each reported value is computed here rather than quoted.
The manuscript uses the N10 hierarchical-orthogroup single-copy set (hog_1to1_sp_pi): pairs whose N10 HOG contains
exactly these two genes (one spruce, one pine, and the pine gene is the pair's partner); values in the output table.

Method (mirrors figure5_dnds_evolution.R): conservation breadth per gene = number of the four
stress-tissue comparisons in which the gene has >= 1 co-expressolog with any partner
(gene_coexpression_<species>.tsv); genes with none have breadth 0. dN/dS from cross_species_dnds_yn00.tsv (usable = numeric). Spearman via
scipy.stats.spearmanr (matches R cor.test spearman, exact=FALSE, for large n).

Single-copy definitions (reported for all; PRIMARY is 1:1 spruce:pine at OG level):
  og_1to1_sp_pi : 4-species-run orthogroup has exactly 1 Picea abies AND 1 Pinus sylvestris gene
  hog_1to1_sp_pi: N10 HOG (27-species run) has exactly 1 spruce AND 1 pine gene, and that pine gene is the
                  pair's partner (the HOG holds exactly the pair)
  allspecies4_sc: single-copy orthogroup of the 4-species OrthoFinder run (1 gene in each of the
                  four species; Orthogroups_SingleCopyOrthologues.txt)

Inputs (deposit): OrthoFinder outputs under Orthogroups/ at the repo root (SOURCES.tsv).
Run from AbioticStressConifers/:  python3 src/ComPlEx/single_copy_dnds_breadth.py
Output: results/integration/single_copy_dnds_breadth.tsv
"""
import csv, gzip, os, re
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.stats import spearmanr, rankdata, pearsonr

PROJ = Path(os.getcwd())
OF = PROJ / "Orthogroups"                                    # deposited OrthoFinder tables (SOURCES.tsv)
HOG10 = PROJ / "Orthogroups/Phylogenetic_Hierarchical_Orthogroups_N10.tsv.gz"
DNDS = PROJ / "results/integration/cross_species_dnds_yn00.tsv"
WGP = PROJ / "results/ComPlEx/RData/weighted_gene_pairs.tsv"
OUT = PROJ / "results/integration/single_copy_dnds_breadth.tsv"

base = lambda g: re.sub(r'\.mRNA\.\d+$', '', g.strip())


def breadth_by_gene(key="Species1"):
    """Conservation breadth per gene: number of the four stress-tissue comparisons in which the gene has
    >= 1 co-expressolog with any partner (gene_coexpression_<species>.tsv, build_gene_coexpression.R); key Species1 =
    Norway spruce axis, Species2 = Scots pine axis."""
    sp = "spruce" if key == "Species1" else "pine"
    with open(PROJ / f"results/integration/gene_coexpression_{sp}.tsv") as f:
        return {base(d["gene"]): int(d["breadth"]) for d in csv.DictReader(f, delimiter='\t')}


def usable_pairs():
    # 'Usable' uses the same saturation filter as figure5_dnds_evolution.R (dS in (0,5), dN/dS < 10),
    # so the usable set is defined identically across the paper; this drops dS-saturated pairs (dS=99).
    # 'full_usable' = usable AND testable.
    # TESTABLE pairs only: both genes ComPlEx nodes in >= 1 comparison
    # (results/integration/universes/testable_pairs_1to1.tsv, integration_analysis.R); an untested pair has breadth 0
    # by construction.
    with open(PROJ / "results/integration/universes/testable_pairs_1to1.tsv") as f:
        testable = {(base(d["pa_gene"]), base(d["ps_gene"])) for d in csv.DictReader(f, delimiter='\t')}
    b, bp = breadth_by_gene("Species1"), breadth_by_gene("Species2")
    rows = []
    with open(DNDS) as f:
        r = csv.DictReader(f, delimiter='\t')   # read by header name, robust to column order/count
        for d in r:
            try:
                dnds = float(d["dNdS"]); ds = float(d["dS"])
            except (ValueError, KeyError, TypeError):
                continue
            if not (0 < ds < 5 and dnds < 10):
                continue
            pa, ps = base(d["pa_gene"]), base(d["ps_gene"])
            if (pa, ps) not in testable:
                continue
            rows.append((pa, ps, dnds, b.get(pa, 0), bp.get(ps, 0)))
    return rows   # (pa_gene, ps_gene, dNdS, spruce breadth, pine breadth)


def _mean_expr(files):
    """per-gene mean over all samples of the given expression matrices (pnps_confound_analysis.py)."""
    import pandas as pd
    return pd.concat([pd.read_csv(f, sep="\t", index_col=0) for f in files], axis=1).mean(axis=1).to_dict()


def covariates():
    """Expression and network degree per gene, as the existing producers define them:
    spruce = mean over SC+SD samples and network_degree.tsv (pnps_confound_analysis.py);
    pine = mean of the PC and PD per-gene means and network_degree_PINE.tsv (pine_axis_replication.R)."""
    import pandas as pd
    E = PROJ / "data/expression"; I = PROJ / "results/integration"
    sp_expr = _mean_expr([E / "SC_expression.txt", E / "SD_expression.txt"])
    pc = pd.read_csv(E / "PC_expression.txt", sep="\t", index_col=0).mean(axis=1)
    pd_ = pd.read_csv(E / "PD_expression.txt", sep="\t", index_col=0).mean(axis=1)
    pi_expr = pd.concat([pc, pd_], axis=1).mean(axis=1, skipna=True).to_dict()
    sp_deg = pd.read_csv(I / "network_degree.tsv", sep="\t").set_index("Genes")["mean_degree"].to_dict()
    pi_deg = pd.read_csv(I / "network_degree_PINE.tsv", sep="\t").set_index("Genes")["mean_degree"].to_dict()
    return sp_expr, sp_deg, pi_expr, pi_deg


def partial_spearman(y, x, covars):
    """Spearman partial correlation of x and y controlling for covars: Pearson correlation of the
    rank residuals (as pnps_confound_analysis.py)."""
    Z = np.column_stack([np.ones(len(y))] + [rankdata(c) for c in covars])
    res = lambda v: rankdata(v) - Z @ np.linalg.lstsq(Z, rankdata(v), rcond=None)[0]
    r, p = pearsonr(res(x), res(y))
    return r, p


def pipeline_strict_pairs():
    """Pairs the pipeline itself flags as strictly 1:1 HOG: pct_identity is populated
    only for those (NA for multi-copy pairs) in integration_backbone_1to1.tsv."""
    s = set()
    bb = PROJ / "results/integration/integration_backbone_1to1.tsv"
    with open(bb) as f:
        for d in csv.DictReader(f, delimiter='\t'):
            if d.get("pct_identity", "") not in ("", "NA"):
                s.add((base(d["pa_gene"]), base(d["ps_gene"])))
    return s


def gene_to_og():
    g2og = {}
    with open(OF / "Orthogroups.tsv") as f:
        h = f.readline().rstrip('\n').split('\t')
        si, pi = h.index("Picea_abies"), h.index("Pinus_sylvestris")
        for line in f:
            p = line.rstrip('\n').split('\t')
            for idx in (si, pi):
                if idx < len(p) and p[idx].strip():
                    for g in p[idx].split(','):
                        g2og[base(g)] = p[0]
    return g2og


def og_single_copy():
    sc = set()
    with open(OF / "Orthogroups.GeneCount.tsv") as f:
        r = csv.DictReader(f, delimiter='\t')
        for d in r:
            if int(d["Picea_abies"]) == 1 and int(d["Pinus_sylvestris"]) == 1:
                sc.add(d["Orthogroup"])
    return sc


def hog_single_copy_genes():
    """return the set of (spruce, pine) gene pairs that are the only spruce and pine genes of their N10 HOG."""
    sc_genes = set()
    with gzip.open(HOG10, 'rt') as f:
        h = f.readline().rstrip('\n').split('\t')
        si, pi = h.index("Picea_abies"), h.index("Pinus_sylvestris")
        for line in f:
            p = line.rstrip('\n').split('\t')
            sp = [base(x) for x in p[si].split(',') if x.strip()] if si < len(p) and p[si].strip() else []
            pn = [base(x) for x in p[pi].split(',') if x.strip()] if pi < len(p) and p[pi].strip() else []
            if len(sp) == 1 and len(pn) == 1:
                sc_genes.add((sp[0], pn[0]))
    return sc_genes


def allspecies_sc_genes(g2og):
    scogs = set(l.strip() for l in open(OF / "Orthogroups_SingleCopyOrthologues.txt") if l.strip())
    return {g for g, og in g2og.items() if og in scogs}


def spear(rows, axis=3):
    x = [r[axis] for r in rows]; y = [r[2] for r in rows]   # breadth (spruce axis 3, pine axis 4), dNdS
    rho, p = spearmanr(x, y)
    return len(rows), rho, p


def partial(rows, axis, gene_idx, expr, deg):
    """dN/dS ~ breadth | log expression + log degree, on rows with both covariates."""
    k = [r for r in rows if r[gene_idx] in expr and r[gene_idx] in deg
         and expr[r[gene_idx]] == expr[r[gene_idx]] and deg[r[gene_idx]] == deg[r[gene_idx]]]
    y = [r[2] for r in k]; x = [r[axis] for r in k]
    cov = [[np.log1p(expr[r[gene_idx]]) for r in k], [np.log1p(deg[r[gene_idx]]) for r in k]]
    rho, p = partial_spearman(y, x, cov)
    return len(k), rho, p


def main():
    rows = usable_pairs()
    g2og = gene_to_og()
    og_sc = og_single_copy()
    hog_sc = hog_single_copy_genes()
    allsc = allspecies_sc_genes(g2og)
    strict = pipeline_strict_pairs()

    # each predicate takes a row (pa, ps, dNdS, breadth)
    defs = {
        "full_usable": lambda r: True,
        "pipeline_strict_1to1": lambda r: (r[0], r[1]) in strict,   # pipeline's own flag
        "og_1to1_sp_pi": lambda r: g2og.get(r[0]) in og_sc,
        "hog_1to1_sp_pi": lambda r: (base(r[0]), base(r[1])) in hog_sc,
        "allspecies4_sc": lambda r: r[0] in allsc,
    }
    sp_expr, sp_deg, pi_expr, pi_deg = covariates()
    results = []
    for name, keep in defs.items():
        sub = [r for r in rows if keep(r)]
        n, rho, p = spear(sub, 3)
        _, prho, pp = spear(sub, 4)
        sn, srho, sp_ = partial(sub, 3, 0, sp_expr, sp_deg)
        pn, ppr, ppp = partial(sub, 4, 1, pi_expr, pi_deg)
        pct = 100 * n / len(rows)
        results.append((name, n, round(pct, 1), round(rho, 4), p, round(prho, 4), pp,
                        sn, round(srho, 4), sp_, pn, round(ppr, 4), ppp))

    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(["definition", "n", "pct_of_usable", "spearman_rho", "spearman_p",
                    "pine_spearman_rho", "pine_spearman_p",
                    "spruce_partial_n", "spruce_partial_rho", "spruce_partial_p",
                    "pine_partial_n", "pine_partial_rho", "pine_partial_p"])
        for r in results:
            w.writerow(r)

    print(f"usable dN/dS pairs: {len(rows)}\n")
    print(f"{'definition':<16} {'n':>6} {'%':>6} {'rho':>8} {'p':>12}")
    for r in results:
        print(f"{r[0]:<16} {r[1]:>6} {r[2]:>6} spruce {r[3]:>8} pine {r[5]:>8} | partial spruce {r[8]:>8} pine {r[11]:>8}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
